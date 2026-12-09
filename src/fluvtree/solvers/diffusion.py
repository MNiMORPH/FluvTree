"""
Power-law nonlinear-diffusion solver, on the shared network.

The transport-limited long-profile PDE class

    dz/dt = (1 / ((1 - lambda_p) * B)) * dQ_s/dx ,   Q_s = k_Qs * I * Q * S**p

is a nonlinear diffusion of bed elevation ``z`` (the flux is a power law of the
slope ``S``). This module solves it implicitly on a :class:`RiverNetwork`. The
exponent ``p`` and coefficient ``k_Qs`` come from a *closure* (gravel ``p=7/6``,
sand ``p=5/6``); the solver hard-codes no transport law -- it is the template.

**It lives on the network.** The assembly walks the shared ``RiverNetwork``'s own
segment fields (``x, z, Q, B``), topology (upstream/downstream segments), and node
boundaries (head ``S0``, outlet ``z_bl``/``x_bl``), and reads the physics off the
closure per segment. There is no parallel ``Segment``/``Network`` object graph:
the only state the solver holds is the unknown vector ``z`` it is solving for, as
any linear solver must. A river's per-segment arrays carry all their own nodes
(the confluence value is duplicated across the mainstem's first node and each
tributary's last node, separated by a finite face); junction *nodes* on the graph
are topological markers holding boundary scalars, not shared ``z`` degrees of
freedom. That is the alluvial state layout (see ``processes/grlp_process`` note),
not a duplicate network.

The assembly math -- the ``p``-parameterized interior stencil, the conservative
confluence junction cell (flux coefficient, not Jacobian), and the head/outlet
boundaries -- is lifted from GRLP's validated network solver (``grlp@366fb3e``)
and reproduces it bit-for-bit. Only the data *access* is rewritten onto the shared
network.

Time integration is **second-order BDF2** (as in GRLP), self-started with one
lower-order step. Picard iteration relinearizes the nonlinear conductance on the
current iterate while the right-hand-side history is frozen at the step's start.

The solve is **volume-first**: it conserves stored sediment volume ``V``, not bed
elevation ``z``, and recovers ``z`` through a valley-storage geometry (see
``fluvtree.valley``). The default rectangular valley (constant ``B``) makes the
transform an exact row-scaling that reproduces the constant-``B`` model; a
``ValleyGeometry`` with a ``z``-varying width gives a genuine dynamic-``B`` solve
that conserves volume and stays second-order. The Sternberg gravel-abrasion /
downstream-fining sink enters through the optional per-iterate ``dynamic_source``
hook (``fluvtree.common.gravel_attrition``), additive and off by default.

**Valley walls.** ``width_mode="valley"`` fills the valley wall to wall, and
``width_mode="capped"`` lets a self-formed channel widen until it meets the walls;
both use a conservative face-flux assembly (see ``_build_faces``) so the regime may
switch face to face. The default (``None``) is the self-formed stencil above.
"""

import warnings

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve

from fluvtree.closures.base import TransportClosure
from fluvtree.solvers.base import LongProfileSolver
from fluvtree.solvers.engine import MAX_BDF2_STEP_RATIO, euler_where_below, newton
from fluvtree.valley import RectangularValley


class NonFiniteBedError(FloatingPointError):
    """A step of :meth:`DiffusionSolver.evolve` left the bed not finite (NaN or
    infinite). The step is not written to the network."""


class DiffusionSolver(LongProfileSolver):
    """
    Implicit power-law nonlinear-diffusion solver on a :class:`RiverNetwork`: the
    finite-difference member of the long-profile solvers (see
    :class:`~fluvtree.solvers.base.LongProfileSolver`), matching GRLP and SRLP.

    Parameters
    ----------
    network : RiverNetwork
        Canonical network carrying per-segment arrays ``x, z, Q, B`` (full node
        arrays, GRLP layout), at each channel head a slope ``S0`` or a sediment
        supply ``Q_s_0`` (the head's node field, or the network-level graph
        attribute for every head), and ``x_bl``/``z_bl`` (outlet). Here, as in
        GRLP, a supply and a head slope are one boundary in two forms: a supply
        is converted to the slope that passes it under the power law, at each
        step with that step's discharge, and a slope stays a slope.
    closure : TransportClosure
        The transport physics: ``p``, ``conductance_exponent`` (``= p - 1``),
        ``k_Qs``, ``lambda_p``.
    intermittency : float, optional
        Flood intermittency ``I`` in ``Q_s = k_Qs I Q S**p`` (default 1).
    sinuosity : float, optional
        Channel sinuosity (default 1); enters ``C0`` as ``sinuosity**-p`` and the
        head-supply conversion.

    Topology is fixed, so the index maps and node classifications are built
    once at construction. The discharge, the valley width and the heads are read
    from the network before every step, and the head slopes and confluence land
    areas derived again where they have changed. Only ``z`` changes during a
    solve.
    """

    def __init__(self, network, closure, intermittency=1.0, sinuosity=1.0,
                 geometry=None, width_mode=None, floor_scale=None):
        if width_mode not in (None, "valley", "capped"):
            raise ValueError("width_mode must be None, 'valley' or 'capped'")
        if width_mode is not None and (
                type(closure).sediment_discharge_fixed_width
                is TransportClosure.sediment_discharge_fixed_width):
            raise NotImplementedError(
                "width_mode=%r needs a closure with a fixed-width law; %s has none"
                % (width_mode, type(closure).__name__))
        self.width_mode = width_mode
        self._active = None          # nodes held on a non-erodible floor
        # With floor_scale H (m), the floor acts through a cover factor
        # g(h) = 1 - exp(-h / H) on each face's capacity, h = alluvium thickness of the
        # face's upstream node above the floor: export fades smoothly to zero as the
        # cover thins, and a bedrock reach carries its supply on a thin cover. Without
        # it, an active set holds nodes on the floor with explicit bypass.
        self.floor_scale = None if floor_scale is None else float(floor_scale)
        self._floor_info = None
        self._step_weights = None    # per-node time weights of the last step taken
        super().__init__(network, closure, intermittency, sinuosity, geometry)
        self.p = float(closure.p)
        self.p_conductance = float(closure.conductance_exponent)

        self._check_confluence_sizes()
        self._from_reach()

        # C0 = k_Qs I / ((1 - lambda_p) sinuosity**p) * dt, per unit dt (times dt
        # in the assembler). Uniform closure -> one scalar for the whole network.
        self._C0_per_dt = (closure.k_Qs * self.intermittency
                           / ((1.0 - self.lambda_p) * self.sinuosity ** self.p))

    # ------------------------------------------------------------------ #
    # One-time setup
    # ------------------------------------------------------------------ #

    def _from_reach(self):
        """What the assembly derives from the discharge, the valley width and
        the heads, as last read (:meth:`_read_reach`): the head slope ``S0`` of
        each channel head, and the land area of each confluence. A head that
        carries a supply ``Q_s_0`` has the slope that passes it under the
        power law at the head's discharge of this step (GRLP's equivalence of
        the two, exact in this form of the model)."""
        self._S0 = [None] * len(self._segs)
        for i in range(len(self._segs)):
            if not self._up[i]:                     # channel head
                if self._Q_s_0_head[i] is not None:
                    self._S0[i] = self._S0_from_Qs0(self._Q_s_0_head[i], self.Q[i][0])
                elif self._S0_field[i] is None:
                    raise KeyError("S0")
                else:
                    self._S0[i] = self._S0_field[i]
        self._land_area = self._compute_land_areas()
        if self.width_mode is not None:
            self._build_faces()

    def _take_reach(self):
        """Before a step: base level, the discharge, the valley width and the
        heads as they stand on the network, and the head slopes and land areas
        derived again where any of the last three has changed."""
        moved = self._read_base_level()
        if self._read_reach():                  # discharge, valley width, heads
            self._from_reach()
        elif moved and self.width_mode is not None:
            self._build_faces()                 # the outlet face's length

    def _supply_at_head_slope(self, si, S0):
        """The power law at the head of segment position ``si``, at slope
        ``S0``: the inverse of :meth:`_S0_from_Qs0`."""
        Q0 = self.Q[si][0]
        if self.width_mode is not None:         # the head face's own flux law
            return float(self._face_flux_law(np.abs(Q0), np.abs(S0) / self.sinuosity,
                                             self.B[si][0]))
        return float(self.closure.k_Qs * self.intermittency * np.abs(Q0)
                     * (np.abs(S0) / self.sinuosity) ** self.p)

    def _S0_from_Qs0(self, Q_s_0, Q0):
        """Head boundary slope equivalent to an upstream sediment supply ``Q_s_0``
        (inverse of ``Q_s = k_Qs I Q S**p`` at the head), sinuosity external."""
        return (np.sign(Q0) * self.sinuosity
                * (np.abs(Q_s_0) / (self.closure.k_Qs * self.intermittency
                                    * np.abs(Q0))) ** (1.0 / self.p))

    def _check_confluence_sizes(self):
        """The three-node junction cell reaches to the confluence's second
        interior node and each tributary's second-to-last node, so adjacent
        segments must be long enough. Fail clearly, not with an IndexError."""
        for i, s in enumerate(self._segs):
            if len(self._up[i]) > 1:
                if self._lengths[i] < 3:
                    raise ValueError(
                        "confluence segment %r needs >= 3 nodes (has %d)"
                        % (s, self._lengths[i]))
                for j in self._up[i]:
                    if self._lengths[j] < 2:
                        raise ValueError(
                            "tributary segment %r into confluence %r needs >= 2 "
                            "nodes (has %d)"
                            % (self._segs[j], s, self._lengths[j]))

    def _compute_land_areas(self):
        """Confluence land area per segment: the sum over tributaries of
        (half the gap to the confluence) times the tributary's end width, plus
        (half the first mainstem cell) times the mainstem's first width -- GRLP's
        ``compute_land_areas_around_confluences``. ``None`` where not a confluence."""
        land = [None] * len(self._segs)
        for i in range(len(self._segs)):
            if len(self._up[i]) <= 1:
                continue
            above = 0.0
            for j in self._up[i]:
                half_dx = (self.x[i][0] - self.x[j][-1]) / 2.0
                above += half_dx * self.B[j][-1]
            half_dx_below = (self.x[i][1] - self.x[i][0]) / 2.0
            below = half_dx_below * self.B[i][0]
            land[i] = above + below
        return land

    # ------------------------------------------------------------------ #
    # Assembly (lifted math, network data access)
    # ------------------------------------------------------------------ #

    def _face_conductance(self, z_up, z_down, Q, x_up, x_down, C0):
        """Shared junction-face sediment-flux coefficient: ``conductance * dz =
        k_Qs I Q (S/sinuosity)**p`` at Picard convergence. This is the flux
        coefficient itself, NOT the linearized (p) Jacobian dQ_s/dS -- using the
        Jacobian under-applies distributed sources by exactly ``1/p`` at every
        confluence (the 6/7 fix)."""
        L_face = x_down - x_up
        return (C0 * Q * (np.abs(z_up - z_down) / L_face) ** self.p_conductance
                / L_face)

    def _assemble(self, Z, dt, C0, src, time_diag, z_hist, Vhist):
        """Build the global sparse LHS and RHS for one Picard iterate.

        ``Z`` is the current-iterate elevation (list of per-segment arrays); ``src``
        is the frozen right-hand-side history (the elevation history plus source
        terms) and ``time_diag`` is the time-derivative diagonal (3/2 for uniform
        BDF2, the variable-step value otherwise, 1 for the startup step).

        The elevation system is assembled first, then row-scaled by the storage
        Jacobian ``J = dV/dz`` and its RHS history swapped into volume space (the
        volume-first transform): ``z_hist`` is the flat elevation history already
        folded into ``src`` (subtracted off so only sources/boundaries are scaled),
        and ``Vhist`` is the matching flat V-space history from the caller."""
        starts, lengths = self._starts, self._lengths
        n = self._n
        p, twop = self.p, 2.0 * self.p
        rows, cols, vals = [], [], []
        RHS = np.zeros(n)
        for si in range(len(self._segs)):
            offset = starts[si]
            L = lengths[si]
            z, x, Q, B = Z[si], self.x[si], self.Q[si], self.B[si]
            up_ids, down_id = self._up[si], self._down[si]
            for i in range(L):
                g = offset + i
                is_confluence = (i == 0 and len(up_ids) > 1)
                down_is_confluence = (
                    i == L - 1 and down_id is not None
                    and len(self._up[down_id]) > 1)
                up_is_confluence = (i == 1 and len(up_ids) > 1)

                # ===== multi-tributary junction: shared-flux three-node cell ====
                if is_confluence:
                    A = self._land_area[si]
                    cond_down = self._face_conductance(
                        z[0], z[1], 0.5 * (Q[0] + Q[1]), x[0], x[1], C0)
                    cond_sum = cond_down
                    rows.append(g); cols.append(g + 1)
                    vals.append(-cond_down / A)
                    for j in up_ids:
                        upg = starts[j] + lengths[j] - 1
                        cond_up = self._face_conductance(
                            Z[j][-1], z[0], self.Q[j][-1],
                            self.x[j][-1], x[0], C0)
                        cond_sum += cond_up
                        rows.append(g); cols.append(upg)
                        vals.append(-cond_up / A)
                    rows.append(g); cols.append(g)
                    vals.append(time_diag + cond_sum / A)
                    RHS[g] = src[si][i]
                    continue
                if down_is_confluence:
                    dj = down_id
                    downg = starts[dj]
                    land = B[-1] * 0.5 * ((x[-1] - x[-2])
                                          + (self.x[dj][0] - x[-1]))
                    cond_downseg = self._face_conductance(
                        z[-1], Z[dj][0], Q[-1], x[-1], self.x[dj][0], C0)
                    cond_up = self._face_conductance(
                        z[-2], z[-1], 0.5 * (Q[-2] + Q[-1]), x[-2], x[-1], C0)
                    rows.append(g); cols.append(g - 1)
                    vals.append(-cond_up / land)
                    rows.append(g); cols.append(downg)
                    vals.append(-cond_downseg / land)
                    rows.append(g); cols.append(g)
                    vals.append(time_diag + (cond_up + cond_downseg) / land)
                    RHS[g] = src[si][i]
                    continue
                if up_is_confluence:
                    land = B[1] * 0.5 * ((x[1] - x[0]) + (x[2] - x[1]))
                    cond_up = self._face_conductance(
                        z[0], z[1], 0.5 * (Q[0] + Q[1]), x[0], x[1], C0)
                    cond_down = self._face_conductance(
                        z[1], z[2], 0.5 * (Q[1] + Q[2]), x[1], x[2], C0)
                    rows.append(g); cols.append(g - 1)
                    vals.append(-cond_up / land)
                    rows.append(g); cols.append(g + 1)
                    vals.append(-cond_down / land)
                    rows.append(g); cols.append(g)
                    vals.append(time_diag + (cond_up + cond_down) / land)
                    RHS[g] = src[si][i]
                    continue

                # ----- upstream neighbor (or head ghost) -----
                if i > 0:
                    up_g = g - 1
                    z_up, x_up, Q_up = z[i - 1], x[i - 1], Q[i - 1]
                    is_head = False
                elif len(up_ids) == 0:
                    is_head = True
                    up_g = None
                    x_up = 2 * x[0] - x[1]
                    z_up = z[0] + self._S0[si] * (x[0] - x_up)
                    Q_up = 2 * Q[0] - Q[1]
                else:                               # single upstream segment
                    is_head = False
                    j = up_ids[0]
                    up_g = starts[j] + lengths[j] - 1
                    z_up, x_up, Q_up = Z[j][-1], self.x[j][-1], self.Q[j][-1]

                # ----- downstream neighbor (or outlet ghost) -----
                if i < L - 1:
                    down_g = g + 1
                    z_down, x_down, Q_down = z[i + 1], x[i + 1], Q[i + 1]
                    is_outlet = False
                elif down_id is None:
                    is_outlet = True
                    down_g = None
                    x_down = self.x_bl if self.x_bl is not None \
                        else 2 * x[-1] - x[-2]
                    z_down = self.z_bl
                    Q_down = 2 * Q[-1] - Q[-2]
                else:
                    is_outlet = False
                    dj = down_id
                    down_g = starts[dj]
                    z_down, x_down, Q_down = Z[dj][0], self.x[dj][0], self.Q[dj][0]

                # ----- interior stencil -----
                dx_up = x[i] - x_up
                dx_down = x_down - x[i]
                dx_2c = x_down - x_up
                dQ_2c = Q_down - Q_up
                S = np.abs(z_down - z_up) / dx_2c
                C1 = C0 * S ** self.p_conductance * Q[i] / B[i]
                if Q[i] != 0:
                    dQ_Q = dQ_2c / Q[i]
                    C1_dQ_Q = None
                else:
                    # no discharge at the node: C1 is zero, and C1 dQ / Q is
                    # its limit as Q -> 0, C0 S**(p-1) dQ / B (the change of
                    # the flux along the river with the discharge alone)
                    dQ_Q = 0.0
                    C1_dQ_Q = C0 * S ** self.p_conductance * dQ_2c / B[i]
                center = -C1 / dx_2c * (twop * (-1 / dx_up - 1 / dx_down)) + time_diag
                left = -C1 / dx_2c * (twop / dx_up - dQ_Q / dx_2c)
                right = -C1 / dx_2c * (twop / dx_down + dQ_Q / dx_2c)
                if C1_dQ_Q is not None:
                    left += C1_dQ_Q / dx_2c ** 2
                    right -= C1_dQ_Q / dx_2c ** 2
                rhs_g = src[si][i]
                if is_head:                         # sediment-flux Neumann
                    right = -C1 / dx_2c * twop * (1 / dx_up + 1 / dx_down)
                    rhs_g += self._S0[si] * C1 * (twop / dx_up - dQ_Q / dx_2c)
                    if C1_dQ_Q is not None:
                        rhs_g -= self._S0[si] * C1_dQ_Q / dx_2c
                if is_outlet:                       # base-level Dirichlet
                    rhs_g += z_down * C1 / dx_2c * (
                        twop * (1 / (x[-1] - x[-2]) + 1 / (x_down - x[-1])) / 2.0
                        + dQ_Q / dx_2c)
                    if C1_dQ_Q is not None:
                        rhs_g += z_down * C1_dQ_Q / dx_2c ** 2
                rows.append(g); cols.append(g)
                vals.append(center)
                if up_g is not None:
                    rows.append(g); cols.append(up_g)
                    vals.append(left)
                if down_g is not None:
                    rows.append(g); cols.append(down_g)
                    vals.append(right)
                RHS[g] = rhs_g
        # Volume-first transform: conserve stored sediment volume V, not elevation z.
        # Row-scale the elevation system by the storage Jacobian J = dV/dz at the
        # iterate, and carry the RHS history in V-space with the nonlinear-map
        # correction Vcorr = time_diag*(J*z - V(z)). RHS - z_hist is the non-history
        # part (sources + boundary terms), which scales by J; the history becomes
        # Vhist. Rectangular valley: J constant, Vcorr = 0, Vhist = J*z_hist -> an
        # exact row-scaling (constant-B solution unchanged). A z-varying valley makes
        # it a genuine change that conserves volume and keeps BDF2 second-order.
        Z_flat = np.concatenate(Z)
        Jstore = self.geometry.storage_jacobian(Z_flat)
        Vcorr = time_diag * (Jstore * Z_flat - self.geometry.storage_volume(Z_flat))
        vals = vals * Jstore[rows]
        LHS = sparse.csr_matrix((vals, (rows, cols)), shape=(n, n))
        RHS = Vhist + Vcorr + Jstore * (RHS - z_hist)
        return LHS, RHS

    # ------------------------------------------------------------------ #
    # Valley-width modes: conservative face-flux assembly
    # ------------------------------------------------------------------ #
    #
    # With ``width_mode`` set, the sediment flux is evaluated on every face from
    # the face's discharge, slope and valley width, and each node's volume
    # balances the fluxes through its faces. The closure supplies the flux law:
    # "valley" fills the valley wall to wall (``sediment_discharge_fixed_width``),
    # and "capped" lets the channel self-form until it reaches the walls
    # (``sediment_discharge_capped``). The regime can differ face to face and
    # change as the slope changes, so a flux form -- not the GRLP interior stencil,
    # which assumes one ``p`` and ``Q_s`` linear in ``Q`` -- is what keeps the
    # mass balance exact across a switch. Picard relinearizes the conductance
    # ``Q_s / (S dx)`` on each iterate. The transport width is the valley width at
    # the bed elevation, from the storage geometry (the network ``B`` for the
    # default rectangular valley). Node storage areas follow GRLP's land areas, so
    # the volume-first transform applies unchanged.

    def _build_faces(self):
        """Index every face once (topology is fixed): its upstream and downstream
        global nodes (``-1`` at a head or the outlet), discharge, length, and the
        nodes whose valley widths it averages; and each node's storage length."""
        starts, lengths = self._starts, self._lengths
        up_n, dn_n, Qf, dxf, wa, wb = [], [], [], [], [], []
        Lnode = np.zeros(self._n)

        def face(u, d, Q, dx, a, b):
            up_n.append(u); dn_n.append(d); Qf.append(Q); dxf.append(dx)
            wa.append(a); wb.append(b)

        for si in range(len(self._segs)):
            g0, L = starts[si], lengths[si]
            x, Q = self.x[si], self.Q[si]
            for i in range(L - 1):
                face(g0 + i, g0 + i + 1, 0.5 * (Q[i] + Q[i + 1]),
                     x[i + 1] - x[i], g0 + i, g0 + i + 1)
            ups = self._up[si]
            if not ups:                                   # channel head: supply
                face(-1, g0, Q[0], x[1] - x[0], g0, g0)
            for j in ups:                                 # links into this segment
                gj = starts[j] + lengths[j] - 1
                gap = x[0] - self.x[j][-1]
                if len(ups) > 1:                          # confluence: trib values
                    face(gj, g0, self.Q[j][-1], gap, gj, gj)
                else:
                    face(gj, g0, 0.5 * (self.Q[j][-1] + Q[0]), gap, gj, g0)
            if self._down[si] is None:                    # outlet: base level
                x_down = self.x_bl if self.x_bl is not None else 2 * x[-1] - x[-2]
                face(g0 + L - 1, -1, Q[-1], x_down - x[-1], g0 + L - 1,
                     g0 + L - 1)

        # storage length per node: half the distance to each neighbor (the ghost
        # spacing at a head, the base-level distance at the outlet); a confluence
        # node uses GRLP's land area, already in width x length.
        self._fu = np.array(up_n); self._fd = np.array(dn_n)
        self._fQ = np.abs(np.array(Qf, float)); self._fdx = np.array(dxf, float)
        self._fwa = np.array(wa); self._fwb = np.array(wb)
        half = 0.5 * self._fdx
        for f in range(len(self._fdx)):
            u, d = self._fu[f], self._fd[f]
            if u < 0:                                     # head: ghost half-cell
                Lnode[d] += half[f]
            if d < 0:
                Lnode[u] += half[f]
                continue
            if u >= 0:
                Lnode[u] += half[f]
                Lnode[d] += half[f]
        B_flat = np.concatenate(self.B)
        area = B_flat * Lnode
        for si in range(len(self._segs)):
            if self._land_area[si] is not None:           # confluence node
                area[starts[si]] = self._land_area[si]
        self._node_area = area
        # channel heads: first node -> segment position (its supply or slope is
        # read from the network with the discharge, per head)
        self._head_seg = {}
        for si in range(len(self._segs)):
            if not self._up[si]:
                self._head_seg[starts[si]] = si

    def _read_floor(self):
        """The optional non-erodible floor: segment field ``z_floor`` (elevation
        below which the bed cannot erode), flat in node order; ``None`` if absent.
        Needs a width mode (face-flux assembly) and the rectangular valley."""
        try:
            fl = np.concatenate([np.asarray(self.network.get_segment_field(s, "z_floor"),
                                            float) for s in self._segs])
        except KeyError:
            return None
        if self.width_mode is None:
            raise NotImplementedError("a z_floor needs width_mode 'valley' or 'capped'")
        if not isinstance(self.geometry, RectangularValley):
            raise NotImplementedError("a z_floor needs the rectangular valley geometry")
        return fl

    def _face_flux_law(self, Q, S, B_valley):
        """Sediment flux on faces of slope ``S`` (channel slope, signed)."""
        if self.width_mode == "valley":
            return self.closure.sediment_discharge_fixed_width(
                Q, S, B_valley, self.intermittency)
        return self.closure.sediment_discharge_capped(
            Q, S, B_valley, self.intermittency)

    def face_state(self, Z=None):
        """Diagnostic face state for a valley-width mode: discharge, signed channel
        slope, valley width, channel width, wall-bound flag and sediment flux on
        every interior, link and outlet face (heads excluded). ``Z`` defaults to the
        network's current elevation."""
        if self.width_mode is None:
            raise ValueError("face_state needs a width_mode")
        Z_flat = np.concatenate(self._pull_z() if Z is None else Z)
        S, Bv = self._face_slope_width(Z_flat)
        keep = self._fu >= 0
        Q, S, Bv = self._fQ[keep], S[keep], Bv[keep]
        if self.width_mode == "valley":
            b = Bv.copy()
        else:
            b = self.closure.effective_channel_width(Q, S, Bv)
        Qs = np.where(S > 0, self._face_flux_law(Q, S, Bv), 0.0)
        floor = self._read_floor()
        if floor is not None and self.floor_scale is not None:
            up = self._fu[keep]
            cover = np.maximum(Z_flat[up] - floor[up], 0.0)
            Qs = Qs * -np.expm1(-cover / self.floor_scale)
        out = dict(Q=Q, S=S, B_valley=Bv, b=b, wall_bound=b >= Bv, Q_s=Qs)
        if floor is not None:
            out["cover"] = Z_flat[self._fu[keep]] - floor[self._fu[keep]]
        if self._floor_info is not None:            # bypass fluxes, last iterate
            out["Q_s_actual"] = self._floor_info["flux"][keep]
            out["on_floor"] = np.zeros(len(Q), bool) if self._active is None \
                else self._active[self._fu[keep]]
        return out

    def _face_slope_width(self, Z_flat):
        Bnode = np.asarray(self.geometry.valley_width(Z_flat), float)
        Bv = 0.5 * (Bnode[self._fwa] + Bnode[self._fwb])
        zu = np.where(self._fu >= 0, Z_flat[np.maximum(self._fu, 0)], np.nan)
        zd = np.where(self._fd >= 0, Z_flat[np.maximum(self._fd, 0)], self.z_bl)
        S = (zu - zd) / self._fdx / self.sinuosity
        return S, Bv

    def _face_terms(self, Z, dt, src, time_diag, floor=None, active=None):
        """What both face assemblies share: the face fluxes, conductances and cover
        terms on the current iterate, the head supplies, the per-node weights, the
        starting diagonal and right-hand side, the active set and the face fluxes
        out of it (see :meth:`_assemble_faces`)."""
        n = self._n
        Z_flat = np.concatenate(Z)
        S, Bv = self._face_slope_width(Z_flat)
        head = self._fu < 0
        # conductance Q_s / (z_u - z_d), from the flux law on the current iterate. No
        # sediment moves up an adverse bed slope: such a face carries nothing, so a pool
        # behind a sill (e.g. a bedrock high) traps sediment and fills.
        with np.errstate(divide="ignore", invalid="ignore"):
            Qs = np.where(S > 0, self._face_flux_law(self._fQ, S, Bv), 0.0)
            cond = np.where(S > 0, Qs / (S * self.sinuosity * self._fdx), 0.0)
        # Cover factor: flux = K(S) g(h_u). The slope part stays Picard (g lagged in the
        # conductance); the cover part is linearized in z_u (Newton), F ~ g c (z_u - z_d)
        # + K g'(h*) (z_u - z_u*), which a lagged g alone cannot converge on a thin cover.
        kgp = np.zeros(len(S))
        if floor is not None and self.floor_scale is not None:
            up = np.maximum(self._fu, 0)
            h = Z_flat[up] - floor[up]
            hp = np.maximum(h, 0.0)
            g = np.where(self._fu >= 0, -np.expm1(-hp / self.floor_scale), 1.0)
            # g' from above at h <= 0 too, so a node below the floor is pushed back by
            # Newton; at convergence z_u = z_u* and that term vanishes (g = 0 there).
            kgp = np.where(self._fu >= 0,
                           Qs * np.exp(-hp / self.floor_scale) / self.floor_scale, 0.0)
            Qs, cond = Qs * g, cond * g
        # head supply: the head's Q_s_0 (its own, else the network's), else the
        # flux at the head slope S0
        Qs_head = np.zeros(len(S))
        for f in np.nonzero(head)[0]:
            si = self._head_seg[self._fd[f]]
            if self._Q_s_0_head[si] is not None:
                Qs_head[f] = self._Q_s_0_head[si]
            else:
                S0 = self._S0_field[si] / self.sinuosity
                Qs_head[f] = self._face_flux_law(self._fQ[f], S0, Bv[f])
        w = dt / ((1.0 - self.lambda_p) * self._node_area)     # per node
        diag = np.full(n, time_diag)
        RHS = np.concatenate(src).astype(float).copy()
        act = np.zeros(n, bool) if active is None else np.asarray(active, bool)
        # actual face fluxes on this iterate: the head supply, the capacity, or, out of
        # an active node, its bypass flux (inflow + loss to the floor this step)
        flux = np.where(self._fu < 0, Qs_head, Qs)
        out_req = np.zeros(n)
        if act.any():
            src_flat = RHS.copy()
            internal = self._fd >= 0
            for _ in range(int(act.sum()) + 1):           # settle chained active nodes
                inflow = np.bincount(self._fd[internal], flux[internal], minlength=n)
                td = np.broadcast_to(time_diag, (n,))
                out_req[act] = (inflow[act] + (src_flat[act] - td[act] * floor[act])
                                / w[act])
                byp = (self._fu >= 0) & act[np.maximum(self._fu, 0)]
                new = np.where(byp, out_req[np.maximum(self._fu, 0)], flux)
                if np.array_equal(new, flux):
                    break
                flux = new
        cap_out = np.full(n, np.inf)
        down = self._fu >= 0
        cap_out[self._fu[down]] = Qs[down]
        self._floor_info = dict(out_req=out_req, cap_out=cap_out, flux=flux)
        return Z_flat, cond, kgp, Qs_head, w, diag, RHS, act, flux

    def _face_system(self, rows, cols, vals, diag, RHS, act, floor, Z_flat,
                     time_diag, z_hist, Vhist):
        """The sparse system from the face triplets and the diagonal, through the
        volume-first transform (see :meth:`_assemble_faces`)."""
        n = self._n
        if act.any():                                    # held on the floor
            diag[act] = 1.0
            RHS[act] = floor[act]
        rows = np.concatenate([np.asarray(rows, dtype=np.intp), np.arange(n)])
        cols = np.concatenate([np.asarray(cols, dtype=np.intp), np.arange(n)])
        vals = np.concatenate([np.asarray(vals, dtype=float), diag])
        Jstore = self.geometry.storage_jacobian(Z_flat)
        Vcorr = time_diag * (Jstore * Z_flat - self.geometry.storage_volume(Z_flat))
        vals = vals * Jstore[rows]
        LHS = sparse.csr_matrix((vals, (rows, cols)), shape=(n, n))
        RHS = Vhist + Vcorr + Jstore * (RHS - z_hist)
        return LHS, RHS

    def _assemble_faces_loop(self, Z, dt, src, time_diag, z_hist, Vhist, floor=None,
                             active=None):
        """:meth:`_assemble_faces` one face at a time in Python: the reference
        that the numpy assembly is checked against, bit for bit
        (tests/test_face_assembly_vectorized.py). Kept, private, until it is
        agreed that it can go."""
        Z_flat, cond, kgp, Qs_head, w, diag, RHS, act, flux = self._face_terms(
            Z, dt, src, time_diag, floor, active)
        rows, cols, vals = [], [], []
        for f in range(len(self._fu)):
            u, d = self._fu[f], self._fd[f]
            if u < 0:
                RHS[d] += w[d] * Qs_head[f]
                continue
            if act[u]:                                   # bypass, explicit
                if d >= 0:
                    RHS[d] += w[d] * flux[f]
                continue
            c = cond[f]
            diag[u] += w[u] * c
            if kgp[f]:                                   # cover term, linearized in z_u
                diag[u] += w[u] * kgp[f]
                RHS[u] += w[u] * kgp[f] * Z_flat[u]
                if d >= 0 and not act[d]:
                    rows.append(d); cols.append(u); vals.append(-w[d] * kgp[f])
                    RHS[d] -= w[d] * kgp[f] * Z_flat[u]
            if d < 0:                                    # base level, Dirichlet
                RHS[u] += w[u] * c * self.z_bl
                continue
            rows.append(u); cols.append(d); vals.append(-w[u] * c)
            if not act[d]:
                diag[d] += w[d] * c
                rows.append(d); cols.append(u); vals.append(-w[d] * c)
        return self._face_system(rows, cols, vals, diag, RHS, act, floor, Z_flat,
                                 time_diag, z_hist, Vhist)

    def _assemble_faces(self, Z, dt, src, time_diag, z_hist, Vhist, floor=None,
                        active=None):
        """Face-flux counterpart of :meth:`_assemble` (same return, same volume-first
        transform), used when ``width_mode`` is set.

        With a non-erodible ``floor`` (flat, one value per node) and the boolean
        ``active`` set of nodes held on it, an active node keeps ``z = floor`` and
        passes on what it receives: the flux out of it is its inflow plus whatever it
        lost reaching the floor this step (bypass), not its transport capacity. The
        bypass flux enters the next node explicitly (relinearized by Picard). The
        per-node bypass flux and the capacity of each node's downstream face are
        stored in ``self._floor_info`` for the active-set update."""
        Z_flat, cond, kgp, Qs_head, w, diag, RHS, act, flux = self._face_terms(
            Z, dt, src, time_diag, floor, active)
        # The loop of _assemble_faces_loop, face by face, as arrays. Each node's
        # diagonal and right-hand side receive the same terms in the same order
        # (faces in order, and within a face in the loop's order: np.add.at adds
        # repeated indices one after another), and the triplets are listed in the
        # loop's order, so the system is the loop's bit for bit.
        fu, fd = self._fu, self._fd
        u, d = np.maximum(fu, 0), np.maximum(fd, 0)
        head = fu < 0
        has_d = fd >= 0
        bypass = ~head & act[u]                          # out of an active node
        live = ~head & ~bypass                           # carries its capacity
        free_d = has_d & ~act[d]
        cover = live & (kgp != 0)                        # cover term, in z_u
        wu, wd = w[u], w[d]
        m = np.stack([live, cover, live & free_d], axis=1)
        np.add.at(diag, np.stack([u, u, d], axis=1)[m],
                  np.stack([wu * cond, wu * kgp, wd * cond], axis=1)[m])
        into_d = np.where(head, wd * Qs_head, wd * flux)  # supply, or bypass
        m = np.stack([head | (bypass & has_d), cover, cover & free_d,
                      live & ~has_d], axis=1)
        np.add.at(RHS, np.stack([d, u, d, u], axis=1)[m],
                  np.stack([into_d, wu * kgp * Z_flat[u], -(wd * kgp * Z_flat[u]),
                            wu * cond * self.z_bl], axis=1)[m])
        t = np.stack([cover & free_d, live & has_d, live & free_d], axis=1)
        rows = np.stack([d, u, d], axis=1)[t]
        cols = np.stack([u, d, u], axis=1)[t]
        vals = np.stack([-wd * kgp, -wu * cond, -wd * cond], axis=1)[t]
        return self._face_system(rows, cols, vals, diag, RHS, act, floor, Z_flat,
                                 time_diag, z_hist, Vhist)

    # ------------------------------------------------------------------ #
    # Newton on the face-flux residual (retakes a step Picard cannot converge)
    # ------------------------------------------------------------------ #
    #
    # Picard lags the conductance K(S) g(h_u) / S, which switches off on an adverse face
    # (K = 0) and on a node cut to the floor (g = 0). Where a face's capacity is far
    # above its neighbors' (a hanging tributary junction, 1e4 times on the Moose
    # Lake-Kettle), each linear solve then sees that face either shut or wide open and
    # the iterates swing by hundreds of meters. Newton solves the same equations, R(z) =
    # A(z) z - b(z) from the face assembly (whose cover terms cancel at the
    # linearization point), with the face derivatives in the Jacobian, by the engine's
    # damped Newton, with trial iterates kept above the bound the step itself obeys.

    def _newton_applies(self, floor):
        """Newton needs the face assembly and no active set (the bypass is explicit)."""
        return self.width_mode is not None and (floor is None or self.floor_scale is not None)

    def _newton_jacobian(self, LHS, Z_flat, cond, kgp, w, floor):
        """The Picard matrix plus the slope and cover derivatives it lags.

        A face carries F = K(S) g(h_u); Picard puts c = K g / (S dx) on its stencil and,
        for the cover, K g'(h_u) on z_u. The exact slope derivative is p_eff c, with
        p_eff = d ln K / d ln S of the regime the face is in (5/6 self-formed and 33/20
        wall-bound for sand; taken from the closure's own law by a log-ratio central
        difference, exact on a power-law branch). The tangent is added only where
        p_eff > 1: there the lag oscillates (contraction -(p - 1)); where p_eff <= 1 the
        lagged conductance is a secant that stays finite as S -> 0, where the tangent of
        S**(5/6) is infinite. On a node below the floor g = 0 is flat, so the cover term
        (g' from above in the assembly) is taken out of the Jacobian there."""
        S, Bv = self._face_slope_width(Z_flat)
        live = (self._fu >= 0) & (S > 0)
        pe = np.zeros(len(S))
        eps = 1e-6
        hi = self._face_flux_law(self._fQ[live], S[live] * (1 + eps), Bv[live])
        lo = self._face_flux_law(self._fQ[live], S[live] * (1 - eps), Bv[live])
        pe[live] = np.log(hi / lo) / np.log((1 + eps) / (1 - eps))
        e = np.where(live, np.maximum(pe - 1.0, 0.0) * cond, 0.0)
        u, d = np.maximum(self._fu, 0), np.maximum(self._fd, 0)
        has_d = self._fd >= 0
        kill = np.zeros(len(S))
        if floor is not None and self.floor_scale is not None:
            below = (self._fu >= 0) & (Z_flat[u] < floor[u])
            kill[below] = kgp[below]
        wu, wd = w[u], w[d]
        # (row, col, value) on each face's stencil: slope tangent on (u,u) (u,d) (d,u)
        # (d,d); the cover term out of (u,u) and (d,u)
        t = np.stack([e != 0, (e != 0) & has_d, (e != 0) & has_d, (e != 0) & has_d,
                      kill != 0, (kill != 0) & has_d], axis=1)
        rows = np.stack([u, u, d, d, u, d], axis=1)[t]
        cols = np.stack([u, d, u, d, u, u], axis=1)[t]
        vals = np.stack([wu * e, -wu * e, -wd * e, wd * e, -wu * kill, wd * kill],
                        axis=1)[t]
        if rows.size == 0:
            return LHS
        Jstore = self.geometry.storage_jacobian(Z_flat)
        return LHS + sparse.csr_matrix((vals * Jstore[rows], (rows, cols)),
                                       shape=LHS.shape)

    def _newton_step(self, zold, dt, source, time_diag, z_hist, Vhist, floor, tol,
                     max_iter):
        """Solve one step by the engine's Newton iteration
        (:func:`~fluvtree.solvers.engine.newton`) from ``zold``; returns (Z,
        converged, imbalance), the imbalance as the largest equivalent bed-elevation
        change [m]. The line search decreases the residual's 2-norm, not its
        largest row: the Jacobian keeps Picard's secant where the slope tangent is
        not added (:meth:`_newton_jacobian`).

        ``source(Z)`` gives the per-segment right-hand side (history + sources) on an
        iterate. Trial iterates are kept at or above min(floor, src / time_diag), with
        ``src`` of the present iterate: below the floor a node's outflow is zero and
        its inflow is not negative, so the step's own solution is there (for backward
        Euler, above the floor itself). A Jacobian that is not finite (a slope
        derivative 0/0 on faces with no transport) makes the step's result not
        finite, which :meth:`evolve` reports."""
        Jfun = self.geometry.storage_jacobian
        lo, finite = None, True

        def split(zf):
            return [zf[a:a + m].copy() for a, m in zip(self._starts, self._lengths)]

        def residual(zf):
            Z = split(zf)
            LHS, RHS = self._assemble_faces(Z, dt, source(Z), time_diag, z_hist, Vhist,
                                            floor, None)
            return LHS @ zf - RHS

        def linearize(zf):
            nonlocal lo, finite
            Z = split(zf)
            src = source(Z)
            if floor is not None:
                lo = np.minimum(floor, np.concatenate(src) / time_diag)
            LHS, _ = self._assemble_faces(Z, dt, src, time_diag, z_hist, Vhist, floor,
                                          None)
            _, cond, kgp, _, w, _, _, _, _ = self._face_terms(Z, dt, src, time_diag,
                                                              floor, None)
            J = self._newton_jacobian(LHS, zf, cond, kgp, w, floor).tocsc()
            finite = bool(np.all(np.isfinite(J.data)))
            return J, 1.0 / Jfun(zf)

        zf, _, norm, _ = newton(
            np.concatenate(zold), residual, linearize, tol, max_iter,
            measure=lambda zf, R: np.max(np.abs(R / Jfun(zf))),
            project=None if floor is None else lambda zf: np.maximum(zf, lo),
            merit=np.linalg.norm)
        if not finite:                         # no Newton step: the engine stopped
            zf = np.full_like(zf, np.nan)
        return split(zf), bool(norm < tol), float(norm)

    def _non_finite_message(self, Z, method, dt):
        """What the error says when a step leaves the bed not finite: where, and,
        in a width mode, how many faces carried no sediment downhill at the start of
        the step (a transport law with a threshold of motion gives none below it)."""
        bad = np.nonzero(~np.isfinite(np.concatenate(Z)))[0]
        si = int(np.searchsorted(self._starts, bad[0], side="right") - 1)
        msg = ("DiffusionSolver: the %s solve of a step of %g s left the bed not finite "
               "at %d of %d nodes (first: segment %r, node %d); the step is not written to "
               "the network." % (method, dt, bad.size, self._n, self._segs[si],
                                 int(bad[0] - self._starts[si])))
        if self.width_mode is not None:
            z0 = np.concatenate(self._pull_z())
            S, Bv = self._face_slope_width(z0)
            live = (self._fu >= 0) & (S > 0)
            with np.errstate(all="ignore"):
                F = self._face_flux_law(self._fQ[live], S[live], Bv[live])
            idle = int(np.sum(F == 0))
            if idle:
                msg += (" At the start of the step %d of %d downhill faces carried no "
                        "sediment (below the threshold of motion of %s in "
                        "width_mode=%r?); the slope derivative of the Newton retake is "
                        "0/0 there."
                        % (idle, int(live.sum()), type(self.closure).__name__,
                           self.width_mode))
        return msg

    @property
    def step_weights(self):
        """Per-node time weights ``(a, b, c)`` of the last step taken (read-only).

        A dict of arrays, one value per node in the solver's flat node order
        (segments in network order, as ``np.concatenate`` of the segment fields),
        ``None`` before the first step. The step solved

            a V^{n+1} - b V^n + c V^{n-1} = dt (flux in - flux out + source)

        node by node, with ``V`` the stored sediment volume: variable-step BDF2,
        ``a = (1 + 2 w) / (1 + w)``, ``b = 1 + w``, ``c = w**2 / (1 + w)`` with
        ``w = dt / dt_prev``, or backward Euler, ``(1, 1, 0)``, on a self-starting
        or restarted step and at nodes held to a tapered floor that step. Because
        ``a`` and ``c`` differ from one and zero under BDF2, a sediment budget closes
        with these weights, not as ``V^{n+1} - V^n = dt F`` (over a run the two
        differ by ``sum [(1 - a) D_k + c D_{k-1}]``, ``D_k`` each step's change in
        ``V``). The arrays are copies: changing them does not change the solver."""
        if self._step_weights is None:
            return None
        return {k: np.array(v, dtype=float) for k, v in self._step_weights.items()}

    @property
    def cell_length(self):
        """The length of each node's cell [m], in the global node order, as the
        solver last read the network (read-only; a new array).

        With a ``width_mode``, the storage area of each node that the face-flux
        assembly divides by (``_node_area``, built in :meth:`_build_faces`) over
        the node's valley width. On GRLP's stencil (no ``width_mode``), which
        stores no lengths, the length its terms imply: half the distance to each
        neighbor (``(x_down - x_up) / 2``, with the ghost node one spacing above a
        head and base level below the outlet), and at a confluence GRLP's land
        area over the node's width. Either way the definition of
        :attr:`FiniteVolumeSolver.cell_length`: the full ghost half-cell at a
        head, and below a confluence the tributaries' and the cell's own
        valley-floor area over its own width."""
        B_flat = np.concatenate(self.B)
        if self.width_mode is not None:
            return self._node_area / B_flat
        L = np.empty(self._n)
        for si in range(len(self._segs)):
            g0, n, x = self._starts[si], self._lengths[si], self.x[si]
            if self._up[si]:
                x_up = self.x[self._up[si][0]][-1]       # the stencil's neighbor
            else:
                x_up = 2 * x[0] - x[1]                    # the head's ghost node
            if self._down[si] is not None:
                x_down = self.x[self._down[si]][0]
            else:
                x_down = self.x_bl if self.x_bl is not None else 2 * x[-1] - x[-2]
            L[g0:g0 + n] = 0.5 * (np.r_[x[1:], x_down] - np.r_[x_up, x[:-1]])
            if self._land_area[si] is not None:           # confluence node
                L[g0] = self._land_area[si] / self.B[si][0]
        return L

    # ------------------------------------------------------------------ #
    # Time stepping
    # ------------------------------------------------------------------ #

    def evolve(self, nt, dt, niter=3, tol=None, max_iter=100,
               source_rate=None, dynamic_source=None, iteration="auto"):
        """
        Advance ``nt`` BDF2 steps of ``dt`` [s], writing ``z`` back to the network.

        Time integration is **second-order BDF2** (as in GRLP), self-started with a
        single lower-order step the first time the solver runs -- a two-step method
        has no prior state to reach back to. The two-level history persists across
        ``evolve`` calls, so BDF2 engages from the second step onward even when the
        scheduler advances one step at a time; variable steps are exact (the weights
        use ``omega = dt / dt_prev``). A step more than ``1 + sqrt(2)`` times the one
        before it (``MAX_BDF2_STEP_RATIO``, the zero-stability limit of variable-step
        BDF2) is taken as backward Euler, and BDF2 resumes after it. A forcing
        changed between calls (the discharge, the valley width, a head's
        boundary, ``z_bl``, the source) is read at the call and held over it,
        the forcing at the end of each step, and keeps the history; a bed
        changed by another process, or base level moved in ``x``, restarts it
        (as in :meth:`fluvtree.solvers.finite_volume.FiniteVolumeSolver.evolve`).

        BDF2 is not bound-preserving: on a tapered floor (``floor_scale``), a node
        whose outflow has shut off still moves by the extrapolated history term. A
        node that a BDF2 iterate (Picard) or a BDF2 solve (Newton, which then
        re-solves from the step's start, as the engine's
        :func:`~fluvtree.solvers.engine.euler_where_below`) leaves below its floor is
        stepped as backward Euler for the rest of that step (inflow >= 0, outflow 0
        at zero cover, so the bound holds at convergence); every other node stays
        BDF2. The step then
        conserves ``a V^{n+1} - b V^n + c V^{n-1} = dt F`` at every node with per-node
        weights ``(a, b, c)``, not ``V^{n+1} - V^n = dt F``; the weights of the last
        step are :attr:`step_weights`, with which a budget kept from outside closes.

        Picard iteration relinearizes the nonlinear conductance on the current
        iterate while the RHS history is frozen at the step's start. With
        ``tol=None`` (default) it runs a fixed ``niter`` iterations (bit-for-bit
        comparable to GRLP's ``set_niter``); with ``tol`` set it iterates to
        ``max|z_k - z_{k-1}| < tol`` (``max_iter`` is the safety cap).

        ``source_rate`` (optional) is a *static* per-segment source rate [m/s] added
        to the bed evolution -- e.g. tectonic uplift/subsidence, which is a source in
        the mass balance (as in GRLP's ``set_uplift_rate``). Per-segment list, or a
        scalar broadcast to all nodes.

        ``dynamic_source`` (optional) is the hook for state-dependent source/sink
        physics -- e.g. gravel attrition, whose fining sink depends on ``Q_s`` and so
        must relinearize each iterate. It is called ``dynamic_source(z)`` every
        Picard iterate with the current per-segment elevation and returns a list of
        per-segment rates [m/s] added to the source term (as in GRLP's
        ``update_gravel_loss``). Both default ``None`` -- off, the common-module opt-in.

        ``iteration`` chooses the nonlinear iteration of a valley-width mode with no
        floor or the tapered floor (``floor_scale``); it needs ``tol``. ``"auto"``
        (default): Picard, and a step Picard does not converge in ``max_iter`` is
        retaken from its start by Newton (see :meth:`_newton_step`), so every step
        Picard converges is unchanged. ``"picard"``: Picard alone. ``"newton"``: Newton
        alone. Elsewhere (the self-formed stencil, the active-set floor, ``tol=None``)
        it is Picard as before.
        """
        if iteration not in ("auto", "picard", "newton"):
            raise ValueError("iteration must be 'auto', 'picard' or 'newton'")
        self._take_reach()
        nseg = len(self._segs)
        C0 = self._C0_per_dt * dt
        # static per-node source (m/s): the optional graph "source" field, plus the
        # optional source_rate argument (scalar broadcast or per-segment).
        src_rate = []
        for si, s in enumerate(self._segs):
            try:
                r = np.asarray(self.network.get_segment_field(s, "source"), float)
            except KeyError:
                r = 0.0
            if source_rate is not None:
                r = r + (source_rate if np.isscalar(source_rate)
                         else np.asarray(source_rate[si], float))
            src_rate.append(r)
        self._name_unused_sources()
        Z = self._pull_z()
        self._restart_where_changed(Z)
        floor = self._read_floor()
        if floor is not None and self._active is None and self.floor_scale is None:
            self._active = np.concatenate(Z) <= floor
        newton_ok = tol is not None and self._newton_applies(floor)
        if iteration == "newton" and not newton_ok:
            raise ValueError("iteration='newton' needs tol and a valley-width mode with no "
                             "floor or the tapered floor (floor_scale)")
        newton_only = iteration == "newton"
        for _ in range(int(nt)):
            if self._zold2 is not None and dt / self._dt_prev > MAX_BDF2_STEP_RATIO:
                # variable-step BDF2 is zero-stable only for step ratios up to
                # 1 + sqrt(2); a longer jump restarts it with a backward-Euler step
                # (the engine's weights are Euler's there; the history is dropped
                # too, as this step's history and fallback read it)
                self._zold2, self._dt_prev = None, None
            zold = [zi.copy() for zi in Z]              # z^n, frozen for this step
            zn_flat = np.concatenate(zold)
            Vn = self.geometry.storage_volume(zn_flat)
            if self._zold2 is not None:                 # BDF2: three-level history
                a_bdf, b, c = self._bdf2_weights(dt)
                zm_flat = np.concatenate(self._zold2)
                # V-space history: V is nonlinear in z, so difference the volumes,
                # not the elevations (b V^n - c V^{n-1}).
                Vm = self.geometry.storage_volume(zm_flat)
            # Nodes stepped as backward Euler this step: none, unless BDF2 leaves a
            # node below a tapered floor (below).
            euler = np.zeros(self._n, bool)

            def history(euler):
                """Per-node time weight and history (flat): BDF2, or backward Euler
                on the nodes in ``euler``; Euler everywhere on a self-starting step."""
                if self._zold2 is None:
                    return 1.0, zn_flat.copy(), Vn.copy()
                td = np.where(euler, 1.0, a_bdf) if euler.any() else a_bdf
                zh = np.where(euler, zn_flat, b * zn_flat - c * zm_flat)
                Vh = np.where(euler, Vn, b * Vn - c * Vm)
                return td, zh, Vh

            def static(z_hist):
                """Static part of the RHS history + source (frozen for the step); the
                dynamic source (if any) is added inside the Picard loop, recomputed
                on the current iterate."""
                return [zh + src_rate[si] * dt
                        for si, zh in enumerate(self._split(z_hist))]

            time_diag, z_hist, Vhist = history(euler)
            static_src = static(z_hist)
            converged = tol is None
            cap = int(niter) if tol is None else int(max_iter)
            if newton_only:
                cap = 0
            change = 0.0
            for _k in range(cap):
                if dynamic_source is not None:
                    dyn = dynamic_source(Z)
                    src = [static_src[si] + dyn[si] * dt for si in range(nseg)]
                else:
                    src = static_src
                if self.width_mode is None:
                    LHS, RHS = self._assemble(Z, dt, C0, src, time_diag, z_hist,
                                              Vhist)
                else:
                    LHS, RHS = self._assemble_faces(
                        Z, dt, src, time_diag, z_hist, Vhist, floor, self._active)
                out = spsolve(LHS, RHS)
                set_changed = False
                if floor is not None and self.floor_scale is None:
                    # active set: hold nodes that would cut below the floor; release
                    # nodes whose downstream face cannot carry what they must pass on
                    info = self._floor_info
                    newly = ~self._active & (out < floor)
                    release = self._active & (info["cap_out"] < info["out_req"]
                                              * (1 - 1e-9))
                    set_changed = bool(newly.any() or release.any())
                    self._active = (self._active | newly) & ~release
                    out = np.where(self._active, floor, out)
                if (floor is not None and self.floor_scale is not None
                        and self._zold2 is not None):
                    # BDF2 is not bound-preserving: a node whose outflow has shut off
                    # (cover factor 0) still moves by the extrapolated history term.
                    # Step such nodes as backward Euler, which is (inflow >= 0, and
                    # outflow 0 at h <= 0, so z^{n+1} >= z^n >= floor at convergence),
                    # and iterate on. The set only grows within a step.
                    under = ~euler & (out < floor)
                    if under.any():
                        euler = euler | under
                        time_diag, z_hist, Vhist = history(euler)
                        static_src = static(z_hist)
                        set_changed = True
                change = 0.0
                for si in range(nseg):
                    znew = out[self._starts[si]:self._starts[si] + self._lengths[si]]
                    if tol is not None:
                        change = max(change, float(np.max(np.abs(znew - Z[si]))))
                    Z[si] = znew
                if tol is not None and change < tol and not set_changed:
                    converged = True
                    break
            method = "Picard"
            if not converged and newton_ok and iteration != "picard":
                method = "Newton"

                def solve(td, hist):
                    """Newton from the step's start, with time weight ``td`` and
                    history ``hist = (z_hist, Vhist)``."""
                    zh, Vh = hist
                    s = static(zh)

                    def source(Zl):
                        if dynamic_source is None:
                            return s
                        dyn = dynamic_source(Zl)
                        return [s[si] + dyn[si] * dt for si in range(nseg)]
                    return self._newton_step(zold, dt, source, td, zh, Vh, floor, tol,
                                             max_iter)

                if (floor is not None and self.floor_scale is not None
                        and self._zold2 is not None):
                    # the engine's fallback: a node that BDF2 leaves below the
                    # tapered floor is stepped as backward Euler and Newton re-solves
                    # from the step's start, converged or not. The set (Picard's, if
                    # Picard ran) only grows within a step.
                    (Z, converged, change), under = euler_where_below(
                        solve, time_diag, np.stack([z_hist, Vhist]),
                        np.stack([zn_flat, Vn]),
                        lambda Z: ~euler & (np.concatenate(Z) < floor))
                    euler = euler | under
                else:
                    Z, converged, change = solve(time_diag, (z_hist, Vhist))
            if not converged:
                warnings.warn(
                    "%s did not converge to tol=%g in %d iterations "
                    "(last %s %g m); result may be under-converged."
                    % (method, tol, max_iter,
                       "change" if method == "Picard" else "imbalance", change),
                    RuntimeWarning)
            if not all(np.all(np.isfinite(zi)) for zi in Z):
                raise NonFiniteBedError(self._non_finite_message(Z, method, dt))
            # Per-node time weights of this step (read through ``step_weights``; a
            # budget with BDF2 closes as sum (a V^{n+1} - b V^n + c V^{n-1}) = dt F,
            # not V^{n+1} - V^n = dt F).
            wa, wb, wc = self._bdf2_weights(dt)
            self._step_weights = dict(a=np.where(euler, 1.0, wa),
                                      b=np.where(euler, 1.0, wb),
                                      c=np.where(euler, 0.0, wc))
            self._zold2 = zold                          # z^{n-1} for the next step
            self._dt_prev = dt
        self._push_z(Z)
        # advance the network clock, as the scheduler expects
        self.network.graph.graph["t"] = \
            self.network.graph.graph.get("t", 0.0) + int(nt) * dt
