"""
Finite-volume solver for the Exner balance, on the shared network.

Each node is a cell that stores sediment; each face between neighboring cells
carries one sediment flux; a cell changes by what crosses its faces,

    d V_i / dt = sum(Q_s in) - sum(Q_s out) + source_i .

This is the conservative (flux) form of the same sediment balance that
:class:`~fluvtree.solvers.diffusion.DiffusionSolver` solves by finite differences
after substituting and expanding the power law ``Q_s = k_Qs I Q S**p``. Keeping the
flux explicit is what lets it take *any* closure, and any mix of self-formed and
wall-bound faces: whatever leaves one cell enters the next, so sediment is conserved
whatever the flux law is.

**Channel width against valley width.** On every face the channel width is the
width the closure would form on its own, limited to the valley width ``B`` (or a width
imposed from outside), and the flux is that of the regime this puts the channel in:
the closure's self-formed law, or its fixed-width law at ``b`` where the channel is
wall-bound or its width imposed. The rule is the closures' own
(``TransportClosure.width_and_flux_in_valley``, the width from ``fluvtree.width``),
the same one that :class:`~fluvtree.solvers.diffusion.DiffusionSolver` uses in its
width modes. With ``valley_confined=True`` (the default) a channel that would outgrow
its valley becomes wall-bound.

**One nonlinear method.** The residual of a cell is its sediment imbalance over the
step. Newton iteration drives it to zero: each face flux is linearized by its
tangent, ``F + (dF/dS)(S - S*)``, which couples the same two cells as the flux
itself, and the update is damped (shortened) whenever the full step would not reduce
the imbalance. Every nonlinearity -- the slope exponent, the switch between
self-formed and wall-bound, a transport threshold -- enters through the flux
function and its slope derivative, which is taken numerically from the closure's own
flux so that the closure needs no extra method.

No sediment moves up an adverse bed slope: normal flow has no solution there, so
such a face carries nothing and a pool behind a sill traps sediment and fills.

Time integration is second-order BDF2 on the stored volume (self-started with one
first-order step), as in ``DiffusionSolver``. See docs/DESIGN-general-width.md. The
Newton iteration, the BDF2 weights, the Euler fallback at the rock and the step
control are the shared engine's (:mod:`fluvtree.solvers.engine`); this module
supplies the residual, the Jacobian, the fields and the boundaries.

**Rock under the alluvium.** Where the network carries the segment field
``z_floor``, every node has a second unknown, the rock surface ``z_r`` under the
alluvium of thickness ``h = z - z_r``, and a second row, its incision. Both are
solved in the same Newton iteration and step (door 3 of
docs/DESIGN-coupled-implicit-engine.md); see "Rock under the alluvium" below.
With ``hydraulics`` as well, the flow depth of every node is a third unknown,
and the rock is cut at the friction slope of its section, so that rock under a
lake is not cut; see "Rock under the alluvium with hydraulics" below.
This is the solver behind ``SandBed``, ``GravelBed`` and ``DiffusionProcess``
given ``rock_K``, confined by the valley or not: bare rock is ``StreamPower``,
thick alluvium the alluvial river alone, and ``rock_K = 0`` a fixed floor.
"""

import warnings

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve

from fluvtree.solvers.base import LongProfileSolver
from fluvtree.solvers.engine import euler_where_below, march, newton

#: optional segment field: a channel width imposed from outside, whatever the
#: cause [m] (nan = none)
IMPOSED_WIDTH_FIELD = "b_engineered"

#: optional segment field: the rock surface under the alluvium [m]
ROCK_FIELD = "z_floor"

#: largest exponent of the cover and exposure exp(-h/H): finite in float64 (exp
#: overflows past about 709) and far beyond any physical alluvium deficit
_EXP_CAP = 700.0


class FiniteVolumeSolver(LongProfileSolver):
    """
    Implicit finite-volume solver of the Exner balance on a :class:`RiverNetwork`.

    Parameters
    ----------
    network, closure, intermittency, sinuosity, geometry
        As for :class:`~fluvtree.solvers.base.LongProfileSolver`. The closure must
        supply ``sediment_discharge_fixed_width`` (and ``channel_width`` if it is
        ``self_formed``) when ``valley_confined`` is true or a width is imposed.
        The optional segment field ``b_engineered`` imposes a channel width.
    valley_confined : bool, optional
        ``True`` (default): the channel honors its valley width. ``False``: the
        self-formed width is used unlimited (the GRLP and SRLP behavior); with
        ``hydraulics``, at the friction slope of each section.
    hydraulics : GraduallyVariedFlow, optional
        ``None`` (default): normal flow, the friction slope equal to the bed slope.
        A :class:`~fluvtree.hydraulics.GraduallyVariedFlow`: backwater; the flow
        depth of every node is an unknown beside the bed, solved in the same
        Newton iteration ("Bed and water surface together" below), and the
        closure is given the friction slope. The segment fields ``h`` (flow depth)
        and ``water_surface`` are then written to the network as well. Its
        downstream boundary, the water surface at base level, may move in time:
        with the bed there (``base_level``) or on its own history
        (``water_level``); see :meth:`evolve`.
    floor_scale : float, optional
        With rock (segment field ``z_floor``): the thickness of alluvium ``H`` [m]
        in the cover ``g(h) = 1 - exp(-h/H)`` and the exposure ``exp(-h/H)``.
    rock_K, rock_m : optional
        With rock: its erodibility ``K`` (scalar, or one value or node array per
        segment) and discharge exponent ``m`` in ``K Q**m S``. ``rock_K = 0``
        (the default) is a fixed floor. ``rock_K`` is read at every
        :meth:`evolve`, so it may be reset between steps (as ``StreamPower.K``).
    rock_discharge : str, optional
        With rock: the segment field that the rock law takes as its ``Q``:
        ``"Q"`` (default), the discharge that the alluvium sees, or another,
        such as drainage area ``"A"`` for a law fitted as ``K A**m S``.

    After each :meth:`evolve` the segment fields ``b`` (channel width) and
    ``wall_bound`` are written to the network, each node carrying the value on its
    downstream face, and ``z_floor`` where there is rock.
    """

    def __init__(self, network, closure, intermittency=1.0, sinuosity=1.0,
                 geometry=None, valley_confined=True, hydraulics=None,
                 floor_scale=None, rock_K=0.0, rock_m=0.5, rock_discharge="Q"):
        super().__init__(network, closure, intermittency, sinuosity, geometry)
        self.valley_confined = bool(valley_confined)
        self.floor_scale = None if floor_scale is None else float(floor_scale)
        self.rock_K, self.rock_m = rock_K, float(rock_m)
        self.rock_discharge = rock_discharge
        self._rock_K = None           # per node during a step with rock, else None
        self._rock_Q = None           # the rock law's discharge, per node
        self._rock_written = None
        self._lake_face_sill = None   # per face: the outlet of its lake, else -1
        self._build_faces()
        self.hydraulics = hydraulics
        if hydraulics is not None:
            hydraulics.bind(self)

    # ------------------------------------------------------------------ #
    # One-time setup
    # ------------------------------------------------------------------ #

    def _build_faces(self):
        """Index every face: its upstream and downstream global nodes (``-1`` at
        a head or the outlet), discharge, length, and the two nodes whose valley
        widths it averages; and each cell's length. Built at construction, and
        again before a step where the discharge, the valley width, a head's
        boundary or the position of base level has changed."""
        starts, lengths = self._starts, self._lengths
        up_n, dn_n, Qf, dxf, wa, wb = [], [], [], [], [], []

        junction = []                 # faces from a tributary into a confluence

        def face(u, d, Q, dx, a, b, at_junction=False):
            up_n.append(u); dn_n.append(d); Qf.append(Q); dxf.append(dx)
            wa.append(a); wb.append(b); junction.append(at_junction)

        head_of = {}                  # head face -> its segment
        for si in range(len(self._segs)):
            g0, L = starts[si], lengths[si]
            x, Q = self.x[si], self.Q[si]
            for i in range(L - 1):
                face(g0 + i, g0 + i + 1, 0.5 * (Q[i] + Q[i + 1]),
                     x[i + 1] - x[i], g0 + i, g0 + i + 1)
            ups = self._up[si]
            if not ups:                                   # channel head: supply
                head_of[len(up_n)] = si
                face(-1, g0, Q[0], x[1] - x[0], g0, g0)
            for j in ups:                                 # links into this segment
                gj = starts[j] + lengths[j] - 1
                gap = x[0] - self.x[j][-1]
                if len(ups) > 1:                          # confluence: trib values
                    face(gj, g0, self.Q[j][-1], gap, gj, gj, at_junction=True)
                else:
                    face(gj, g0, 0.5 * (self.Q[j][-1] + Q[0]), gap, gj, g0)
            if self._segment_below[si] is None:           # outlet: base level
                x_down = self.x_bl if self.x_bl is not None else 2 * x[-1] - x[-2]
                face(g0 + L - 1, -1, Q[-1], x_down - x[-1], g0 + L - 1,
                     g0 + L - 1)

        self._fu = np.array(up_n); self._fd = np.array(dn_n)
        self._fQ = np.abs(np.array(Qf, float)); self._fdx = np.array(dxf, float)
        self._fwa = np.array(wa); self._fwb = np.array(wb)
        self._fjunction = np.array(junction)
        # a face with no water (a switched-off branch) carries no sediment
        self._wet = self._fQ > 0
        self._Q_safe = np.where(self._wet, self._fQ, 1.0)
        self._head = self._fu < 0
        self._outlet = self._fd < 0
        self._inner = ~self._head & ~self._outlet
        self._head_of = head_of

        # Cell length: half the distance to each neighbor (the ghost spacing at a
        # head, the base-level distance at the outlet). A cell below a confluence
        # is fed by several tributaries of different width; GRLP's land area there
        # is sum(half gap x tributary end width) + half first cell x own width,
        # and dividing by the cell's own width expresses it as a length.
        B_flat = np.concatenate(self.B)
        half = 0.5 * self._fdx
        Lcell = np.zeros(self._n)
        np.add.at(Lcell, self._fd[~self._outlet], half[~self._outlet])
        np.add.at(Lcell, self._fu[~self._head], half[~self._head])
        for si in range(len(self._segs)):
            ups = self._up[si]
            if len(ups) > 1:
                g0 = starts[si]
                above = sum(0.5 * (self.x[si][0] - self.x[j][-1]) * self.B[j][-1]
                            for j in ups)
                below = 0.5 * (self.x[si][1] - self.x[si][0]) * self.B[si][0]
                Lcell[g0] = (above + below) / B_flat[g0]
        self._Lcell = Lcell

        # the downstream face of every node (each node has exactly one)
        self._face_below = np.empty(self._n, dtype=int)
        self._face_below[self._fu[~self._head]] = np.nonzero(~self._head)[0]

        # an imposed channel width per face (nan = none), averaged like B
        imposed = None
        for si, s in enumerate(self._segs):
            try:
                bi = np.asarray(self.network.get_segment_field(
                    s, IMPOSED_WIDTH_FIELD), float)
            except KeyError:
                continue
            if imposed is None:
                imposed = np.full(self._n, np.nan)
            imposed[starts[si]:starts[si] + lengths[si]] = bi
        self._imposed_node = imposed
        self._imposed = (None if imposed is None
                         else 0.5 * (imposed[self._fwa] + imposed[self._fwb]))

    # ------------------------------------------------------------------ #
    # The flux on a face
    # ------------------------------------------------------------------ #

    def _width_and_flux(self, Q, S, B_valley, imposed):
        """Channel width, wall-bound flag and sediment flux at channel slope ``S``
        (``S > 0``): the closures' valley-wall rule
        (``TransportClosure.width_and_flux_in_valley``)."""
        c = self.closure
        if not self.valley_confined and imposed is None:
            # the self-formed channel everywhere: the closure's own power law
            b = c.channel_width(Q, S) if _proposes(c) else None
            return b, np.zeros(np.shape(S), dtype=bool), \
                c.sediment_discharge(Q, S, self.intermittency)
        return c.width_and_flux_in_valley(Q, S, B_valley, self.intermittency, imposed,
                                          self.valley_confined)

    def _face_flux(self, S, B_valley):
        """Sediment flux on every face at channel slope ``S`` (signed); zero up an
        adverse slope. Head faces are not meaningful here (they carry the supply)."""
        ok = (S > 0) & self._wet
        S_safe = np.where(ok, S, 1.0)
        _, _, F = self._width_and_flux(self._Q_safe, S_safe, B_valley, self._imposed)
        return np.where(ok, F, 0.0)

    def _slopes(self, z):
        """The slope that drives the flow, and the valley width, on every face (head
        faces: nan slope). Normal flow: the channel bed slope. With ``hydraulics``:
        the friction slope of the water-surface profile over the bed ``z``."""
        Bnode = np.asarray(self.geometry.valley_width(z), float) + np.zeros(self._n)
        Bv = 0.5 * (Bnode[self._fwa] + Bnode[self._fwb])
        if self.hydraulics is not None:      # the friction slope of the section
            S_f = self.hydraulics.solve(z, Bnode)[1]["S_f"]      # above each face
            return np.where(self._head, np.nan, S_f[np.maximum(self._fu, 0)]), Bv
        zu = np.where(self._head, np.nan, z[np.maximum(self._fu, 0)])
        zd = np.where(self._outlet, self.z_bl, z[np.maximum(self._fd, 0)])
        if self._lake_face_sill is not None:    # into a lake: max(z_down, L)
            zd = np.where(self._lake_face_sill >= 0,
                          self._lake_surface(zd, z)[0], zd)
        return (zu - zd) / (self._fdx * self.sinuosity), Bv

    def _head_supply(self, Bv):
        """Sediment supply through each head face: the head's supply ``Q_s_0``,
        else the closure's flux at the head slope ``S0`` (:meth:`_supply_at_slope`)."""
        F = np.zeros(len(self._fu))
        for f, si in self._head_of.items():
            if self._Q_s_0_head[si] is not None:
                F[f] = self._Q_s_0_head[si]
            else:
                S0 = self._S0_field[si]
                if S0 is None:
                    raise ValueError("a channel head needs S0 or Q_s_0")
                F[f] = self._supply_at_slope(f, S0, Bv)
        return F

    def _take_reach(self):
        """Before a step: base level, the discharge, the valley width and the
        heads as they stand on the network, and the faces built again where
        any of them has changed."""
        moved = self._read_base_level()         # base level along the river
        if self._read_reach() or moved:         # discharge, valley width, heads
            self._build_faces()
            if self.hydraulics is not None:
                self.hydraulics.bind_geometry()

    def _head_valley_width(self):
        """Valley width at every face, as the head supply is taken at it [m]."""
        return self._slopes(np.concatenate(self._pull_z()))[1]

    def _supply_at_head_slope(self, si, S0):
        f = next(f for f, sj in self._head_of.items() if sj == si)
        return self._supply_at_slope(f, S0, self._head_valley_width())

    def _supply_at_slope(self, f, S0, Bv):
        """Sediment flux through head face ``f`` at the head slope ``S0``: the
        closure's, in normal flow at the head's discharge and valley width
        ``Bv[f]``; zero where the head has no discharge or no slope."""
        if not self._wet[f] or S0 == 0:
            return 0.0
        imposed = None if self._imposed is None else self._imposed[f:f + 1]
        return float(self._width_and_flux(
            self._fQ[f:f + 1], np.array([S0 / self.sinuosity]),
            Bv[f:f + 1], imposed)[2][0])

    # ------------------------------------------------------------------ #
    # Residual and Jacobian
    # ------------------------------------------------------------------ #

    def _fluxes(self, z, derivative=False):
        """Flux on every face at bed ``z`` and, on request, its derivative with
        respect to channel slope (forward difference of the closure's own flux)."""
        if self.hydraulics is not None and not derivative:
            Bnode = self._valley_width(z)
            Bv = 0.5 * (Bnode[self._fwa] + Bnode[self._fwb])
            return self._capacity_flux(self.hydraulics.solve(z, Bnode)[1], Bv)
        S, Bv = self._slopes(z)
        S = np.where(self._head, 0.0, S)
        F = np.where(self._head, self._head_supply(Bv), self._face_flux(S, Bv))
        if not derivative:
            return F
        dS = 1e-7 * np.abs(S)
        with np.errstate(divide="ignore", invalid="ignore"):
            dFdS = np.where(dS > 0, (self._face_flux(S + dS, Bv) - F) / dS, 0.0)
        return F, np.where(self._head, 0.0, dFdS)

    def _net_outflow(self, F):
        """Per cell: flux out through its downstream face minus flux in."""
        out = np.zeros(self._n)
        np.add.at(out, self._fu[~self._head], F[~self._head])
        np.subtract.at(out, self._fd[~self._outlet], F[~self._outlet])
        return out

    def _stored_volume(self, z):
        """Sediment volume stored in every cell [m^3]."""
        return self._Lcell * self.geometry.storage_volume(z)

    def _conserved(self, z):
        """What the step conserves in every cell: the stored sediment volume
        [m^3]; with rock (``z`` is then the bed followed by the rock), the
        alluvium stored between them, followed by the rock elevation [m]."""
        if self._rock_K is None:
            return self._stored_volume(z)
        z, z_r = z[:self._n], z[self._n:]
        return np.concatenate([self._stored_volume(z) - self._stored_volume(z_r),
                               z_r])

    def _storage_rows(self, z, a):
        """``a`` times the change of :meth:`_conserved` with the bed (per meter),
        row by row: what turns a row's imbalance into a bed-elevation change."""
        if self._rock_K is None:
            return a * self._Lcell * self.geometry.storage_jacobian(z)
        return a * np.concatenate([
            self._Lcell * self.geometry.storage_jacobian(z[:self._n]),
            np.ones(self._n)])

    def _residual(self, z, a, Vhist, dt, src):
        """Sediment imbalance of every cell over the step [m^3/s]: zero when the
        change in stored volume equals what crossed the faces plus the source.
        With rock, then the imbalance of every rock row [m/s]."""
        if self._rock_K is not None:
            return self._residual_rock(z, a, Vhist, dt, src)
        return ((a * self._stored_volume(z) - Vhist) / dt
                + self._net_outflow(self._fluxes(z)) - src(z))

    def _jacobian(self, z, a, dt):
        if self._rock_K is not None:
            return self._jacobian_rock(z, a, dt)
        Jstore = self._Lcell * self.geometry.storage_jacobian(z)
        _, dFdS = self._fluxes(z, derivative=True)
        g = dFdS / (self._fdx * self.sinuosity)          # dF/dz_u = -dF/dz_d
        fu, fd = self._fu, self._fd
        inner, out = self._inner, self._outlet
        nodes = np.arange(self._n)
        if self._lake_face_sill is not None:
            return self._jacobian_lake(z, a, dt, Jstore, g), Jstore
        rows = np.concatenate([nodes, fu[inner], fu[inner], fd[inner], fd[inner],
                               fu[out]])
        cols = np.concatenate([nodes, fu[inner], fd[inner], fu[inner], fd[inner],
                               fu[out]])
        vals = np.concatenate([a * Jstore / dt, g[inner], -g[inner], -g[inner],
                               g[inner], g[out]])
        return sparse.csr_matrix((vals, (rows, cols)), shape=(self._n, self._n)), \
            Jstore

    # ------------------------------------------------------------------ #
    # Lakes under normal flow (fluvtree.lake)
    # ------------------------------------------------------------------ #
    #
    # On a face whose downstream node is in a lake, the downstream elevation in
    # the slope is max(z_down, L), L the bed of the lake's outlet node, rounded
    # over the band ``lake_band``. The lake's extent (which faces the rule acts
    # on) is found from the bed at the start of each step and held through it;
    # L is the outlet's bed at every iterate, so the level follows a sill cut
    # down in the step itself, and the Jacobian carries the dependence of each
    # lake face on the outlet node. The extent takes every node below L + band,
    # where the rounded max is already exact (z_down), so a node that enters or
    # leaves it within a step changes neither the slope nor its derivative.

    #: the band [m] in z_down - L over which max(z_down, L) is rounded by the
    #: quadratic of the rock's downhill rule (C1, exact outside it)
    lake_band = 0.01

    def _lake_surface(self, zd, z):
        """``max(zd, L)`` rounded over ``lake_band``, with ``L`` the bed of each
        face's lake outlet in ``z``, and its derivative by ``zd`` (that by
        ``L`` is one minus it). Faces outside a lake: ``zd`` and 1."""
        sill = self._lake_face_sill
        L = np.where(sill >= 0, z[np.maximum(sill, 0)], zd)
        p, dp = _positive_part(zd - L, self.lake_band)
        inlake = sill >= 0
        return np.where(inlake, L + p, zd), np.where(inlake, dp, 1.0)

    def _set_lakes(self, z):
        """Find the extent of every lake on the network at bed ``z`` (flat):
        the faces the lake rule acts on, each with its outlet node. None where
        the network has no lake (the solve is then untouched)."""
        lakes = self.network.lakes
        if not lakes:
            self._lake_face_sill = None
            self._lake_node_sill = None
            return
        if self.hydraulics is not None:
            raise NotImplementedError(
                "a Lake is a lake under normal flow; with backwater the water "
                "surface is solved for and a lake is where it stands above the "
                "bed. Remove the Lake (network.remove_lake) or use backwater=False")
        if self._read_rock() is not None:
            raise NotImplementedError("a Lake with rock under the alluvium")
        from fluvtree.lake import extent
        if getattr(self, "_upstream_of", None) is None:
            ups = [[] for _ in range(self._n)]
            for u, d in zip(self._fu[self._inner], self._fd[self._inner]):
                ups[d].append(u)
            self._upstream_of = ups
        node_sill = np.full(self._n, -1)
        for lake in lakes:
            seg, index = lake.outlet
            g = self._starts[self._pos[seg]] + index
            for i in extent(g, z, self._upstream_of, z[g] + self.lake_band):
                node_sill[i] = g
        self._lake_node_sill = node_sill
        self._lake_face_sill = np.where(self._fd >= 0,
                                        node_sill[np.maximum(self._fd, 0)], -1)

    def _jacobian_lake(self, z, a, dt, Jstore, g):
        """The Jacobian with lakes: on a lake face the slope depends on
        ``z_up``, on ``z_down`` by the weight ``w`` of the rounded max, and on
        the outlet's bed (the level) by ``1 - w``."""
        fu, fd = self._fu, self._fd
        inner, out = self._inner, self._outlet
        nodes = np.arange(self._n)
        zd = np.where(out, self.z_bl, z[np.maximum(fd, 0)])
        w = self._lake_surface(zd, z)[1]
        lake = inner & (self._lake_face_sill >= 0)
        sill = self._lake_face_sill[lake]
        gl, wl = g[lake], w[lake]
        rows = np.concatenate([nodes, fu[inner], fu[inner], fd[inner], fd[inner],
                               fu[out], fu[lake], fd[lake]])
        cols = np.concatenate([nodes, fu[inner], fd[inner], fu[inner], fd[inner],
                               fu[out], sill, sill])
        vals = np.concatenate([a * Jstore / dt, g[inner], -g[inner] * w[inner],
                               -g[inner], g[inner] * w[inner], g[out],
                               -gl * (1.0 - wl), gl * (1.0 - wl)])
        return sparse.csr_matrix((vals, (rows, cols)), shape=(self._n, self._n))

    def _write_lake_fields(self, z):
        """The node field ``lake_level``: the lake level where the bed is under
        it, nan elsewhere."""
        level = np.full(self._n, np.nan)
        sill = self._lake_node_sill
        inlake = (sill >= 0)
        inlake[inlake] = z[inlake] < z[sill[inlake]]
        level[inlake] = z[sill[inlake]]
        for si, s in enumerate(self._segs):
            sl = slice(self._starts[si], self._starts[si] + self._lengths[si])
            self.network.set_segment_field(s, "lake_level", level[sl].copy())

    # ------------------------------------------------------------------ #
    # Time stepping
    # ------------------------------------------------------------------ #

    #: step-size control: cells that the wall-bound transition may cross in one
    #: step, the most a step may grow over the one before it, and how many times a
    #: step that does not converge is halved before it is accepted with a warning
    transition_cells_per_step = 1
    max_step_growth = 1.1
    max_step_halvings = 12

    def evolve(self, nt, dt, tol=1e-6, max_iter=50, source_rate=None,
               dynamic_source=None, step_control=True, uplift=None,
               base_level=None, water_level=None):
        """
        Advance ``nt`` steps of ``dt`` [s], writing ``z``, ``b`` and ``wall_bound``
        back to the network.

        Each step is solved by damped Newton iteration to a sediment imbalance below
        ``tol``, expressed as the bed-elevation change it would cause in the cell
        [m]; a warning is issued if ``max_iter`` iterations do not reach it. The
        imbalance cannot be driven below rounding error on the fluxes, which is
        about ``1e-13`` of the sediment a cell passes on in one step (expressed as
        bed elevation), so a very small ``tol`` with a long step is unreachable.

        **Step-size control** (``step_control=True``, the default). Each ``dt`` may
        be covered in several shorter steps; the time advanced is always ``dt``.

        - With ``hydraulics``, the length of a step is chosen ahead from one trial
          linear solve: where a channel meets its valley walls, that place moves as
          the bed evolves, and the iteration converges well only if it crosses about
          one grid cell in a step. The trial solve shows how many cells it would
          cross, and the step is shortened in proportion.
        - A step that does not converge is retaken at half its length.
        - A step grows by at most 10 % over the one before it.

        ``step_control=False`` takes exactly one step per ``dt``. ``last_substeps``
        holds the number of steps taken for the last ``dt``. A step more than
        ``1 + sqrt(2)`` times the one before it (``MAX_BDF2_STEP_RATIO``, the
        zero-stability limit of variable-step BDF2; a ``dt`` changed between calls,
        or ``step_control=False``) is taken as backward Euler, and BDF2 resumes
        after it.

        ``source_rate`` and ``dynamic_source`` are as in
        :meth:`fluvtree.solvers.diffusion.DiffusionSolver.evolve`: a static
        per-segment rate [m/s] (scalar or list), and a callable ``dynamic_source(Z)``
        re-evaluated on every iterate.

        ``uplift`` (with rock only) is the rate at which the rock rises [m/s],
        scalar or one value or array per segment; the alluvium on it rises with it.
        BDF2 does not keep the alluvium ``h >= 0`` by itself: a node that a BDF2
        step leaves with ``h < 0`` has its alluvium row stepped as backward Euler
        in that step, which does.

        ``base_level`` (optional): the bed elevation at base level as a function
        of the network's time ``t`` [s], a boundary condition. Each step takes it
        at the step's end, and it is written to the network's ``z_bl``. Without
        it, base level is the network's ``z_bl`` as it stands at the call, held
        over every step of it. With ``hydraulics``, the water surface at base
        level goes with the bed there: given as an elevation, it moves by what
        ``z_bl`` moves in each step, so that the depth of water at base level is
        the one that stood there at the call, and it is written to the network's
        ``water_surface_bl``; given as ``"normal"``, the outlet section is at
        normal depth for the bed slope to the moved base level.

        ``water_level`` (optional, with ``hydraulics``): the water-surface
        elevation at base level [m] as a function of the network's time ``t``
        [s], a lake or a sea that rises and falls. Each step takes it at the
        step's end, and it is written to the network's ``water_surface_bl``
        (in place of ``"normal"``, where that stood there). It is independent of
        the bed at base level: alone, the water rises and falls over a fixed
        ``z_bl``; with ``base_level``, each follows its own history. The flow
        refuses a water surface that is not above the bed at base level.

        **Forcing set between calls.** The discharge, the valley width, a head's
        supply or slope, ``z_bl``, the water surface at base level, the source
        and (with rock) ``uplift`` and the rock law's discharge are read at the
        start of each call and held over it: the forcing at the end of each step.
        A coupler that sets them to their values at ``t + dt`` before a call of
        one step drives the scheme at second order, and for base level it takes
        the same steps as ``base_level`` (with ``hydraulics``, to the tolerance
        of the solve, and where the coupler moves a water surface given there
        as an elevation as well). A change of them keeps the BDF2
        history; so does a jump, which is then taken as if it were smooth: the
        error a jump leaves is first order in the step, where a restart would
        leave it second order. The history is dropped, and the next step is
        backward Euler, where the bed was changed by another process, base
        level moved in ``x``, or the rock's ``K`` changed.
        """
        if water_level is not None and self.hydraulics is None:
            raise ValueError("water_level, the water surface at base level in "
                             "time, needs hydraulics (backwater)")
        self._take_reach()
        self._name_unused_sources()
        static = np.concatenate([np.zeros(L) + r for L, r in zip(
            self._lengths, self._static_source_rate(source_rate))])

        def src(z):
            """Source as a volume rate per cell [m^3/s]."""
            rate = static
            if dynamic_source is not None:
                rate = rate + np.concatenate(dynamic_source(self._split(z)))
            return rate * self._Lcell * self.geometry.storage_jacobian(z)

        z = np.concatenate(self._pull_z())
        lakes = bool(self.network.lakes)
        self._set_lakes(z)                      # checks; None without a lake
        rock = self._read_rock()
        if rock is None:
            if uplift is not None:
                raise ValueError("uplift needs rock under the alluvium (z_floor)")
            self._rock_K = None
            self._restart_where_changed(self._split(z))
        else:
            # the state is the bed followed by the rock, and the source the
            # alluvium's followed by the rock's uplift; the uplift and the rock
            # law's discharge are forcing, as the alluvium's source is, and keep
            # the history, but a change of K restarts BDF2
            n = self._n
            self._read_rock_law()
            U = self._per_node(0.0 if uplift is None else uplift)
            self._restart_where_changed(self._split(z), self._rock_K)
            if self._rock_written is None or not np.array_equal(
                    rock, self._rock_written):           # rock changed elsewhere
                self._zold2, self._dt_prev = None, None
            alluvium_src = src

            def src(y):
                return np.concatenate([alluvium_src(y[:n]), U])

            z = np.concatenate([z, rock])
        hyd, h, eq = self.hydraulics, None, None
        if hyd is not None:                     # the water surface over the start bed
            zb = z[:self._n]
            hyd.check_normal_outlet(zb, self._valley_width(zb))
            h, eq = hyd.solve(zb, self._valley_width(zb))
        # with hydraulics and base level in time, a water surface given there as
        # an elevation moves by what the bed at base level moves: its depth at
        # base level is held ("normal" follows the bed by itself); a water
        # surface in time (water_level) is taken as it is
        level_0 = None
        if hyd is not None and base_level is not None and water_level is None \
                and not isinstance(hyd.water_level, str):
            level_0, z_bl_0 = float(hyd.water_level), self.z_bl

        def attempt(z, h, sub):
            """One step of length ``sub`` from ``(z, h)``."""
            if lakes:                           # the extent at the step's start
                self._set_lakes(z)
            a, b, c = self._bdf2_weights(sub)
            Vhist = b * self._conserved(z)
            if c:
                Vhist = Vhist - c * self._conserved(np.concatenate(
                    self._zold2 if rock is None else self._zold2 + [self._rock_old2]))
            if hyd is None:
                def solve(a, Vhist):
                    return self._newton(z, a, Vhist, sub, src, tol, max_iter)
                if rock is not None and c:
                    # BDF2 is not bound-preserving: a node stripped of its
                    # alluvium still loses the extrapolated history term. As at
                    # DiffusionSolver's floor, the alluvium row of a node that
                    # BDF2 leaves with h < 0 is stepped as backward Euler (inflow
                    # >= 0, and the cover sends nothing out at h <= 0, so h >= 0
                    # at convergence), and the step is solved again from its
                    # start.
                    n = self._n
                    (z1, ok, imbalance), _ = euler_where_below(
                        solve, a, Vhist, self._conserved(z), lambda y: np.concatenate(
                            [y[:n] < y[n:], np.zeros(n, bool)]))
                else:
                    z1, ok, imbalance = solve(a, Vhist)
                return z1, None, None, ok, imbalance
            if rock is None:
                return self._newton_coupled(z, h, a, Vhist, sub, src, tol, max_iter)

            def solve(a, Vhist):
                return self._newton_coupled_rock(z, h, a, Vhist, sub, src, tol,
                                                 max_iter)
            if not c:
                return solve(a, Vhist)
            # BDF2 kept bound-preserving as under normal flow (above)
            n = self._n
            return euler_where_below(
                solve, a, Vhist, self._conserved(z), lambda y: np.concatenate(
                    [y[:n] < y[n:], np.zeros(n, bool)]))[0]

        t = self.network.graph.graph.get("t", 0.0)

        def force(sub):
            """Base level and the water surface there at the end of a step of
            length ``sub``."""
            if base_level is not None:
                self.z_bl = float(base_level(t + sub))
            if water_level is not None:
                hyd.water_level = float(water_level(t + sub))
            elif level_0 is not None:
                hyd.water_level = level_0 + (self.z_bl - z_bl_0)

        def take(sub):
            force(sub)
            out = attempt(z, h, sub)
            return out, out[3]

        def accept(out, converged, sub):
            nonlocal z, h, eq, t
            if not converged:
                warnings.warn(
                    "Newton did not converge to tol=%g m in %d iterations "
                    "(sediment imbalance equivalent to %g m); result may be "
                    "under-converged." % (tol, max_iter, out[4]), RuntimeWarning)
            self._zold2, self._dt_prev = self._split(z), sub
            if rock is not None:
                self._rock_old2 = z[self._n:]
            z, h, eq = out[:3]
            t += sub

        def shorten(sub):
            force(sub)
            return self._step_for_transition(z, h, sub, src)

        for _ in range(int(nt)):
            sub = dt if not step_control else min(dt, getattr(self, "_sub_next", dt))
            self._sub_next, self.last_substeps = march(
                dt, sub, take, accept, step_control, self.max_step_halvings,
                self.max_step_growth,
                shorten if step_control and hyd is not None else None)
        self._push_z(self._split(z))
        if base_level is not None:
            self.network.set_z_bl(self.z_bl)
        if rock is not None:
            self._rock_written = z[self._n:].copy()
            for s, z_r in zip(self._segs, self._split(self._rock_written)):
                self.network.set_segment_field(s, ROCK_FIELD, z_r.copy())
            z = z[:self._n]
        if hyd is not None:
            hyd.store(h, eq)
        if lakes:                               # the extent at the bed written
            self._set_lakes(z)
            self._write_lake_fields(z)
        self._write_width_fields(z)
        self._advance_clock(int(nt) * dt)

    def _per_node(self, value):
        """One array over every node from a scalar, or one value or array per
        segment."""
        return (np.zeros(self._n) + float(value) if np.isscalar(value)
                else self._flat_rate(value))

    def _step_for_transition(self, z, h, sub, src):
        """Shorten a step of length ``sub`` so that the place where the channel
        meets its valley walls crosses about ``transition_cells_per_step`` grid
        cells in it. One trial linear solve (a single Newton iterate, undamped)
        shows how many sections would change between self-formed and wall-bound
        over the step; that count scales with the length of the step."""
        hyd = self.hydraulics
        if not (hyd.has_width_transition and self.closure.self_formed
                and self.valley_confined):
            return sub
        n = self._n
        Bnode = self._valley_width(z[:n])
        Qn = np.where(hyd._wet, hyd._Q, 1.0)
        free = hyd._wet.copy()                           # width not engineered
        if self._imposed_node is not None:
            free &= ~np.isfinite(self._imposed_node)
        before = hyd._self_formed_excess(h, Qn, Bnode) > 0
        if before[free].all() or not before[free].any():  # no transition anywhere
            return sub
        a, b, c = self._bdf2_weights(sub)
        if self._rock_K is None:
            Vhist = b * self._stored_volume(z)
            if c:
                Vhist = Vhist - c * self._stored_volume(np.concatenate(self._zold2))
            res, _, J = self._coupled_system(z, h, a, Vhist, sub, src, True)
            k = n
        else:                                 # z is the bed followed by the rock
            Vhist = b * self._conserved(z)
            if c:
                Vhist = Vhist - c * self._conserved(np.concatenate(
                    self._zold2 + [self._rock_old2]))
            res, _, J = self._coupled_rock_system(np.concatenate([z, h]), a, Vhist,
                                                  sub, src, True)
            k = 2 * n
        step = spsolve(sparse.csc_matrix(J), -res)
        h_trial = np.maximum(h + step[k:], 1e-3 * h)
        after = hyd._self_formed_excess(h_trial, Qn, Bnode) > 0
        crossed = int(np.sum((before != after) & free))
        if crossed <= self.transition_cells_per_step:
            return sub
        return sub * self.transition_cells_per_step / crossed

    def _newton(self, z, a, Vhist, dt, src, tol, max_iter):
        """Solve one step by the engine's Newton iteration
        (:func:`~fluvtree.solvers.engine.newton`). Returns ``(z, converged,
        imbalance)``, the imbalance as the largest equivalent bed-elevation change
        [m]."""
        def linearize(z):
            J, Jstore = self._jacobian(z, a, dt)
            return J, dt / (a * Jstore)                 # imbalance -> elevation [m]

        z, _, norm, self.last_iterations = newton(
            z, lambda z: self._residual(z, a, Vhist, dt, src), linearize, tol,
            max_iter, measure=lambda z, R: np.max(np.abs(
                R * dt / self._storage_rows(z, a))))
        return z, norm < tol, norm

    # ------------------------------------------------------------------ #
    # Rock under the alluvium (segment field ``z_floor``)
    # ------------------------------------------------------------------ #
    #
    # With rock, the unknowns are the bed (surface) z of every node followed by
    # its rock z_r, with alluvium h = z - z_r between them, and each node has two
    # rows:
    #
    # - alluvium: the sediment stored between rock and surface, L (V(z) - V(z_r)),
    #   changes by what crosses the faces plus the source. Each face carries the
    #   closure's flux times the cover g(h) of its upstream cell (_cover).
    # - rock: dz_r/dt = U - E (_rock_rate), uplift less incision, which acts only
    #   where the surface runs downhill (an adverse slope over ponded alluvium
    #   does not raise rock).
    #
    # The two rows are coupled through the alluvium row, which holds the stored
    # alluvium rather than the surface: rock that is lowered or lifted moves the
    # surface with it by the same amount, and h changes only by what the faces and
    # the source bring. Eroded rock leaves as fines: E enters the rock row and
    # never the alluvium row. Bare rock (h = 0, no supply) passes nothing (g = 0)
    # and incises at the full rate, as StreamPower; thick cover (h >> H) passes the
    # closure's flux (g = 1) and does not incise.

    def _read_rock(self):
        """The rock surface (segment field ``z_floor``), flat in node order;
        ``None`` where the network carries none."""
        try:
            z_r = np.concatenate([np.asarray(self.network.get_segment_field(
                s, ROCK_FIELD), float) + np.zeros(L)
                for s, L in zip(self._segs, self._lengths)])
        except KeyError:
            return None
        if self.floor_scale is None:
            raise ValueError("rock under the alluvium (z_floor) needs floor_scale")
        return z_r

    def _read_rock_law(self):
        """Erodibility and the rock law's discharge per node, as they stand."""
        self._rock_K = self._per_node(self.rock_K)
        self._rock_Q = (np.concatenate(self.Q) if self.rock_discharge == "Q" else
                        self._flat_rate([self.network.get_segment_field(
                            s, self.rock_discharge) for s in self._segs]))

    def _cover(self, h):
        """Cover of alluvium ``h`` [m], the fraction of its flux that a face
        passes: ``g(h) = 1 - exp(-h/H)``, and ``dg/dh``. Not clipped at
        ``h = 0``, so that the system stays smooth through bare rock; with
        ``g(0) = 0`` and the face fluxes pointing downstream, backward Euler
        keeps ``h >= 0``. The exponent is capped at ``_EXP_CAP`` so that a Newton
        trial far below the rock (h < -700 H) stays finite instead of overflowing;
        no physical state comes near it."""
        a = np.minimum(-h / self.floor_scale, _EXP_CAP)
        return -np.expm1(a), np.exp(a) / self.floor_scale

    #: the band of the downhill-only rule (:meth:`_rock_rate`), as a fraction of
    #: the slope of a step of one cover scale ``H`` over the node's face
    rock_slope_band = 0.01

    def _rock_rate(self, z, z_r):
        """Incision of the rock at every node, ``E = K Q**m S+ exp(-h/H)`` [m/s]
        (n = 1), with ``S`` the channel slope of the surface to the receiver, and
        ``E``'s derivatives by the node's surface, its receiver's surface and its
        rock. Rock is cut only where the surface runs downhill: ``S+`` is the
        positive part of ``S``, rounded over a band ``eps`` (``rock_slope_band``
        times ``H`` over the face) by a quadratic that is C1 and exact outside
        it, the rounding of the relief floor (``evolving_channel._band_max``)."""
        S_face, _ = self._slopes(z)
        f = self._face_below
        dxs = self._fdx[f] * self.sinuosity
        Sp, dSp = _positive_part(S_face[f], self.rock_slope_band
                                 * self.floor_scale / dxs)
        exposure = np.exp(np.minimum(-(z - z_r) / self.floor_scale, _EXP_CAP))
        c = self._rock_K * self._rock_Q ** self.rock_m * exposure
        E = c * Sp
        return E, c * (dSp / dxs - Sp / self.floor_scale), -c * dSp / dxs, \
            E / self.floor_scale

    def _covered_fluxes(self, z, z_r, derivative=False):
        """Face fluxes times the cover of each face's upstream cell (heads: the
        supply, uncovered); on request their derivatives by channel slope and by
        the upstream alluvium."""
        up = np.maximum(self._fu, 0)
        g, dg = self._cover(z[up] - z_r[up])
        g, dg = np.where(self._head, 1.0, g), np.where(self._head, 0.0, dg)
        if not derivative:
            return self._fluxes(z) * g
        F, dFdS = self._fluxes(z, derivative=True)
        return F * g, dFdS * g, F * dg

    def _residual_rock(self, y, a, Vhist, dt, src):
        n = self._n
        z, z_r = y[:n], y[n:]
        rate = np.concatenate([self._net_outflow(self._covered_fluxes(z, z_r)),
                               self._rock_rate(z, z_r)[0]])
        return (a * self._conserved(y) - Vhist) / dt + rate - src(y)

    def _jacobian_rock(self, y, a, dt):
        n = self._n
        z, z_r = y[:n], y[n:]
        a, a_r = np.broadcast_to(a, 2 * n)[:n], np.broadcast_to(a, 2 * n)[n:]
        Jstore = self._Lcell * self.geometry.storage_jacobian(z)
        _, dFdS, dFdh = self._covered_fluxes(z, z_r, derivative=True)
        g = dFdS / (self._fdx * self.sinuosity)          # dF/dz_u = -dF/dz_d
        fu, fd = self._fu, self._fd
        inner, out = self._inner, self._outlet
        nodes = np.arange(n)
        _, dE_dz, dE_dzd, dE_dzr = self._rock_rate(z, z_r)
        recv = fd[self._face_below]
        has = recv >= 0                                  # receiver not base level
        # alluvium rows: storage, the slope part of each face (as the one-field
        # Jacobian), then its cover part, by z_u and against z_r_u
        rows = [nodes, nodes, fu[inner], fu[inner], fd[inner], fd[inner], fu[out],
                fu[inner], fu[inner], fd[inner], fd[inner], fu[out], fu[out]]
        cols = [nodes, n + nodes, fu[inner], fd[inner], fu[inner], fd[inner],
                fu[out], fu[inner], n + fu[inner], fu[inner], n + fu[inner],
                fu[out], n + fu[out]]
        vals = [a * Jstore / dt,
                -a * self._Lcell * self.geometry.storage_jacobian(z_r) / dt,
                g[inner], -g[inner], -g[inner], g[inner], g[out],
                dFdh[inner], -dFdh[inner], -dFdh[inner], dFdh[inner],
                dFdh[out], -dFdh[out]]
        # rock rows
        rows += [n + nodes, n + nodes, n + nodes[has], n + nodes]
        cols += [n + nodes, nodes, recv[has], n + nodes]
        vals += [a_r / dt, dE_dz, dE_dzd[has], dE_dzr]
        J = sparse.csr_matrix((np.concatenate(vals),
                               (np.concatenate(rows), np.concatenate(cols))),
                              shape=(2 * n, 2 * n))
        return J, np.concatenate([Jstore, np.ones(n)])

    # ------------------------------------------------------------------ #
    # Bed and water surface together (with ``hydraulics``)
    # ------------------------------------------------------------------ #
    #
    # With varied flow the friction slope on a face depends on the water-surface
    # profile, which depends on the bed everywhere downstream. The flow depths are
    # therefore carried as unknowns beside the bed elevations: the sediment balance
    # of every cell and the step-backwater equation of every node form one system,
    # and the same damped Newton iteration solves it. Every equation involves only
    # a node and its neighbors, so the Jacobian stays sparse. Sediment leaves each
    # cell at the transport capacity of its own section (see fluvtree.hydraulics).

    def _valley_width(self, z):
        return np.asarray(self.geometry.valley_width(z), float) + np.zeros(self._n)

    def _capacity_flux(self, eq, Bv):
        """Flux on every face with varied flow: the supply at the heads, and below
        each node the transport capacity of that node's section."""
        return np.where(self._head, self._head_supply(Bv),
                        eq["Q_s"][np.maximum(self._fu, 0)])

    def _coupled_system(self, z, h, a, Vhist, dt, src, jacobian):
        """Residuals of the coupled system at bed ``z`` and depths ``h``: the
        sediment imbalance of every cell as the bed-elevation change it would cause
        [m], then the energy-equation residual of every node [m]; and, on request,
        the Jacobian with respect to ``(z, h)``."""
        n = self._n
        Bnode = self._valley_width(z)
        Bv = 0.5 * (Bnode[self._fwa] + Bnode[self._fwb])
        eq = self.hydraulics.step_equations(z, h, Bnode)
        F = self._capacity_flux(eq, Bv)
        Jstore = self._Lcell * self.geometry.storage_jacobian(z)
        scale = dt / (a * Jstore)
        R = ((a * self._stored_volume(z) - Vhist) / dt + self._net_outflow(F)
             - src(z)) * scale
        res = np.concatenate([R, eq["G"]])
        if not jacobian:
            return res, eq, None
        # the flux below node u depends on the depth at u alone
        nodes = np.arange(n)
        i_in, d_in = eq["i_in"], eq["d_in"]
        u_nh, u_in, d_f = self._fu[~self._head], self._fu[self._inner], \
            self._fd[self._inner]
        dF = eq["dQs_dh"]
        rows = np.concatenate([nodes, u_nh, d_f])
        cols = np.concatenate([nodes, n + u_nh, n + u_in])
        vals = np.concatenate([a * Jstore / dt, dF[u_nh], -dF[u_in]])
        vals = vals * scale[rows]                       # sediment rows in meters
        rows = np.concatenate([rows, n + nodes, n + i_in, n + nodes, n + i_in])
        cols = np.concatenate([cols, nodes, d_in, n + nodes, n + d_in])
        vals = np.concatenate([vals, eq["dG_dz"], eq["dG_dzd"], eq["dG_dh"],
                               eq["dG_dhd"]])
        return res, eq, sparse.csr_matrix((vals, (rows, cols)), shape=(2 * n, 2 * n))

    def _newton_coupled(self, z, h, a, Vhist, dt, src, tol, max_iter):
        """Solve one step for the bed and the depths together, by the engine's
        Newton iteration with the depths kept positive. Returns ``(z, h, step
        equations, converged, imbalance)``."""
        n = self._n

        def system(y, jacobian):
            return self._coupled_system(y[:n], y[n:], a, Vhist, dt, src, jacobian)

        y, _, norm, self.last_iterations = newton(
            np.concatenate([z, h]), lambda y: system(y, False)[0],
            lambda y: (sparse.csc_matrix(system(y, True)[2]), 1.0), tol, max_iter,
            admissible=lambda y: np.all(y[n:] > 0))
        z, h = y[:n], y[n:]
        return z, h, system(y, False)[1], norm < tol, norm

    # ------------------------------------------------------------------ #
    # Rock under the alluvium with ``hydraulics``
    # ------------------------------------------------------------------ #
    #
    # The unknowns are the bed z, the rock z_r and the flow depth h of every
    # node, and each node has three rows: its alluvium and its rock, as under
    # normal flow ("Rock under the alluvium" above), and its step equation, as
    # without rock ("Bed and water surface together" above). Each face carries
    # the transport capacity of its upstream section times the cover g of that
    # cell's alluvium, as under normal flow. The rock is cut at the friction
    # slope of the node's own section, the slope that sets the shear stress on
    # it: E = K Q**m S_f exp(-h_a/H), with h_a = z - z_r the alluvium. S_f is
    # never negative, so its positive part is S_f itself and needs no rounding
    # band; at normal depth it is the bed slope to the receiver, today's rate.
    # Under a deep lake S_f is nearly zero, and the rock under it is not cut.

    def _rock_rate_hydraulic(self, S_f, z, z_r):
        """Incision ``E = K Q**m S_f exp(-(z - z_r)/H)`` [m/s] at friction
        slopes ``S_f`` of the sections, and ``K Q**m exp(-(z - z_r)/H)``."""
        c = self._rock_K * self._rock_Q ** self.rock_m * np.exp(
            -(z - z_r) / self.floor_scale)
        return c * S_f, c

    def _coupled_rock_system(self, y, a, Vhist, dt, src, jacobian):
        """Residuals at ``y = (z, z_r, h)``: the alluvium of every cell and its
        rock, each as the elevation change its imbalance would cause over the
        step [m], then the energy-equation residual of every node [m]; and, on
        request, the Jacobian with respect to ``y``. ``a`` and ``Vhist`` are
        per conserved row (alluvium, then rock), as for :meth:`_conserved`.

        The Jacobian holds every dependence but two, which the coupled system
        without rock leaves out as well: the valley width's on the bed (none
        where the valley has vertical walls) and the cell-scale spread of the
        wall-bound transition's on the neighbors' depths (held over a solve)."""
        n = self._n
        z, z_r, h = y[:n], y[n:2 * n], y[2 * n:]
        a2 = np.broadcast_to(a, 2 * n)
        a_z, a_r = a2[:n], a2[n:]
        Bnode = self._valley_width(z)
        Bv = 0.5 * (Bnode[self._fwa] + Bnode[self._fwb])
        eq = self.hydraulics.step_equations(z, h, Bnode)
        F = self._capacity_flux(eq, Bv)
        up = np.maximum(self._fu, 0)
        g, dg = self._cover(z[up] - z_r[up])
        g, dg = np.where(self._head, 1.0, g), np.where(self._head, 0.0, dg)
        E, c = self._rock_rate_hydraulic(eq["S_f"], z, z_r)
        Jstore = self._Lcell * self.geometry.storage_jacobian(z)
        scale = np.concatenate([dt / (a_z * Jstore), dt / a_r])
        rate = np.concatenate([self._net_outflow(F * g), E])
        R = ((a2 * self._conserved(y[:2 * n]) - Vhist) / dt + rate
             - src(y[:2 * n])) * scale
        res = np.concatenate([R, eq["G"]])
        if not jacobian:
            return res, eq, None
        nodes = np.arange(n)
        H = self.floor_scale
        nh = ~self._head
        u_nh = self._fu[nh]
        inn = self._inner
        u_in, d_in = self._fu[inn], self._fd[inn]
        Qs = eq["Q_s"]
        # each face below node u: its flux by h_u (capacity), z_u and z_r_u (cover)
        dF_dh = eq["dQs_dh"][up] * g
        dF_dz = Qs[up] * dg
        rows, cols, vals = [], [], []

        def put(r, c_, v):
            rows.append(r); cols.append(c_); vals.append(v)

        # alluvium rows: storage
        put(nodes, nodes, a_z * Jstore / dt)
        put(nodes, n + nodes,
            -a_z * self._Lcell * self.geometry.storage_jacobian(z_r) / dt)
        # out of the upstream cell, into the downstream one
        for blk, d in ((2 * n, dF_dh), (0, dF_dz), (n, -dF_dz)):
            put(u_nh, blk + u_nh, d[nh])
            put(d_in, blk + u_in, -d[inn])
        # rock rows: storage, exposure by z and z_r, friction slope by h
        put(n + nodes, n + nodes, a_r / dt + E / H)
        put(n + nodes, nodes, -E / H)
        put(n + nodes, 2 * n + nodes, c * eq["dSf_dh"])
        rows, cols = np.concatenate(rows), np.concatenate(cols)
        vals = np.concatenate(vals) * scale[rows]          # rows in meters
        i_in, d_eq = eq["i_in"], eq["d_in"]
        rows = np.concatenate([rows, 2 * n + nodes, 2 * n + i_in, 2 * n + nodes,
                               2 * n + i_in])
        cols = np.concatenate([cols, nodes, d_eq, 2 * n + nodes, 2 * n + d_eq])
        vals = np.concatenate([vals, eq["dG_dz"], eq["dG_dzd"], eq["dG_dh"],
                               eq["dG_dhd"]])
        return res, eq, sparse.csr_matrix((vals, (rows, cols)),
                                          shape=(3 * n, 3 * n))

    def _newton_coupled_rock(self, y, h, a, Vhist, dt, src, tol, max_iter):
        """Solve one step for the bed, the rock and the depths together, by the
        engine's Newton iteration with the depths kept positive. ``y`` is the bed
        followed by the rock. Returns ``(y, h, step equations, converged,
        imbalance)``."""
        m = 2 * self._n

        def system(x, jacobian):
            return self._coupled_rock_system(x, a, Vhist, dt, src, jacobian)

        x, _, norm, self.last_iterations = newton(
            np.concatenate([y, h]), lambda x: system(x, False)[0],
            lambda x: (sparse.csc_matrix(system(x, True)[2]), 1.0), tol, max_iter,
            admissible=lambda x: np.all(x[m:] > 0))
        return x[:m], x[m:], system(x, False)[1], norm < tol, norm

    # ------------------------------------------------------------------ #
    # Output
    # ------------------------------------------------------------------ #

    def face_state(self, z=None):
        """Diagnostic state of every face below a node (interior, link and outlet
        faces; heads excluded): discharge ``Q``, signed channel slope ``S``, valley
        width ``B_valley``, channel width ``b``, ``wall_bound`` and sediment flux
        ``Q_s``. ``z`` (flat) defaults to the network's current elevation."""
        z = np.concatenate(self._pull_z()) if z is None else np.asarray(z, float)
        if self.network.lakes:                  # the lakes' extent at this bed
            self._set_lakes(z)
        S, Bv = self._slopes(z)
        ok = (S > 0) & ~self._head & self._wet
        S_safe = np.where(ok, S, 1.0)
        b, wall_bound, _ = self._width_and_flux(self._Q_safe, S_safe, Bv,
                                                self._imposed)
        keep = ~self._head
        nan = np.full(len(S), np.nan)
        b = nan if b is None else np.where(ok, b, np.nan)
        if self.hydraulics is not None:      # the widths of the sections themselves
            b = self.hydraulics.solve(z, self._valley_width(z))[1]["b"][
                np.maximum(self._fu, 0)]
            wall_bound = b >= Bv
        return dict(Q=self._fQ[keep], S=S[keep], B_valley=Bv[keep], b=b[keep],
                    wall_bound=(wall_bound & ok)[keep],
                    Q_s=self._network_fluxes(z)[keep],  # as the solve uses it
                    upstream_node=self._fu[keep])

    def boundary_fluxes(self, z=None):
        """Sediment entering through the channel heads (summed) and leaving through
        the outlet [m^3/s] at bed ``z`` (default: the network's current bed)."""
        z = np.concatenate(self._pull_z()) if z is None else np.asarray(z, float)
        F = self._network_fluxes(z)
        return float(F[self._head].sum()), float(F[self._outlet].sum())

    def _network_fluxes(self, z):
        """Face fluxes at bed ``z``, covered by the alluvium over the network's
        rock where it carries one."""
        rock = self._read_rock()
        if self.network.lakes:                  # the lakes' extent at this bed
            self._set_lakes(z)
        return self._fluxes(z) if rock is None else \
            self._covered_fluxes(z, rock)

    @property
    def cell_length(self):
        """The length of each node's cell [m], in the global node order, as
        the solver last built it (at construction, or before the last step
        where the discharge, the valley width, a head's boundary or base level
        had changed): half the distance to each neighbor, half the ghost
        spacing at a head, the base-level distance at the outlet, and below a
        confluence the tributaries' and the cell's own valley-floor area over
        its own width. A copy."""
        return self._Lcell.copy()

    def stored_volume(self, z=None):
        """Total sediment volume stored above ``z = 0`` [m^3]."""
        z = np.concatenate(self._pull_z()) if z is None else np.asarray(z, float)
        return float(self._stored_volume(z).sum())

    def _write_width_fields(self, z):
        """Each node carries the channel width and wall-bound flag of its
        downstream face."""
        S, Bv = self._slopes(z)
        ok = (S > 0) & ~self._head & self._wet
        b, wall_bound, _ = self._width_and_flux(
            self._Q_safe, np.where(ok, S, 1.0), Bv, self._imposed)
        b = np.full(len(S), np.nan) if b is None else np.where(ok, b, np.nan)
        wall_bound = wall_bound & ok
        for si, s in enumerate(self._segs):
            sl = slice(self._starts[si], self._starts[si] + self._lengths[si])
            self.network.set_segment_field(s, "b", b[self._face_below[sl]])
            self.network.set_segment_field(s, "wall_bound",
                                           wall_bound[self._face_below[sl]])
            if self.hydraulics is not None:
                for name, values in self.hydraulics.fields(z).items():
                    self.network.set_segment_field(s, name, values[sl].copy())


def _positive_part(S, eps):
    """max(S, 0) rounded over a band ``eps`` by the quadratic ``(S + eps)**2 /
    (4 eps)``: continuous in value and slope, exact where ``|S| >= eps``.
    Returns the value and its derivative."""
    inside = np.abs(S) < eps
    return np.where(inside, (S + eps) ** 2 / (4.0 * eps), np.maximum(S, 0.0)), \
        np.where(inside, (S + eps) / (2.0 * eps), (S > 0).astype(float))


def _proposes(closure):
    """Whether an unconfined closure can report its self-formed width (a gravel
    closure cannot without a grain size)."""
    if not closure.self_formed:
        return False
    try:
        closure.channel_width(1.0, 1e-3)
    except (NotImplementedError, ValueError):
        return False
    return True
