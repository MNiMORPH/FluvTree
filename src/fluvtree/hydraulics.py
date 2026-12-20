"""
Hydraulics between the bed and the closures: which slope drives the flow.

A transport closure is written in the slope that drives the flow, the friction
slope ``S_f``. The long-profile solvers so far take **normal flow**: the friction
slope equals the bed slope, and the depth is the normal depth. That holds over most
of a long river, but not within a backwater length (about ``h / S``) of a control:
base level, a lake, a large tributary, a sill, an abrupt narrowing of the valley.

:class:`GraduallyVariedFlow` replaces that assumption with the steady, gradually
varied water-surface profile over the current bed, by the **standard step method**
(e.g. Chow, 1959): between each cross-section and the next one downstream the energy
head falls by the friction loss,

    z_u + h_u + u_u**2 / 2g  =  z_d + h_d + u_d**2 / 2g  +  (S_f,u + S_f,d) / 2 * L ,

with the friction slope at each section from the closure's own flow resistance.
The profile is computed from downstream, anchored at the outlet, and each section
takes the subcritical depth that its energy equation gives. **Where the
subcritical profile has no such depth** (the energy head from downstream is below
what the section needs to pass the flow at critical depth: a sill whose reach
below has cut down, a steep step), the section is a **control at critical depth**
(Froude number ``u / sqrt(g h)`` of one, the specific energy ``1.5 h_c`` in a
rectangular channel), and the profile above it is computed from it (Chow, 1959;
the mixed-regime rule of HEC-RAS in its simplest form). A
supercritical reach below a control is represented by critical depth at each of
its sections: the depth is the greater of the subcritical one from downstream and
the critical depth, and no section is drawn below it. The choice between the two
is a min of two residuals, rounded over a small band (``critical_band``) so that
Newton's method can pass it, and exact outside it.
The step equations of all sections are solved together (Newton iteration on the
depths; the system is triangular along the network), which is the same
calculation as marching upstream section by section, vectorized.

Sediment leaves each cell at the transport capacity of its own cross-section: the
closure's rate at that section's discharge, friction slope and channel width.
Normal flow is the special case in which the friction slope equals the bed slope.

**The bed and the water surface are solved together.** Within a time step the
finite-volume solver carries the depths as unknowns beside the bed elevations: the
step equations here and the sediment balance of every cell form one system, solved
by one Newton iteration. The friction slopes that move the sediment are therefore
those of the bed they produce, at every iterate and at convergence.

**Channel width under varied flow.** A self-formed channel still sets its width by
the shear stress on its banks against the stress that moves the bank material: at a
section of depth ``h`` its friction slope is the one that holds ``rho g h S_f`` at
the bank threshold, and its width follows. On the hydraulic radius (a closure with
``hydraulic_radius=True``) the banks hold ``rho g R_h S_f`` at the threshold,
``R_h`` depends on the width, and the slope and the width are found together
(:meth:`~fluvtree.closures.base.TransportClosure.self_formed_at_depth`). No
self-formed channel is then deeper than the one at the closure's discharge floor,
and a section deeper than that keeps the floor channel's width (a proposal, as
provisional as the floor rule; docs/analysis-backwater-hydraulic-radius/NOTES.md).
Where that width would exceed the valley width (or where a width is engineered),
the width is given and the friction slope follows from the flow resistance at
that width and depth. With the solver's
``valley_confined=False`` (GRLP and SRLP) no valley limits the width: every
section that is not engineered is self-formed, at any depth.

**Known error of the self-formed width in a backwater.** That width comes from the
closure's equilibrium relation, which describes a channel shaped by normal flow at
its bank threshold. In a ponded reach the stress is below that threshold and nothing
reshapes the channel, yet the relation, evaluated at the low friction slope, returns
a channel that is narrower and deeper the lower the slope (for a gravel river of
100 m3/s and 30-mm grains: 103.7 m wide at a friction slope of 0.005, 7.1 m at
0.0005). The equilibrium relation belongs to the normal-flow models; a backwater
needs a channel width that is a state, which is the evolving-channel solver
(docs/PLAN-dynamic-width-build.md). Wall-bound and engineered widths are not
affected. Unconfined (``valley_confined=False``) no wall stops the narrowing:
the width falls as ``h**(-7/6)`` and the velocity rises as ``h**(1/6)``, finite
at every finite depth (docs/analysis-backwater-unconfined/NOTES.md).

**Junctions.** A tributary's last section steps down to the first section of the
trunk like any other pair, so the branches at a junction share the water surface of
the trunk section below them.

Not treated: the supercritical profile itself (a supercritical reach is taken at
critical depth) and hydraulic jumps; waterfalls. See
docs/DESIGN-general-width.md, Sect. 5. In a compound section the Froude number of
the control is that of the mean velocity over the channel depth, the one written
to the output (``froude``).
"""

import warnings

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve

from fluvtree.width import select_channel_width, mean_excess


def debord_conveyances(K_c, K_f, A_c, A_f, R_c, R_f, K_r_channel, K_r_floodplain):
    """The conveyances of a channel and its floodplain with the Debord formula for
    the drag of the floodplain flow on the channel flow (as in MASCARET,
    ``Sarap/repar.f90``; fitted to experiments on laboratory compound channels).

    The channel's conveyance is multiplied by ``A`` and the floodplain's by
    ``sqrt(1 + (A_c / A_f) (1 - A**2))``. With ``r = R_f / R_c`` the ratio of the
    hydraulic radii, ``A = A_0 = 0.9 (K_r_floodplain / K_r_channel)**(1/6)`` for
    ``r >= 0.3`` and ``A = (1 - A_0) / 2 * cos(pi r / 0.3) + (1 + A_0) / 2`` below,
    so that ``A = 1`` at bankfull: the divided-channel method, without the drag."""
    A0 = 0.9 * (K_r_floodplain / K_r_channel) ** (1 / 6.0)
    r = R_f / R_c
    A = np.where(r >= 0.3, A0,
                 0.5 * (1.0 - A0) * np.cos(np.pi * np.minimum(r, 0.3) / 0.3)
                 + 0.5 * (1.0 + A0))
    wet = A_f > 0
    gain = np.sqrt(1.0 + np.where(wet, A_c / np.where(wet, A_f, 1.0), 0.0)
                   * (1.0 - A * A))
    return A * K_c, gain * K_f


def _check_floodplain_interaction(name):
    if name not in (None, "debord"):
        raise ValueError('floodplain_interaction must be None or "debord"')
    return name


def _band_min(a, f, eps):
    """min(a, f) rounded over a band ``eps`` in a - f by a quadratic that is
    continuous in value and slope and exact outside the band: f where a - f >=
    eps, a where f - a >= eps. Returns the value and its derivative with respect
    to ``a`` (that with respect to ``f`` is one less it). The same function as
    ``fluvtree.solvers.evolving_channel._band_min`` (which imports this module,
    so it is not imported from there)."""
    u = a - f
    blend = 0.5 * (a + f) - (u * u + eps * eps) / (4.0 * eps)
    value = np.where(u >= eps, f, np.where(u <= -eps, a, blend))
    da = np.where(u >= eps, 0.0, np.where(u <= -eps, 1.0, 0.5 - u / (2.0 * eps)))
    return value, da


class BackwaterWarning(UserWarning):
    """Issued by :class:`GraduallyVariedFlow` about its boundary or its validity."""


class ShortReachNormalOutletWarning(BackwaterWarning):
    """Issued once, at the first step, where a self-formed channel that ends at
    a normal-depth outlet is shorter than one backwater length."""


class GraduallyVariedFlow(object):
    """
    Steady gradually varied flow over the current bed, by the standard step method.

    Parameters
    ----------
    water_level : float or "normal", optional
        Water-surface elevation at base level [m], the downstream boundary of the
        flow (the bed elevation there, ``z_bl``, stays the boundary of the sediment
        balance). ``"normal"``: the outlet section is at normal depth for the bed
        slope to base level. It is the network's: the field ``water_surface_bl``
        of the outlet node, set by ``network.set_water_surface_bl(elevation)`` or
        ``network.set_normal_flow_bl()`` and read at every solve, so that it may
        change between steps (a lake that rises or falls), and within a call of
        the solver's ``evolve``: with ``base_level`` an elevation moves with the
        bed at base level, and ``evolve(water_level=f)`` gives it as a function
        of time. Given here, it is
        written to the network when the flow is bound to a solver; the attribute
        ``water_level`` reads and writes that field. It has no default: where
        neither gives it, binding refuses. A self-formed channel (no engineered
        width, not wall-bound at the outlet) above a ``"normal"`` outlet should
        be longer than one backwater length, the normal depth over the bed slope
        at the outlet: a shorter one, with a fixed supply at its head, cycles
        instead of settling, and gets a :class:`ShortReachNormalOutletWarning`
        at the first step. The results are the same with or without it.
    g : float, optional
        Gravitational acceleration [m/s^2] (default 9.805, as in the closures).

    Pass an instance to :class:`~fluvtree.solvers.finite_volume.FiniteVolumeSolver`
    as ``hydraulics``. After each ``evolve`` the solver writes the segment fields
    ``h`` (flow depth) and ``water_surface`` (elevation) to the network.
    """

    #: convergence of the step equations: residual of the energy head [m]
    tol = 1e-10
    max_iter = 100
    #: the critical-depth control: the band [m] over which a section passes from
    #: its energy equation to critical depth (:meth:`_critical_control`); None
    #: turns the control off (the profile is then subcritical-only, as before)
    critical_band = 0.01
    #: a self-formed channel above a normal-depth outlet shorter than this many
    #: backwater lengths gets a :class:`ShortReachNormalOutletWarning`
    normal_outlet_backwater_lengths = 1.0

    def __init__(self, water_level=None, g=9.805):
        self._water_level_given = water_level     # written to the network at binding
        self._outlet_length_checked = False
        self.solver = None
        self.g = float(g)
        self.h = None                 # flow depth at every node (nan where dry)

    # ------------------------------------------------------------------ #
    # Binding to a solver (topology is fixed)
    # ------------------------------------------------------------------ #

    @property
    def water_level(self):
        """The water surface at base level, as the network carries it on its
        outlet node (``water_surface_bl``): an elevation [m], or "normal"."""
        s = self.solver
        try:
            return s.network.get_node_field(s._outlet_node, "water_surface_bl")
        except KeyError:
            raise ValueError(
                "the water surface at base level is not given, and the flow needs "
                "it as its downstream boundary. To fix this, do one of two things "
                "on the network before the solver is built: (1) ask for normal "
                "flow at the outlet, network.set_normal_flow_bl(); or (2) "
                "prescribe base level, its bed elevation with "
                "network.set_z_bl(z) and its water-surface elevation with "
                "network.set_water_surface_bl(elevation). (The argument "
                "water_level, an elevation or 'normal', does the same.)") from None

    @water_level.setter
    def water_level(self, value):
        if isinstance(value, str):
            if value != "normal":
                raise ValueError("water_level must be an elevation or 'normal'")
            self.solver.network.set_normal_flow_bl()
        else:
            self.solver.network.set_water_surface_bl(value)

    def bind(self, solver):
        self.solver = solver
        if self._water_level_given is not None:    # once: later it is the network's
            self.water_level = self._water_level_given
            self._water_level_given = None
        self.water_level                           # it must be given
        return self.bind_geometry()

    def bind_geometry(self):
        """What the flow keeps of the solver's faces and reaches; again after
        base level has moved along the river."""
        s = self.solver
        n = s._n
        fb = s._face_below                       # each node's downstream face
        self._Q = np.abs(np.concatenate(s.Q))
        self._wet = self._Q > 0
        self._down = s._fd[fb]                   # downstream node, -1 at the outlet
        self._L = s._fdx[fb] * s.sinuosity       # channel length to it
        self._is_out = self._down < 0
        wet_down = np.where(self._is_out, True, self._wet[np.maximum(self._down, 0)])
        if np.any(self._wet & ~wet_down):
            raise ValueError("a segment with water flows into one with none")
        self._imposed = getattr(s, "_imposed_node", None)
        self._nodes = np.arange(n)
        self._out = int(np.nonzero(self._is_out)[0][0])
        inner = self._wet & ~self._is_out
        self._i_in, self._d_in = self._nodes[inner], self._down[inner]
        return self

    # ------------------------------------------------------------------ #
    # A cross-section at a given depth
    # ------------------------------------------------------------------ #

    def _self_formed_excess(self, h, Q, B):
        """Self-formed width at depth ``h`` minus the valley width, per node."""
        return self.solver.closure.self_formed_at_depth(Q, h)[1] - B

    def _half_range(self, e):
        """Half the variation of the excess ``e`` across each node's cell: half the
        mean difference between the node and its neighbors along the channel
        (junction faces excluded: the two sides are different rivers)."""
        s = self.solver
        along = s._inner & ~s._fjunction
        fu, fd = s._fu[along], s._fd[along]
        diff = np.abs(e[fu] - e[fd])
        total, count = np.zeros(len(e)), np.zeros(len(e))
        for nodes in (fu, fd):
            np.add.at(total, nodes, diff)
            np.add.at(count, nodes, 1.0)
        return 0.5 * total / np.maximum(count, 1.0)

    def _section(self, h, Q, B, imposed, half_range=None):
        """Channel width, friction slope and specific energy ``h + u**2 / 2g`` of
        flow ``Q`` at depth ``h`` in a valley of width ``B``.

        ``half_range`` (per node) spreads the place where a self-formed channel
        meets its valley walls over the node's grid cell: the width is then the
        cell's mean of ``min(b_self, B)``, with ``b_self`` varying linearly across
        the cell, instead of an all-or-nothing choice at the node. ``None``: the
        sharp choice."""
        s, c = self.solver, self.solver.closure
        if c.self_formed:
            S_self, b_self = c.self_formed_at_depth(Q, h)
            b, _ = select_channel_width(B, b_self, imposed, s.valley_confined)
            if half_range is not None and s.valley_confined:
                b_cell = b_self - mean_excess(b_self - B, half_range)
                b = b_cell if imposed is None else \
                    np.where(np.isfinite(imposed), b, b_cell)
            given = b != b_self                  # wall-bound (in part), or engineered
            S_f = np.where(given, c.friction_slope_fixed_width(Q, h, b), S_self)
        else:
            b, _ = select_channel_width(B, None, imposed, s.valley_confined)
            S_f = c.friction_slope_fixed_width(Q, h, b)
        u = Q / (b * h)
        return b, S_f, h + u * u / (2.0 * self.g), u

    #: whether sections may switch between self-formed and wall-bound as the depth
    #: changes (the step-size control of the solver watches for it)
    has_width_transition = True

    def flow_bed(self, z):
        """The elevation the water flows over, from the elevation ``z`` that the
        sediment balance moves. Here they are the same."""
        return z

    def _flow_bed_at_base_level(self):
        return self.solver.z_bl

    def _evaluate(self, h, Q, B, half_range):
        """Channel width, friction slope, specific energy, mean velocity and
        sediment transport capacity of every section at depths ``h``.

        Sediment leaves each cell at the transport capacity of its own section: the
        closure's rate at the section's discharge, friction slope and width. (A
        flux taken from the energy slope *between* two sections would not feel a bed
        that is high at one node and low at the next, and such a sawtooth would grow
        unchecked; the depth over a high bed is small, its friction slope large, and
        the capacity at the section planes it off.)"""
        s = self.solver
        b, S_f, E, u = self._section(h, Q, B, self._imposed, half_range)
        F = s.closure.sediment_discharge_fixed_width(Q, S_f, b, s.intermittency)
        return b, S_f, E, u, F

    def fields(self, z):
        """Per-node output for the network, by field name (``z``: the bed that the
        sediment balance moves, flat in node order)."""
        return {"h": self.h.copy(), "water_surface": self.flow_bed(z) + self.h}

    def _section_derivatives(self, h, Q, B, imposed):
        """Specific energy and friction slope at ``h``, and their derivatives with
        respect to ``h`` (forward difference of the section relations)."""
        _, S_f, E, _ = self._section(h, Q, B, imposed)
        dh = 1e-7 * h
        _, S_f2, E2, _ = self._section(h + dh, Q, B, imposed)
        return E, S_f, (E2 - E) / dh, (S_f2 - S_f) / dh

    # ------------------------------------------------------------------ #
    # The water-surface profile
    # ------------------------------------------------------------------ #

    def _outlet_boundary(self, z, Q_out, B_out, imposed_out, out):
        """The downstream boundary at the outlet node ``out``: either
        ``("level", head, S_f)`` at base level or ``("normal", bed slope)``."""
        s = self.solver
        if isinstance(self.water_level, str):
            if self.water_level != "normal":
                raise ValueError("water_level must be an elevation or 'normal'")
            S_bed = (z[out] - s.z_bl) / self._L[out]
            if not S_bed > 0:
                raise ValueError(
                    "normal depth at the outlet needs the bed to slope down to base "
                    "level; give a water-surface elevation (water_level) instead")
            return "normal", S_bed, None
        h_b = float(self.water_level) - s.z_bl
        if not h_b > 0:
            raise ValueError("the water level at base level (%g m) is not above the "
                             "bed there (z_bl = %g m)" % (self.water_level, s.z_bl))
        _, S_f, E, _ = self._section(np.array([h_b]), Q_out, B_out, imposed_out)
        return "level", s.z_bl + E[0], S_f[0]

    def _channel_length(self):
        """The longest channel length [m] from a node with water to base level."""
        dist = np.full(len(self._L), np.nan)
        for i in self._nodes:
            path = []
            while i >= 0 and np.isnan(dist[i]):
                path.append(i)
                i = self._down[i]
            below = 0.0 if i < 0 else dist[i]
            for j in reversed(path):
                below = dist[j] = below + self._L[j]
        return float(dist[self._wet].max())

    def normal_outlet_lengths(self, z, B):
        """Where a self-formed channel ends at a normal-depth outlet: its length
        and its backwater length ``h_n / S`` [m], from the normal depth and the
        bed slope to base level of the outlet section over the bed ``z``. ``None``
        where the outlet is at a given water level, or its section is not
        self-formed there (an engineered width, the valley walls, a closure
        with no self-forming theory)."""
        s, c, out = self.solver, self.solver.closure, self._out
        if not (isinstance(self.water_level, str) and c.self_formed):
            return None
        if self._imposed is not None and np.isfinite(self._imposed[out]):
            return None
        Q = self._Q[out]
        S = (z[out] - s.z_bl) / self._L[out]
        if not S > 0:
            return None
        b = float(c.channel_width(Q, S))
        if s.valley_confined and not b < B[out]:
            return None
        return self._channel_length(), float(c.flow_depth_fixed_width(Q, S, b)) / S

    def check_normal_outlet(self, z, B):
        """Once, at the first step: warn where a self-formed channel above a
        normal-depth outlet is shorter than one backwater length. With a fixed
        supply at its head, such a reach does not settle: its bed and depth
        cycle (a property of the equations with that boundary; see
        ``docs/analysis-backwater-outlet-warning/NOTES.md``)."""
        if self._outlet_length_checked:
            return
        self._outlet_length_checked = True
        lengths = self.normal_outlet_lengths(z, B)
        if lengths is None:
            return
        length, backwater = lengths
        if length < self.normal_outlet_backwater_lengths * backwater:
            warnings.warn(
                "the self-formed channel above the normal-depth outlet is %.1f km "
                "long, shorter than its backwater length of %.1f km (normal depth "
                "over bed slope at the outlet). With a fixed sediment supply at "
                "its head, the bed and the flow depth of such a reach oscillate "
                "instead of settling. To fix this, do one of three things: (1) "
                "give a water-surface elevation at the outlet "
                "(network.set_water_surface_bl, or water_level); (2) give the "
                "channel a fixed width (the segment field b_engineered); or (3) "
                "lengthen the reach beyond one backwater length."
                % (length / 1e3, backwater / 1e3),
                ShortReachNormalOutletWarning, stacklevel=3)

    def _first_guess(self, z, B):
        """Normal depth at each node for the bed slope below it (floored)."""
        s, c = self.solver, self.solver.closure
        z_d = np.where(self._is_out, s.z_bl, z[np.maximum(self._down, 0)])
        S = np.maximum((z - z_d) / self._L, 1e-6)
        Q = np.where(self._wet, self._Q, 1.0)
        proposed = c.channel_width(Q, S) if c.self_formed else None
        b, _ = select_channel_width(B, proposed, self._imposed, s.valley_confined)
        return c.flow_depth_fixed_width(Q, S, b)

    def step_equations(self, z, h, B):
        """The standard-step equations at bed ``z`` and depths ``h`` (flat, node
        order; valley widths ``B`` at the nodes), with everything a Newton solve
        needs. Returns a dict:

        - ``G``: residual of the energy equation of every node [m] (zero when the
          profile is consistent with the bed);
        - ``S_f``, ``dSf_dh``: friction slope at every node's section, and its
          derivative with respect to the depth there;
        - ``Q_s``, ``dQs_dh``: the sediment transport capacity of every section, and
          its derivative with respect to the depth there;
        - ``dG_dz, dG_dzd, dG_dh, dG_dhd``: derivatives of ``G`` with respect to the
          bed and depth at its own node and at the node below (``i_in``, ``d_in``
          index the nodes that have a node below them);
        - ``b``, ``froude``: channel width and Froude number at the nodes.
        """
        s = self.solver
        wet, L = self._wet, self._L
        n = len(z)
        Q = np.where(wet, self._Q, 1.0)
        out = self._out
        z = self.flow_bed(z)                 # the elevation the water flows over
        z_bl = self._flow_bed_at_base_level()
        kind, bc_a, bc_b = self._outlet_boundary(
            z, Q[out:out + 1], B[out:out + 1],
            None if self._imposed is None else self._imposed[out:out + 1], out)
        # the cell-scale spread of the wall-bound transition, from the current
        # depths (held fixed while the section relations are differentiated)
        hr = None
        if self.has_width_transition and s.closure.self_formed and s.valley_confined:
            hr = self._half_range(self._self_formed_excess(h, Q, B))
        b, S_f, E, u, F = self._evaluate(h, Q, B, hr)
        dh = 1e-7 * h
        _, S_f2, E2, u2, F2 = self._evaluate(h + dh, Q, B, hr)
        dE, dS = (E2 - E) / dh, (S_f2 - S_f) / dh
        i_in, d_in = self._i_in, self._d_in

        G = np.where(wet, 0.0, h - 1.0)                 # dry nodes: a placeholder
        dG_dz, dG_dh = np.zeros(n), np.where(wet, 0.0, 1.0)
        G[i_in] = (z[i_in] + E[i_in] - 0.5 * S_f[i_in] * L[i_in]
                   - (z[d_in] + E[d_in] + 0.5 * S_f[d_in] * L[i_in]))
        dG_dz[i_in] = 1.0
        dG_dh[i_in] = dE[i_in] - 0.5 * dS[i_in] * L[i_in]
        dG_dzd = -np.ones(len(i_in))
        dG_dhd = -(dE[d_in] + 0.5 * dS[d_in] * L[i_in])
        if kind == "level":
            G[out] = z[out] + E[out] - 0.5 * S_f[out] * L[out] \
                - (bc_a + 0.5 * bc_b * L[out])
            dG_dz[out] = 1.0
            dG_dh[out] = dE[out] - 0.5 * dS[out] * L[out]
        else:                       # normal depth: friction slope = bed slope
            G[out] = S_f[out] * L[out] - (z[out] - z_bl)
            dG_dz[out] = -1.0
            dG_dh[out] = dS[out] * L[out]
        if self.critical_band is not None:
            G, dG_dz, dG_dzd, dG_dh, dG_dhd = self._critical_control(
                G, dG_dz, dG_dzd, dG_dh, dG_dhd, h, u, h + dh, u2, dh, kind)

        F, F2 = np.where(wet, F, 0.0), np.where(wet, F2, 0.0)
        return dict(G=G, dG_dz=dG_dz, dG_dzd=dG_dzd, dG_dh=dG_dh, dG_dhd=dG_dhd,
                    i_in=i_in, d_in=d_in, S_f=np.where(wet, S_f, 0.0),
                    dSf_dh=np.where(wet, dS, 0.0), Q_s=F, dQs_dh=(F2 - F) / dh, b=np.where(wet, b, np.nan),
                    froude=np.where(wet, u / np.sqrt(self.g * h), 0.0))

    def _critical_control(self, G, dG_dz, dG_dzd, dG_dh, dG_dhd, h, u, h2, u2, dh,
                          kind):
        """Each wet section's energy equation, or its critical depth where the
        subcritical profile from downstream has no depth at or above it.

        With ``c = h - u**2 / g`` (zero at a Froude number ``u / sqrt(g h)`` of one,
        positive below it) and ``G`` the energy equation written so that it rises
        with the depth on the subcritical branch, the row is ``min(c, G)``: ``G =
        0`` where that root is subcritical, ``c = 0`` (critical depth, a control)
        where ``G > 0`` already at critical depth. The min is rounded over the
        band ``critical_band`` in ``c - G`` (:func:`_band_min`) and is exact
        outside it, so that a section well below critical keeps its row as it
        was, bit for bit. (The normal-depth outlet row falls with the depth, so
        it enters as ``-G`` and leaves negated.)"""
        wet = self._wet
        g, i_in, out = self.g, self._i_in, self._out
        c = h - u * u / g
        dc = (h2 - u2 * u2 / g - c) / dh
        sign = np.ones(len(h))
        if kind != "level":
            sign[out] = -1.0
        f = sign * G
        value, wa = _band_min(c, f, self.critical_band)
        acts = wet & (wa != 0.0)                 # the band or the control
        wf = 1.0 - wa
        G = np.where(acts, sign * value, G)
        dG_dz = np.where(acts, wf * dG_dz, dG_dz)
        dG_dh = np.where(acts, sign * wa * dc + wf * dG_dh, dG_dh)
        dG_dzd = np.where(acts[i_in], wf[i_in] * dG_dzd, dG_dzd)
        dG_dhd = np.where(acts[i_in], wf[i_in] * dG_dhd, dG_dhd)
        return G, dG_dz, dG_dzd, dG_dh, dG_dhd

    def check_froude(self, froude):
        """With the critical-depth control (``critical_band`` not None) no section
        exceeds a Froude number of one; those at one are controls, where the
        flow from downstream would be supercritical and is taken at critical
        depth. Without it, a warning where the flow reaches one."""
        if self.critical_band is not None:
            return
        if np.any(froude >= 1.0):
            warnings.warn(
                "the flow reaches a Froude number of %.2f: supercritical flow is not "
                "treated, and the profile there is not valid" % froude.max(),
                BackwaterWarning)

    def solve(self, z, B, h0=None):
        """Solve the profile over a given bed ``z`` (flat, node order) with valley
        widths ``B`` at the nodes: Newton iteration on the depths. Returns the depth
        at every node (1 where there is no water) and the step equations there."""
        wet = self._wet
        if h0 is not None:
            h = h0.copy()
        elif self.h is not None:
            h = np.where(np.isfinite(self.h), self.h, 1.0)
        else:
            h = self._first_guess(z, B)
        h = np.where(wet, h, 1.0)
        eq = self.step_equations(z, h, B)
        for _ in range(self.max_iter):
            norm = np.max(np.abs(eq["G"]))
            if norm < self.tol:
                break
            n = len(h)
            J = sparse.csr_matrix(
                (np.concatenate([eq["dG_dh"], eq["dG_dhd"]]),
                 (np.concatenate([self._nodes, eq["i_in"]]),
                  np.concatenate([self._nodes, eq["d_in"]]))), shape=(n, n))
            step = spsolve(J, -eq["G"])
            damp, improved = 1.0, False
            for _ in range(40):
                h_try = h + damp * step
                if np.all(h_try > 0):
                    eq_try = self.step_equations(z, h_try, B)
                    if np.max(np.abs(eq_try["G"])) < norm:
                        improved = True
                        break
                damp *= 0.5
            if not improved:
                break
            h, eq = h_try, eq_try
        if not np.max(np.abs(eq["G"])) < 1e4 * self.tol:
            warnings.warn(
                "the water-surface profile did not converge (energy-head residual "
                "%g m)" % np.max(np.abs(eq["G"])), BackwaterWarning)
        return h, eq

    def store(self, h, eq):
        """Keep a converged profile for output and as the next first guess."""
        self.check_froude(eq["froude"])
        self.h = np.where(self._wet, h, np.nan)
        self.b, self.froude = eq["b"], eq["froude"]


class CompoundChannelFlow(GraduallyVariedFlow):
    """
    Gradually varied flow in a channel with a flat floodplain beside it: the standard
    step method on a compound section, by the divided-channel method.

    Each cell has a rectangular **channel** of width ``b`` and bank height ``H`` and
    a flat **floodplain** of width ``B - b`` at the level of the bank tops. The
    elevation that the sediment balance moves, ``z``, is the valley floor (the
    floodplain); the water flows over the **thalweg**, ``z - H``, which is the
    profile that is continuous along the river. The channel and the floodplain share
    one water surface; each carries flow in proportion to its conveyance
    ``K = K_r A R**(2/3)``; the friction slope is ``(Q / (K_channel +
    K_floodplain))**2``; and the velocity head carries the usual coefficient
    ``alpha`` for the two parts. Water above the bank tops is overbank flow.

    Only the channel moves bed material: at the channel's own width, the hydraulic
    radius of its flow, and the friction slope of the section. A reach whose
    channel fills its valley (``b = B``) has no floodplain, and its banks are the
    valley walls.

    **The channel is given, not re-formed** (a first stage): ``b`` and ``H`` are set
    once, when the hydraulics is bound to a solver, and held. By default they are
    the self-formed channel of the initial bed (limited to the valley width, or an
    engineered width where one is given) and its normal depth there, so that the
    initial flow is bankfull. The optional segment field ``bank_height`` gives
    ``H`` instead.

    Parameters
    ----------
    water_level, g
        As for :class:`GraduallyVariedFlow`; the water level is an elevation, and the
        thalweg at base level is ``z_bl`` less the bank height of the outlet cell.
    floodplain_manning_n : float, optional
        Manning's roughness of the floodplain. Default: the floodplain has the
        channel's own flow resistance.
    floodplain_interaction : None or "debord", optional
        ``"debord"``: the Debord formula for the drag of the floodplain flow on
        the channel flow (:func:`debord_conveyances`); the channel's bed stress
        is then that of its own mean velocity. Default: none (the
        divided-channel method).

    Fields written after each ``evolve``: ``h`` (flow depth in the channel, above
    the thalweg), ``water_surface``, ``thalweg``, ``bank_height``, ``b`` (the channel
    width), ``overbank`` (water above the bank tops) and ``Q_channel`` (the channel's
    share of the discharge).
    """

    has_width_transition = False

    def __init__(self, water_level=None, g=9.805, floodplain_manning_n=None,
                 floodplain_interaction=None):
        super().__init__(water_level, g)
        self.floodplain_manning_n = floodplain_manning_n
        self.floodplain_interaction = _check_floodplain_interaction(
            floodplain_interaction)

    def bind(self, solver):
        super().bind(solver)
        s, c = solver, solver.closure
        z = np.concatenate(s._pull_z())
        B = s._valley_width(z)
        z_d = np.where(self._is_out, s.z_bl, z[np.maximum(self._down, 0)])
        S = np.maximum((z - z_d) / self._L, 1e-6)
        Q = np.where(self._wet, self._Q, 1.0)
        proposed = c.channel_width(Q, S) if c.self_formed else None
        self.channel_width, _ = select_channel_width(B, proposed, self._imposed,
                                                     s.valley_confined)
        self.channel_width = np.minimum(self.channel_width, B)
        H = c.flow_depth_fixed_width(Q, S, self.channel_width)
        for si, seg in enumerate(s._segs):
            try:
                given = np.asarray(s.network.get_segment_field(seg, "bank_height"),
                                   float)
            except KeyError:
                continue
            H[s._starts[si]:s._starts[si] + s._lengths[si]] = given
        self.bank_height = H
        self._K_r = c._resistance_coefficient()
        self._K_fp = (self._K_r if self.floodplain_manning_n is None
                      else 1.0 / self.floodplain_manning_n)
        return self

    def flow_bed(self, z):
        return z - self.bank_height

    def _flow_bed_at_base_level(self):
        return self.solver.z_bl - self.bank_height[self._out]

    def compound_section(self, h, Q, B, nodes=slice(None)):
        """The compound section at channel depths ``h`` (above the thalweg): a dict
        of the friction slope ``S_f``, the friction slope of the channel's own mean
        velocity ``S_channel`` (the slope in its bed stress), specific energy ``E``,
        mean velocity ``u``,
        the channel's hydraulic radius ``R_channel`` and discharge ``Q_channel``,
        and the depth over the floodplain ``y_floodplain``."""
        b, H = self.channel_width[nodes], self.bank_height[nodes]
        use_R = self.solver.closure.hydraulic_radius
        W = np.maximum(B - b, 0.0)                       # floodplain width
        has_fp = W > 0
        y = np.where(has_fp, np.maximum(h - H, 0.0), 0.0)
        A_c = b * h
        if use_R:      # the banks wet the channel up to their tops; walls beyond
            R_c = A_c / (b + 2.0 * np.where(has_fp, np.minimum(h, H), h))
        else:
            R_c = h
        K_c = self._K_r * A_c * R_c ** (2 / 3.0)
        A_f = W * y
        R_f = A_f / np.where(has_fp, W + (2.0 * y if use_R else 0.0), 1.0)
        K_f = self._K_fp * A_f * R_f ** (2 / 3.0)
        if self.floodplain_interaction == "debord":
            K_c, K_f = debord_conveyances(K_c, K_f, A_c, A_f, R_c, R_f,
                                          self._K_r, self._K_fp)
        K, A = K_c + K_f, A_c + A_f
        u = Q / A
        with np.errstate(divide="ignore", invalid="ignore"):
            alpha = (K_c ** 3 / A_c ** 2
                     + np.where(A_f > 0, K_f ** 3 / np.where(A_f > 0, A_f, 1.0) ** 2,
                                0.0)) / (K ** 3 / A ** 2)
        S_f = (Q / K) ** 2
        S_c = S_f       # the slope in the channel's bed stress: of its own velocity
        if self.floodplain_interaction == "debord":
            S_c = (Q * K_c / (K * A_c * self._K_r * R_c ** (2 / 3.0))) ** 2
        return dict(S_f=S_f, S_channel=S_c, E=h + alpha * u * u / (2.0 * self.g), u=u,
                    R_channel=R_c, Q_channel=Q * K_c / K, y_floodplain=y)

    def _evaluate(self, h, Q, B, half_range):
        s = self.solver
        cs = self.compound_section(h, Q, B)
        F = (s.intermittency * self.channel_width
             * s.closure._unit_sediment_discharge(cs["R_channel"], cs["S_channel"]))
        return self.channel_width, cs["S_f"], cs["E"], cs["u"], F

    def _outlet_boundary(self, z, Q_out, B_out, imposed_out, out):
        z_bl = self._flow_bed_at_base_level()
        if isinstance(self.water_level, str):
            if self.water_level != "normal":
                raise ValueError("water_level must be an elevation or 'normal'")
            S_bed = (z[out] - z_bl) / self._L[out]
            if not S_bed > 0:
                raise ValueError(
                    "normal depth at the outlet needs the bed to slope down to base "
                    "level; give a water-surface elevation (water_level) instead")
            return "normal", S_bed, None
        h_b = float(self.water_level) - z_bl
        if not h_b > 0:
            raise ValueError("the water level at base level (%g m) is not above the "
                             "thalweg there (%g m)" % (self.water_level, z_bl))
        cs = self.compound_section(np.array([h_b]), Q_out, B_out,
                                   slice(out, out + 1))
        return "level", z_bl + cs["E"][0], cs["S_f"][0]

    def normal_outlet_lengths(self, z, B):
        return None                  # the channel is given: its width is fixed

    def _first_guess(self, z, B):
        return self.bank_height.copy()                   # bankfull

    def fields(self, z):
        s = self.solver
        Q = np.where(self._wet, self._Q, 1.0)
        h = np.where(np.isfinite(self.h), self.h, 1.0)
        cs = self.compound_section(h, Q, s._valley_width(z))
        return {"h": self.h.copy(), "water_surface": self.flow_bed(z) + self.h,
                "thalweg": self.flow_bed(z), "bank_height": self.bank_height.copy(),
                "b": self.channel_width.copy(),
                "wall_bound": self.channel_width >= s._valley_width(z),
                "overbank": cs["y_floodplain"] > 0,
                "Q_channel": np.where(self._wet, cs["Q_channel"], 0.0)}
