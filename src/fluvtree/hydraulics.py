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
The flow is taken as subcritical everywhere, so each section is controlled from
downstream and the profile is anchored at the outlet. The step equations of all
sections are solved together (Newton iteration on the depths; the system is
triangular along the network), which is the same calculation as marching upstream
section by section, vectorized.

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
the bank threshold, and its width follows. Where that width would exceed the valley
width (or where a width is engineered), the width is given and the friction slope
follows from the flow resistance at that width and depth.

**Junctions.** A tributary's last section steps down to the first section of the
trunk like any other pair, so the branches at a junction share the water surface of
the trunk section below them.

Not treated: supercritical flow (a warning is issued if a section's Froude number
reaches 1) and waterfalls. See docs/DESIGN-general-width.md, Sect. 5.
"""

import warnings

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve

from fluvtree.width import select_channel_width, mean_excess


class BackwaterWarning(UserWarning):
    """Issued by :class:`GraduallyVariedFlow` about its boundary or its validity."""


class GraduallyVariedFlow(object):
    """
    Steady gradually varied flow over the current bed, by the standard step method.

    Parameters
    ----------
    water_level : float or "normal", optional
        Water-surface elevation at base level [m], the downstream boundary of the
        flow (the bed elevation there, ``z_bl``, stays the boundary of the sediment
        balance). ``"normal"``: the outlet section is at normal depth for the bed
        slope to base level. ``None`` (default): the same, with a warning that no
        water level was given. The attribute ``water_level`` may be changed between
        steps (a lake that rises or falls).
    g : float, optional
        Gravitational acceleration [m/s^2] (default 9.805, as in the closures).

    Pass an instance to :class:`~fluvtree.solvers.finite_volume.FiniteVolumeSolver`
    as ``hydraulics``. After each ``evolve`` the solver writes the segment fields
    ``h`` (flow depth) and ``water_surface`` (elevation) to the network.
    """

    #: convergence of the step equations: residual of the energy head [m]
    tol = 1e-10
    max_iter = 100

    def __init__(self, water_level=None, g=9.805):
        if water_level is None:
            warnings.warn(
                "no downstream water level was given: the outlet is taken to be at "
                "normal depth. Pass water_level='normal' to choose this on purpose, "
                "or a water-surface elevation at base level.", BackwaterWarning,
                stacklevel=2)
            water_level = "normal"
        self.water_level = water_level
        self.g = float(g)
        self.h = None                 # flow depth at every node (nan where dry)

    # ------------------------------------------------------------------ #
    # Binding to a solver (topology is fixed)
    # ------------------------------------------------------------------ #

    def bind(self, solver):
        s = self.solver = solver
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
        c = self.solver.closure
        return c.channel_width(Q, c.friction_slope_self_formed(h)) - B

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
            S_self = c.friction_slope_self_formed(h)
            b_self = c.channel_width(Q, S_self)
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
        - ``S_f``: friction slope at every node's section;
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
        kind, bc_a, bc_b = self._outlet_boundary(
            z, Q[out:out + 1], B[out:out + 1],
            None if self._imposed is None else self._imposed[out:out + 1], out)
        # the cell-scale spread of the wall-bound transition, from the current
        # depths (held fixed while the section relations are differentiated)
        hr = None
        if s.closure.self_formed and s.valley_confined:
            hr = self._half_range(self._self_formed_excess(h, Q, B))
        b, S_f, E, u = self._section(h, Q, B, self._imposed, hr)
        dh = 1e-7 * h
        _, S_f2, E2, _ = self._section(h + dh, Q, B, self._imposed, hr)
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
            G[out] = S_f[out] * L[out] - (z[out] - s.z_bl)
            dG_dz[out] = -1.0
            dG_dh[out] = dS[out] * L[out]

        # Sediment leaves each cell at the transport capacity of its own section:
        # the closure's rate at the section's discharge, friction slope and width.
        # (A flux taken from the energy slope *between* two sections would not feel
        # a bed that is high at one node and low at the next, and such a sawtooth
        # would grow unchecked; the depth over a high bed is small, its friction
        # slope large, and the capacity at the section planes it off.)
        c, I = s.closure, s.intermittency
        F = np.where(wet, c.sediment_discharge_fixed_width(Q, S_f, b, I), 0.0)
        b2 = self._section(h + dh, Q, B, self._imposed, hr)[0]
        F2 = np.where(wet, c.sediment_discharge_fixed_width(Q, S_f2, b2, I), 0.0)
        return dict(G=G, dG_dz=dG_dz, dG_dzd=dG_dzd, dG_dh=dG_dh, dG_dhd=dG_dhd,
                    i_in=i_in, d_in=d_in, S_f=np.where(wet, S_f, 0.0),
                    Q_s=F, dQs_dh=(F2 - F) / dh, b=np.where(wet, b, np.nan),
                    froude=np.where(wet, u / np.sqrt(self.g * h), 0.0))

    def check_froude(self, froude):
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
