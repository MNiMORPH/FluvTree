"""
A channel that evolves inside its valley: thalweg, floodplain, and their exchange.

The finite-volume solver (``finite_volume``) moves one elevation per cell, the valley
floor, and lets the channel take its self-formed shape at every instant. This solver
gives the channel a bed of its own. Each cell has

- a **thalweg** ``z_t`` (the channel bed, continuous along the river, which the water
  flows over), a **floodplain** ``z_f``, and a **channel width** ``b``; the bank
  height is ``H = z_f - z_t >= 0`` and the valley width ``B`` is given;
- **two stores of bed material**, the channel over ``b`` and the floodplain over
  ``B - b``, each with its own sediment discharge from the closure at its own depth
  of flow; all of the sediment arrives along the channel;
- **an exchange** between them: a channel that migrates sideways cuts into a
  floodplain standing ``H`` above its bed and leaves a surface built to the water
  surface of the formative flow, ``h`` above its bed. With the migration rate of
  Wickert et al. (2013, Eq. 29), ``zetadot = Xi Q_s,c / ((1 - lambda_p) b h)``, the
  volume moved from channel to floodplain per unit length and time is
  ``(1 - lambda_p) zetadot (h - H)``.

``Xi`` is the fraction of the sediment in transport that exchanges with the banks.
With ``Xi`` of order one the channel hands its gains and losses to the floodplain as
they arise: ``H -> h``, so the channel is bankfull as a result, bed and floodplain
move together over the valley width, and the model is GRLP. With ``Xi = 0`` the
channel lives inside its floodplain: it incises alone, and when it aggrades it fills
its own bed first. In a backwater the channel's sediment discharge falls, so the
exchange falls with it whatever ``Xi`` is, and the deposit stays in the channel.

The flow is the step backwater on the channel and its flat floodplain together (the
divided-channel method of ``fluvtree.hydraulics.CompoundChannelFlow``), here with a
channel that changes.

**The channel width is a state** (docs/DESIGN-evolving-channel.md, Sect. 6, after
OTTAR). It widens where the stress on the banks exceeds their threshold and narrows
by the bed load delivered to the banks,

    db/dt = W - N,
    W = 2 k_w (min(h, H) / H) max(tau_beta - tau_c, 0),
    N = k_n [q_s(tau_b) - q_s(tau_beta)] / (4 (1 - lambda_p) H),

with ``tau_b = rho g R S_f`` the bed stress from the hydraulics,
``tau_beta = tau_b / (1 + epsilon)`` the bank stress, and ``tau_c`` the closure's
critical bank stress. Where the stress is below both thresholds, as in a backwater,
the width does not change. This solver never asks the closure for its equilibrium
width or depth during a run (tests/test_dynamic_guard.py); in steady normal flow
the width law arrives near that width by itself, the nearer the faster the banks
retreat against the rate of migration.

Thalweg, floodplain, flow depth and channel width are solved together, with
backward Euler in time: a damped Newton iteration on the first three, in which the
width of every cell is held on its own width equation at every trial state (one
scalar root per cell, since that equation involves the cell alone). Banks that
respond far faster than the step make the width equation nearly a constraint, and
this keeps the iteration on it. A strip of floodplain that becomes
channel, or the reverse, changes hands at the channel's expense or to its gain, so
that the bed material of the cell is conserved. A channel that forms anew and
confluences are later steps (docs/PLAN-dynamic-width-build.md). A cell whose channel
would fill its valley is not yet supported.
"""

import warnings

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve

from fluvtree.solvers.finite_volume import FiniteVolumeSolver


class EvolvingChannelSolver(FiniteVolumeSolver):
    """
    Thalweg and floodplain as two stores of bed material, with an exchange by lateral
    migration, on a channel-and-floodplain step backwater.

    Parameters
    ----------
    network, closure, intermittency, sinuosity
        As for :class:`~fluvtree.solvers.base.LongProfileSolver`. The network's ``z``
        is the floodplain (valley-floor) elevation; ``z_bl`` is that elevation at
        base level, and the thalweg there lies one bank height (the last cell's)
        below it. The closure must supply the hooks of the hydraulic-radius form
        (``_resistance_coefficient``, ``_unit_sediment_discharge``).
    Xi : float
        Fraction of the sediment in transport that exchanges with the banks: the
        ratio of channel mobility to sediment flux of Wickert et al. (2013, Eq. 29).
        Required; it has no default. ``0`` gives a channel that lives inside its
        floodplain, and values of order one give GRLP. Measured values (their
        Table 2; laboratory systems, noncohesive sediment):

        ==========================================  ============
        system                                      Xi
        ==========================================  ============
        braided, unvegetated (BV-1)                 1.02
        braided, then vegetated (BV-2)              0.39
        delta, steady or slowly changing base       0.11 to 0.25
        level (XES02, five stages)
        delta, subcritical flow (DB03-2)            0.22
        delta, supercritical flow (DB03-1)          0.06
        ==========================================  ============

        A noncohesive braided river is therefore near 1. Vegetation and cohesive
        banks lower it; no field values are given there.
    k_w : float
        Widening coefficient [m/(Pa s)]: bank retreat per unit of bank stress in
        excess of the closure's critical bank stress (docs/NOTE-widening-coefficient.md).
        Required; it has no default. Near its equilibrium the width relaxes with
        the time ``b / (1.2 k_w tau_c)``.
    k_n : float, optional
        Narrowing coefficient: the fraction of the sideways bed-load flux reaching
        a bank that stays there (OTTAR). Default: ``8 Xi``, so that one coefficient
        serves exchange, migration and narrowing
        (docs/NOTE-narrowing-and-exchange.md).
    water_level : float or "normal"
        Water-surface elevation at base level, or ``"normal"`` for normal depth at
        the outlet (no backwater).
    floodplain_manning_n : float, optional
        Manning's roughness of the floodplain (default: the channel's resistance).

    The initial channel is at the equilibrium of the width law (``W = N``) for normal
    flow on the initial bed, and bankfull; the optional segment field ``thalweg``
    gives the channel bed instead. If the width law has no equilibrium there wider
    than twice its depth (the banks cannot retreat as fast as ``k_n`` builds them),
    the solver refuses to start, and says what ``k_w`` or ``k_n`` would have to be. Widening and narrowing act for the fraction of time ``intermittency``. After each :meth:`evolve` the fields ``z`` (floodplain),
    ``thalweg``, ``b``, ``bank_height``, ``h``, ``water_surface``, ``overbank`` and
    ``Q_s_channel`` are written to the network.
    """

    def __init__(self, network, closure, Xi, k_w, k_n=None, water_level="normal",
                 intermittency=1.0, sinuosity=1.0, floodplain_manning_n=None,
                 g=9.805):
        super().__init__(network, closure, intermittency, sinuosity,
                         valley_confined=True)
        if not Xi >= 0:
            raise ValueError("Xi must be zero or positive")
        if not k_w >= 0:
            raise ValueError("k_w must be zero or positive")
        self.Xi = float(Xi)
        self.k_w = float(k_w)
        self.k_n = 8.0 * self.Xi if k_n is None else float(k_n)
        if not self.k_n >= 0:
            raise ValueError("k_n must be zero or positive")
        self._tau_c = float(closure.critical_bank_stress())
        self.water_level = water_level
        self.g = float(g)
        n = self._n
        self._Qn = np.abs(np.concatenate(self.Q))
        if np.any(self._Qn <= 0):
            raise NotImplementedError("every node needs a discharge (Q > 0)")
        self._Bn = np.concatenate(self.B).astype(float)
        self._down = self._fd[self._face_below]            # node below, -1 at outlet
        self._Ldown = self._fdx[self._face_below] * self.sinuosity
        self._out = int(np.nonzero(self._down < 0)[0][0])
        self._inn = np.nonzero(self._down >= 0)[0]
        self._K = closure._resistance_coefficient()
        self._Kfp = (self._K if floodplain_manning_n is None
                     else 1.0 / floodplain_manning_n)
        # upstream supply of bed material, per node (all of it into the channel)
        self._supply = np.zeros(n)
        heads = self._fd[self._head]
        np.add.at(self._supply, heads, self._head_supply(self._Bn[self._fwa])[self._head])
        self._read_initial_channel()

    # ------------------------------------------------------------------ #
    # Initial state
    # ------------------------------------------------------------------ #

    def _read_initial_channel(self):
        c = self.closure
        zf = np.concatenate(self._pull_z())
        z_d = np.where(self._down < 0, self.z_bl, zf[np.maximum(self._down, 0)])
        S = np.maximum((zf - z_d) / self._Ldown, 1e-9)
        zt, given = np.full(self._n, np.nan), np.zeros(self._n, bool)
        for si, seg in enumerate(self._segs):
            sl = slice(self._starts[si], self._starts[si] + self._lengths[si])
            try:
                zt[sl] = np.asarray(self.network.get_segment_field(seg, "thalweg"), float)
                given[sl] = True
            except KeyError:
                pass

        # The one use of the closure's equilibrium width: the upper bracket of the
        # width law's own equilibrium, W = N, for normal flow on the initial bed.
        b_hi = np.minimum(c.channel_width(self._Qn, S), 0.999 * self._Bn)

        def section(b):
            h = c.flow_depth_fixed_width(self._Qn, S, b)
            return self._section(h, np.where(given, zf - zt, h), b), h

        def rate(b):
            sec, h = section(b)
            return sec["dbdt"], h

        # the widest width at which the banks still retreat, searched downwards
        # from the bracket as far as a channel twice as wide as it is deep (the
        # narrowest the model holds), then refined by bisection in log b
        lo, hi = b_hi.copy(), b_hi.copy()
        found = rate(b_hi)[0] > 0                          # wants to be wider still
        # narrowing over widening, each per unit of its coefficient: the banks can
        # hold a width only where k_w / k_n exceeds it
        need = np.full(self._n, np.inf)
        for f in 10.0 ** (-4.0 * np.arange(1, 201) / 200.0):
            trial = f * b_hi
            sec, h = section(trial)
            channel = trial >= 2.0 * h                     # no narrower than 2:1
            new = ~found & channel & (sec["dbdt"] > 0)
            lo = np.where(new, trial, lo)
            hi = np.where(found | new, hi, trial)
            found |= new
            with np.errstate(divide="ignore", invalid="ignore"):
                need = np.minimum(need, np.where(
                    channel & (sec["widening"] > 0),
                    sec["narrowing"] / sec["widening"], np.inf))
        if not found.all():
            bad = ~found

            def needed(fraction):          # k_w / k_n that holds this share of b_hi
                sec = section(fraction * b_hi)[0]
                return float(np.max((sec["narrowing"] / sec["widening"])[bad]))

            ratio = float(np.max(need[bad]))
            fix = "give k_w above %.4g m/(Pa s)" % (ratio * self.k_n)
            if self.k_w > 0:
                fix += (", or k_n below %.4g (with the default k_n = 8 Xi, Xi below "
                        "%.4g)" % (self.k_w / ratio, self.k_w / ratio / 8.0))
            raise ValueError(
                "the width law has no equilibrium on the initial bed: the banks "
                "build (k_n = %.4g) faster than they can retreat (k_w = %.4g "
                "m/(Pa s)), and the channel would narrow past twice its depth, the "
                "narrowest channel the model holds. On this bed that needs k_w / "
                "k_n above about %.4g m/(Pa s): %s. A channel at 90 %% of its "
                "self-formed width needs k_w / k_n of %.4g m/(Pa s), and one at "
                "99 %%, %.4g m/(Pa s)."
                % (self.k_n, self.k_w, ratio, fix, needed(0.90), needed(0.99)))
        for _ in range(60):
            mid = np.sqrt(lo * hi)
            up = rate(mid)[0] > 0                          # still widening: root above
            lo, hi = np.where(up, mid, lo), np.where(up, hi, mid)
        b = hi
        h = rate(b)[1]
        zt = np.where(given, zt, zf - h)
        self.z_f, self.z_t, self.b = zf, zt, b
        self.h = np.maximum(h, 1e-6)
        self._check_width(self.b)

    def _check_width(self, b):
        if np.any(b >= 0.99 * self._Bn):
            raise NotImplementedError(
                "a channel as wide as its valley is not yet supported by the "
                "evolving-channel solver (no floodplain to exchange with)")

    # ------------------------------------------------------------------ #
    # One cross-section: flow, sediment discharges, exchange
    # ------------------------------------------------------------------ #

    def _flow(self, h, Hp, b, Q, B):
        """Conveyances and areas of the channel and the floodplain."""
        use_R = self.closure.hydraulic_radius
        W = B - b
        y = np.maximum(h - Hp, 0.0)
        A_c = b * h
        R_c = A_c / (b + 2.0 * np.minimum(h, Hp)) if use_R else h
        K_c = self._K * A_c * R_c ** (2 / 3.0)
        A_f = W * y
        R_f = A_f / (W + 2.0 * y) if use_R else y
        K_f = self._Kfp * A_f * R_f ** (2 / 3.0)
        return W, y, A_c, R_c, K_c, A_f, R_f, K_f

    def _section(self, h, H, b, Q=None, B=None):
        """The section at channel depths ``h``, bank heights ``H`` (negative bank
        heights are taken as zero) and channel widths ``b``: the friction slope,
        specific energy, sediment discharge of the channel and of the floodplain,
        the exchange per unit length, and the rate of change of the width."""
        c = self.closure
        Q = self._Qn if Q is None else Q
        B = self._Bn if B is None else B
        Hp = np.maximum(H, 0.0)
        W, y, A_c, R_c, K_c, A_f, R_f, K_f = self._flow(h, Hp, b, Q, B)
        Kt, A = K_c + K_f, A_c + A_f
        S_f = (Q / Kt) ** 2
        u = Q / A
        wet = y > 0
        with np.errstate(divide="ignore", invalid="ignore"):
            alpha = (K_c ** 3 / A_c ** 2
                     + np.where(wet, K_f ** 3 / np.where(wet, A_f, 1.0) ** 2, 0.0)) \
                / (Kt ** 3 / A ** 2)
            Qf = np.where(wet, self.intermittency * W * c._unit_sediment_discharge(
                np.where(wet, R_f, 1.0), S_f), 0.0)
        E = h + alpha * u * u / (2.0 * self.g)
        q_bed = c._unit_sediment_discharge(R_c, S_f)
        Qc = self.intermittency * b * q_bed
        X = self.Xi * Qc * (h - Hp) / (b * h)
        # width: widening by the bank stress in excess of its threshold, narrowing
        # by the bed load that the bank zone does not carry. The bank the deposit
        # is built over is never lower than one grain.
        Hb = np.maximum(Hp, c.D)
        tau_beta = c.rho * c.g * R_c * S_f / (1.0 + c.epsilon)
        widening = 2.0 * np.minimum(h, Hb) / Hb \
            * np.maximum(tau_beta - self._tau_c, 0.0)       # per unit k_w
        narrowing = (q_bed - c._unit_sediment_discharge(
            R_c / (1.0 + c.epsilon), S_f)) / (4.0 * (1.0 - self.lambda_p) * Hb)
        dbdt = self.intermittency * (self.k_w * widening - self.k_n * narrowing)
        return dict(S=S_f, E=E, Qc=Qc, Qf=Qf, X=X, y=y, dbdt=dbdt,
                    widening=widening, narrowing=narrowing)

    def _section_with_partials(self, h, H, b):
        """The section at ``(h, H, b)`` and the derivatives of each of its outputs
        with respect to each of the three (forward differences; every output of a
        cell depends on that cell's own state alone)."""
        s0 = self._section(h, H, b)
        dh, db = 1e-7 * h, 1e-7 * b
        keys = ("S", "E", "Qc", "Qf", "X", "dbdt")
        d = {}
        for name, s1, step in (("h", self._section(h + dh, H, b), dh),
                               ("H", self._section(h, H + dh, b), dh),
                               ("b", self._section(h, H, b + db), db)):
            d[name] = {k: (s1[k] - s0[k]) / step for k in keys}
        return s0, d

    # ------------------------------------------------------------------ #
    # The system: channel balance, floodplain balance, step backwater
    # ------------------------------------------------------------------ #

    def _boundary(self, zt, H, b):
        """Downstream boundary of the flow at the outlet node."""
        o = self._out
        zt_bl = self.z_bl - max(H[o], 0.0)                 # thalweg at base level
        if isinstance(self.water_level, str):
            if self.water_level != "normal":
                raise ValueError("water_level must be an elevation or 'normal'")
            return "normal", zt_bl, None
        h_b = float(self.water_level) - zt_bl
        if not h_b > 0:
            raise ValueError("the water level at base level is not above the "
                             "thalweg there")
        sb = self._section(np.array([h_b]), H[o:o + 1], b[o:o + 1],
                           self._Qn[o:o + 1], self._Bn[o:o + 1])
        return "level", zt_bl + sb["E"][0], sb["S"][0]

    def _system(self, zt, zf, h, b, zt_old, zf_old, b_old, dt, jacobian):
        """Residuals, each as a length [m]: the bed-material imbalance of the whole
        cell (channel and floodplain), that of the floodplain, the energy equation,
        and the width equation of every node; and the Jacobian with respect to
        ``(z_t, z_f, h, b)``.

        The width residual is divided by ``1 + dt / T_w``, with ``T_w`` the widening
        time at the old width, so that it reads as the error of the width itself
        however fast the banks respond."""
        n = self._n
        lam, B, Lc = self.lambda_p, self._Bn, self._Lcell
        H = zf - zt
        if jacobian:
            s, d = self._section_with_partials(h, H, b)
        else:
            s = self._section(h, H, b)
        c_B = dt / ((1.0 - lam) * B * Lc)                  # volume rate -> mean elevation
        c_f = dt / ((1.0 - lam) * (B - b) * Lc)            # -> floodplain elevation
        w = 1.0 / (1.0 + dt * self.intermittency * 1.2 * self.k_w * self._tau_c / b_old)
        inner = self._inner
        fu, fd = self._fu[inner], self._fd[inner]          # node -> node faces
        Qc_in = self._supply.copy()
        Qf_in = np.zeros(n)
        np.add.at(Qc_in, fd, s["Qc"][fu])
        np.add.at(Qf_in, fd, s["Qf"][fu])
        mean_old = (b_old * zt_old + (B - b_old) * zf_old) / B
        R_t = (b * zt + (B - b) * zf) / B - mean_old \
            + c_B * (s["Qc"] + s["Qf"] - Qc_in - Qf_in)
        own = s["Qf"] - Qf_in - Lc * s["X"]
        R_f = (zf - zf_old) + c_f * own
        kind, bc_a, bc_b = self._boundary(zt, H, b)
        i, dn, L = self._inn, self._down[self._inn], self._Ldown
        o = self._out
        G = np.zeros(n)
        G[i] = (zt[i] + s["E"][i] - 0.5 * s["S"][i] * L[i]
                - (zt[dn] + s["E"][dn] + 0.5 * s["S"][dn] * L[i]))
        if kind == "level":
            G[o] = zt[o] + s["E"][o] - 0.5 * s["S"][o] * L[o] - (bc_a + 0.5 * bc_b * L[o])
        else:
            G[o] = s["S"][o] * L[o] - (zt[o] - bc_a)
        R_b = w * ((b - b_old) - dt * s["dbdt"])
        res = np.concatenate([R_t, R_f, G, R_b])
        if not jacobian:
            return res, s, None

        nodes = np.arange(n)
        rows, cols, vals = [], [], []

        def add(r, c, v):
            rows.append(r); cols.append(c); vals.append(v)

        def add_section(r, cell, f):
            """Rows ``r`` hold a function of the section of cells ``cell`` whose
            derivatives with respect to ``(h, H, b)`` are ``f(name)``: with respect to
            z_t it is minus that with respect to H, with respect to z_f plus it."""
            add(r, cell, -f("H")); add(r, n + cell, f("H"))
            add(r, 2 * n + cell, f("h")); add(r, 3 * n + cell, f("b"))

        # whole-cell balance
        add(nodes, nodes, b / B)
        add(nodes, n + nodes, (B - b) / B)
        add(nodes, 3 * n + nodes, (zt - zf) / B)
        add_section(nodes, nodes, lambda k: c_B * (d[k]["Qc"] + d[k]["Qf"]))
        add_section(fd, fu, lambda k: -c_B[fd] * (d[k]["Qc"] + d[k]["Qf"])[fu])
        # floodplain balance
        add(n + nodes, n + nodes, 1.0)
        add(n + nodes, 3 * n + nodes, own * c_f / (B - b))
        add_section(n + nodes, nodes, lambda k: c_f * (d[k]["Qf"] - Lc * d[k]["X"]))
        add_section(n + fd, fu, lambda k: -c_f[fd] * d[k]["Qf"][fu])
        # energy
        add(2 * n + i, i, 1.0)
        add_section(2 * n + i, i, lambda k: (d[k]["E"] - 0.5 * d[k]["S"] * L)[i])
        add(2 * n + i, dn, -1.0)
        add_section(2 * n + i, dn, lambda k: -(d[k]["E"][dn] + 0.5 * d[k]["S"][dn] * L[i]))
        oa = np.array([o])
        if kind == "level":
            add(2 * n + oa, oa, 1.0)
            add_section(2 * n + oa, oa, lambda k: (d[k]["E"] - 0.5 * d[k]["S"] * L)[oa])
        else:      # S_f L - (z_t - z_t,bl), with z_t - z_t,bl = z_f - z_bl
            add(2 * n + oa, n + oa, -1.0)
            add_section(2 * n + oa, oa, lambda k: (d[k]["S"] * L)[oa])
        # width
        add(3 * n + nodes, 3 * n + nodes, w)
        add_section(3 * n + nodes, nodes, lambda k: -w * dt * d[k]["dbdt"])
        J = sparse.csc_matrix(
            (np.concatenate([np.broadcast_to(v, np.shape(r)).astype(float)
                             for r, v in zip(rows, vals)]),
             (np.concatenate(rows), np.concatenate(cols))), shape=(4 * n, 4 * n))
        return res, s, J

    # ------------------------------------------------------------------ #
    # Time stepping (backward Euler)
    # ------------------------------------------------------------------ #

    def evolve(self, nt, dt, tol=1e-6, max_iter=50):
        """Advance ``nt`` steps of ``dt`` [s] by backward Euler. A step that does not
        converge to ``tol`` [m] is retaken as two steps of half the length (up to 12
        times), and then accepted with a warning. ``last_substeps`` holds the number
        of steps that the last of the ``nt`` was taken in (1: no halving)."""
        for _ in range(int(nt)):
            self.last_substeps = 0
            self._advance(dt, tol, max_iter, 0)
        self._write_fields()
        self._advance_clock(int(nt) * dt)

    def _advance(self, dt, tol, max_iter, depth):
        zt, zf, h, b, ok, norm = self._newton(dt, tol, max_iter)
        if not ok and depth < 12:
            self._advance(0.5 * dt, tol, max_iter, depth + 1)
            self._advance(0.5 * dt, tol, max_iter, depth + 1)
            return
        if not ok:
            warnings.warn("Newton did not converge to tol=%g m (residual %g m); "
                          "result may be under-converged." % (tol, norm),
                          RuntimeWarning)
        self.z_t, self.z_f, self.h, self.b = zt, zf, h, b
        self.last_substeps += 1
        self._finish_step()

    def _width(self, h, H, b, b_old, dt):
        """The width that satisfies the width equation of every cell at depths ``h``
        and bank heights ``H``: the root in ``b`` of ``(b - b_old) - dt db/dt``,
        nearest the guess ``b``. The equation of a cell involves that cell alone,
        so this is one scalar root per cell: bracketed, then Newton's method inside
        the bracket with bisection as its fallback. ``nan`` where there is no root
        inside the valley."""
        B = self._Bn
        w = 1.0 / (1.0 + dt * self.intermittency * 1.2 * self.k_w * self._tau_c / b_old)

        def g(x):
            return w * ((x - b_old) - dt * self._section(h, H, x)["dbdt"])

        b = np.clip(b, 1e-9 * B, (1.0 - 1e-12) * B)
        gb = g(b)
        lo, hi = b.copy(), b.copy()
        glo, ghi = gb.copy(), gb.copy()
        for _ in range(60):                                # widen the bracket
            up, down = ghi < 0, glo > 0
            if not (up.any() or down.any()):
                break
            hi = np.where(up, np.minimum(2.0 * hi, (1.0 - 1e-12) * B), hi)
            lo = np.where(down, 0.5 * lo, lo)
            ghi, glo = np.where(up, g(hi), ghi), np.where(down, g(lo), glo)
        bad = (ghi < 0) | (glo > 0)
        for _ in range(100):
            done = (np.abs(gb) < 1e-12) | (hi - lo < 1e-14 * b) | bad
            if done.all():
                break
            db = 1e-7 * b
            slope = (g(b + db) - gb) / db
            with np.errstate(divide="ignore", invalid="ignore"):
                trial = b - gb / slope
            inside = np.isfinite(trial) & (trial > lo) & (trial < hi)
            trial = np.where(inside, trial, 0.5 * (lo + hi))
            b = np.where(done, b, trial)
            gb = np.where(done, gb, g(b))
            below = gb < 0
            lo, hi = np.where(below & ~done, b, lo), np.where(~below & ~done, b, hi)
        return np.where(bad, np.nan, b)

    def _reduced(self, zt, zf, h, b, old, dt, jacobian):
        """The system with the width of every cell on its own equation
        (:meth:`_width`): residuals of the two balances and of the energy equation,
        and their Jacobian with respect to ``(z_t, z_f, h)`` with the width following
        (the 4x4 block Jacobian with its width block eliminated). Solving the width
        equation exactly at every trial state keeps a fast-responding width on its
        constraint, which a Newton step in all four unknowns leaves by an amount
        that grows with the square of the step."""
        n = self._n
        b = self._width(h, zf - zt, b, old[2], dt)
        if not np.all(np.isfinite(b)):
            return None, b, None
        res, s, J = self._system(zt, zf, h, b, *old, dt, jacobian)
        if not jacobian:
            return res[:3 * n], b, None
        J = J.tocsr()
        A, Bc = J[:3 * n, :3 * n], J[:3 * n, 3 * n:]
        C, D = J[3 * n:, :3 * n], J[3 * n:, 3 * n:].diagonal()
        return res[:3 * n], b, (A - Bc @ sparse.diags(1.0 / D) @ C).tocsc()

    def _newton(self, dt, tol, max_iter):
        n = self._n
        zt, zf, h = self.z_t.copy(), self.z_f.copy(), self.h.copy()
        old = (self.z_t, self.z_f, self.b)
        res, b, J = self._reduced(zt, zf, h, self.b.copy(), old, dt, True)
        self.last_iterations = 0
        if res is None:
            return zt, zf, h, self.b.copy(), False, np.inf
        norm = np.max(np.abs(res))
        for k in range(int(max_iter)):
            if norm < tol:
                break
            step = spsolve(J, -res)
            if not np.all(np.isfinite(step)):
                break
            damp, improved = 1.0, False
            for _ in range(30):
                zt2, zf2, h2 = (zt + damp * step[:n], zf + damp * step[n:2 * n],
                                h + damp * step[2 * n:])
                if np.all(h2 > 0):
                    res2, b2, _ = self._reduced(zt2, zf2, h2, b, old, dt, False)
                    if res2 is not None and np.all(np.isfinite(res2)) \
                            and np.max(np.abs(res2)) < norm:
                        improved = True
                        break
                damp *= 0.5
            if not improved:
                break
            zt, zf, h = zt2, zf2, h2
            res, b, J = self._reduced(zt, zf, h, b2, old, dt, True)
            norm = np.max(np.abs(res))
            self.last_iterations = k + 1
        return zt, zf, h, b, norm < tol, norm

    def _finish_step(self):
        """After a step: hold the bank height at or above zero (a channel filled
        past its banks becomes one surface with its floodplain, at the mean
        elevation, which conserves the bed material of the cell)."""
        B = self._Bn
        self._check_width(self.b)
        over = self.z_t > self.z_f
        if over.any():
            mean = (self.b * self.z_t + (B - self.b) * self.z_f) / B
            self.z_t = np.where(over, mean, self.z_t)
            self.z_f = np.where(over, mean, self.z_f)

    # ------------------------------------------------------------------ #
    # Output
    # ------------------------------------------------------------------ #

    def stored_volume(self):
        """Bed material stored in the valley above elevation zero [m^3]."""
        return float(np.sum((1.0 - self.lambda_p) * self._Lcell
                            * (self.b * self.z_t + (self._Bn - self.b) * self.z_f)))

    def boundary_fluxes(self):
        """Bed material entering at the heads, and leaving through the outlet
        (channel plus floodplain) [m^3/s], for the current state."""
        s = self._section(self.h, self.z_f - self.z_t, self.b)
        o = self._out
        return float(self._supply.sum()), float(s["Qc"][o] + s["Qf"][o])

    def _write_fields(self):
        H = self.z_f - self.z_t
        s = self._section(self.h, H, self.b)
        out = {"z": self.z_f, "thalweg": self.z_t, "b": self.b, "bank_height": H,
               "h": self.h, "water_surface": self.z_t + self.h,
               "overbank": s["y"] > 0, "Q_s_channel": s["Qc"]}
        for si, seg in enumerate(self._segs):
            sl = slice(self._starts[si], self._starts[si] + self._lengths[si])
            for name, values in out.items():
                self.network.set_segment_field(seg, name, values[sl].copy())
