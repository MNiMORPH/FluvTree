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
channel that changes. Thalweg, floodplain and flow depth are solved together, by
damped Newton iteration, with backward Euler in time.

**This is the first step of docs/DESIGN-evolving-channel.md.** The channel width is
held at its threshold (self-formed) value for the discharge and the friction slope
of the section, solved with the rest of the state; the widening and narrowing rates,
a channel that forms anew, and confluences are later steps. A strip of floodplain
that becomes channel, or the reverse, changes hands at the channel's expense or to
its gain, so that the bed material of the cell is conserved. A cell whose channel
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
    water_level : float or "normal"
        Water-surface elevation at base level, or ``"normal"`` for normal depth at
        the outlet (no backwater).
    floodplain_manning_n : float, optional
        Manning's roughness of the floodplain (default: the channel's resistance).

    The initial channel is the self-formed channel of the initial bed and its normal
    depth, so the initial flow is bankfull; the optional segment field ``thalweg``
    gives the channel bed instead. After each :meth:`evolve` the fields ``z`` (floodplain),
    ``thalweg``, ``b``, ``bank_height``, ``h``, ``water_surface``, ``overbank`` and
    ``Q_s_channel`` are written to the network.
    """

    def __init__(self, network, closure, Xi, water_level="normal", intermittency=1.0,
                 sinuosity=1.0, floodplain_manning_n=None, g=9.805):
        super().__init__(network, closure, intermittency, sinuosity,
                         valley_confined=True)
        if not Xi >= 0:
            raise ValueError("Xi must be zero or positive")
        self.Xi = float(Xi)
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
        b = c.channel_width(self._Qn, S)
        H = c.flow_depth_fixed_width(self._Qn, S, b)
        zt = zf - H
        for si, seg in enumerate(self._segs):
            sl = slice(self._starts[si], self._starts[si] + self._lengths[si])
            try:
                zt[sl] = np.asarray(self.network.get_segment_field(seg, "thalweg"), float)
            except KeyError:
                pass
        self.z_f, self.z_t = zf, zt
        self.h = np.maximum(zf - zt, 1e-6)
        self.b = self._section(self.h, zf - zt)["b"]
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

    def _section(self, h, H, Q=None, B=None):
        """The section at channel depths ``h`` and bank heights ``H`` (negative bank
        heights are taken as zero): the channel width at its threshold value for the
        friction slope, the friction slope, specific energy, sediment discharge of
        the channel and of the floodplain, and the exchange per unit length."""
        c = self.closure
        Q = self._Qn if Q is None else Q
        B = self._Bn if B is None else B
        Hp = np.maximum(H, 0.0)
        # width: b = b_thr(Q, S_f(b)). The threshold width falls as b**(-7/3) in a
        # wide channel within its banks, so a Newton step in log b with that slope
        # is exact there and close elsewhere.
        b = np.minimum(c.channel_width(Q, np.full(np.shape(h), 1e-3)), 0.5 * B) \
            + 0.0 * h
        for _ in range(8):
            Kt = sum(self._flow(h, Hp, b, Q, B)[i] for i in (4, 7))
            target = c.channel_width(Q, (Q / Kt) ** 2)
            b = np.minimum(b * (target / b) ** 0.3, 0.999 * B)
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
        Qc = self.intermittency * b * c._unit_sediment_discharge(R_c, S_f)
        X = self.Xi * Qc * (h - Hp) / (b * h)
        return dict(S=S_f, E=E, Qc=Qc, Qf=Qf, X=X, y=y, b=b)

    def _section_with_partials(self, h, H):
        """The section at ``(h, H)`` and the derivatives of each of its outputs with
        respect to ``h`` and to ``H`` (forward differences; every output of a cell
        depends on that cell's own state alone)."""
        s0 = self._section(h, H)
        dh = 1e-7 * h
        sh = self._section(h + dh, H)
        sH = self._section(h, H + dh)
        keys = ("S", "E", "Qc", "Qf", "X", "b")
        d_h = {k: (sh[k] - s0[k]) / dh for k in keys}
        d_H = {k: (sH[k] - s0[k]) / dh for k in keys}
        return s0, d_h, d_H

    # ------------------------------------------------------------------ #
    # The system: channel balance, floodplain balance, step backwater
    # ------------------------------------------------------------------ #

    def _boundary(self, zt, H):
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
        sb = self._section(np.array([h_b]), H[o:o + 1], self._Qn[o:o + 1],
                           self._Bn[o:o + 1])
        return "level", zt_bl + sb["E"][0], sb["S"][0]

    def _system(self, zt, zf, h, zt_old, zf_old, dt, jacobian):
        """Residuals, each as an elevation [m]: the bed-material imbalance of the
        whole cell (channel and floodplain), that of the floodplain, and the energy
        equation of every node; and the Jacobian with respect to ``(z_t, z_f, h)``."""
        n = self._n
        lam, B, Lc = self.lambda_p, self._Bn, self._Lcell
        H = zf - zt
        if jacobian:
            s, d_h, d_H = self._section_with_partials(h, H)
        else:
            s = self._section(h, H)
        b = s["b"]
        c_B = dt / ((1.0 - lam) * B * Lc)                  # volume rate -> mean elevation
        c_f = dt / ((1.0 - lam) * (B - b) * Lc)            # -> floodplain elevation
        inner = self._inner
        fu, fd = self._fu[inner], self._fd[inner]          # node -> node faces
        Qc_in = self._supply.copy()
        Qf_in = np.zeros(n)
        np.add.at(Qc_in, fd, s["Qc"][fu])
        np.add.at(Qf_in, fd, s["Qf"][fu])
        mean_old = (self.b * zt_old + (B - self.b) * zf_old) / B
        R_t = (b * zt + (B - b) * zf) / B - mean_old \
            + c_B * (s["Qc"] + s["Qf"] - Qc_in - Qf_in)
        R_f = (zf - zf_old) + c_f * (s["Qf"] - Qf_in - Lc * s["X"])
        kind, bc_a, bc_b = self._boundary(zt, H)
        i, d, L = self._inn, self._down[self._inn], self._Ldown
        o = self._out
        G = np.zeros(n)
        G[i] = (zt[i] + s["E"][i] - 0.5 * s["S"][i] * L[i]
                - (zt[d] + s["E"][d] + 0.5 * s["S"][d] * L[i]))
        if kind == "level":
            G[o] = zt[o] + s["E"][o] - 0.5 * s["S"][o] * L[o] - (bc_a + 0.5 * bc_b * L[o])
        else:
            G[o] = s["S"][o] * L[o] - (zt[o] - bc_a)
        res = np.concatenate([R_t, R_f, G])
        if not jacobian:
            return res, s, None

        nodes = np.arange(n)
        rows, cols, vals = [], [], []

        def add(r, c, v):
            rows.append(r); cols.append(c); vals.append(v)

        # an output's derivatives: with respect to z_t it is minus that with respect
        # to H, with respect to z_f plus it, and with respect to h its own
        tot_H = (d_H["b"] * (zt - zf) / B + c_B * (d_H["Qc"] + d_H["Qf"]))
        tot_h = (d_h["b"] * (zt - zf) / B + c_B * (d_h["Qc"] + d_h["Qf"]))
        add(nodes, nodes, b / B - tot_H)
        add(nodes, n + nodes, (B - b) / B + tot_H)
        add(nodes, 2 * n + nodes, tot_h)
        up_H = d_H["Qc"] + d_H["Qf"]
        up_h = d_h["Qc"] + d_h["Qf"]
        add(fd, fu, c_B[fd] * up_H[fu])
        add(fd, n + fu, -c_B[fd] * up_H[fu])
        add(fd, 2 * n + fu, -c_B[fd] * up_h[fu])
        own = s["Qf"] - Qf_in - Lc * s["X"]
        fl_H = c_f * (d_H["Qf"] - Lc * d_H["X"]) + own * c_f / (B - b) * d_H["b"]
        fl_h = c_f * (d_h["Qf"] - Lc * d_h["X"]) + own * c_f / (B - b) * d_h["b"]
        add(n + nodes, nodes, -fl_H)
        add(n + nodes, n + nodes, 1.0 + fl_H)
        add(n + nodes, 2 * n + nodes, fl_h)
        add(n + fd, fu, c_f[fd] * d_H["Qf"][fu])
        add(n + fd, n + fu, -c_f[fd] * d_H["Qf"][fu])
        add(n + fd, 2 * n + fu, -c_f[fd] * d_h["Qf"][fu])
        own_H = d_H["E"] - 0.5 * d_H["S"] * L
        own_h = d_h["E"] - 0.5 * d_h["S"] * L
        add(2 * n + i, i, 1.0 - own_H[i])
        add(2 * n + i, n + i, own_H[i])
        add(2 * n + i, 2 * n + i, own_h[i])
        dn_H = d_H["E"][d] + 0.5 * d_H["S"][d] * L[i]
        dn_h = d_h["E"][d] + 0.5 * d_h["S"][d] * L[i]
        add(2 * n + i, d, -1.0 + dn_H)
        add(2 * n + i, n + d, -dn_H)
        add(2 * n + i, 2 * n + d, -dn_h)
        oa = np.array([o])
        if kind == "level":
            add(2 * n + oa, oa, 1.0 - own_H[oa])
            add(2 * n + oa, n + oa, own_H[oa])
            add(2 * n + oa, 2 * n + oa, own_h[oa])
        else:      # S_f L - (z_t - z_t,bl), with z_t - z_t,bl = z_f - z_bl
            add(2 * n + oa, oa, -d_H["S"][oa] * L[oa])
            add(2 * n + oa, n + oa, d_H["S"][oa] * L[oa] - 1.0)
            add(2 * n + oa, 2 * n + oa, d_h["S"][oa] * L[oa])
        J = sparse.csc_matrix(
            (np.concatenate([np.broadcast_to(v, np.shape(r)).astype(float)
                             for r, v in zip(rows, vals)]),
             (np.concatenate(rows), np.concatenate(cols))), shape=(3 * n, 3 * n))
        return res, s, J

    # ------------------------------------------------------------------ #
    # Time stepping (backward Euler)
    # ------------------------------------------------------------------ #

    def evolve(self, nt, dt, tol=1e-6, max_iter=50):
        """Advance ``nt`` steps of ``dt`` [s] by backward Euler. A step that does not
        converge to ``tol`` [m] is retaken as two steps of half the length (up to 12
        times), and then accepted with a warning."""
        for _ in range(int(nt)):
            self._advance(dt, tol, max_iter, 0)
        self._write_fields()
        self._advance_clock(int(nt) * dt)

    def _advance(self, dt, tol, max_iter, depth):
        zt, zf, h, ok, norm = self._newton(dt, tol, max_iter)
        if not ok and depth < 12:
            self._advance(0.5 * dt, tol, max_iter, depth + 1)
            self._advance(0.5 * dt, tol, max_iter, depth + 1)
            return
        if not ok:
            warnings.warn("Newton did not converge to tol=%g m (residual %g m); "
                          "result may be under-converged." % (tol, norm),
                          RuntimeWarning)
        self.z_t, self.z_f, self.h = zt, zf, h
        self._finish_step()

    def _newton(self, dt, tol, max_iter):
        n = self._n
        zt, zf, h = self.z_t.copy(), self.z_f.copy(), self.h.copy()
        zt_old, zf_old = self.z_t, self.z_f
        res, s, J = self._system(zt, zf, h, zt_old, zf_old, dt, True)
        norm = np.max(np.abs(res))
        self.last_iterations = 0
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
                    res2 = self._system(zt2, zf2, h2, zt_old, zf_old, dt, False)[0]
                    if np.all(np.isfinite(res2)) and np.max(np.abs(res2)) < norm:
                        improved = True
                        break
                damp *= 0.5
            if not improved:
                break
            zt, zf, h = zt2, zf2, h2
            res, s, J = self._system(zt, zf, h, zt_old, zf_old, dt, True)
            norm = np.max(np.abs(res))
            self.last_iterations = k + 1
        return zt, zf, h, norm < tol, norm

    def _finish_step(self):
        """After a step: keep the width the section arrived at, and hold the bank
        height at or above zero (a channel filled past its banks becomes one surface
        with its floodplain, at the mean elevation, which conserves the bed material
        of the cell)."""
        B = self._Bn
        self.b = self._section(self.h, self.z_f - self.z_t)["b"]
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
        s = self._section(self.h, self.z_f - self.z_t)
        o = self._out
        return float(self._supply.sum()), float(s["Qc"][o] + s["Qf"][o])

    def _write_fields(self):
        H = self.z_f - self.z_t
        s = self._section(self.h, H)
        out = {"z": self.z_f, "thalweg": self.z_t, "b": self.b, "bank_height": H,
               "h": self.h, "water_surface": self.z_t + self.h,
               "overbank": s["y"] > 0, "Q_s_channel": s["Qc"]}
        for si, seg in enumerate(self._segs):
            sl = slice(self._starts[si], self._starts[si] + self._lengths[si])
            for name, values in out.items():
                self.network.set_segment_field(seg, name, values[sl].copy())
