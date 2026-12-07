"""
A TRIAL of the depth and split weights from the two-row system's own modes, in the flow solve
(flow_parts="two"), without touching src: the instance's `_energy_rows_two` is replaced by rows that
take each reach's friction term in slope space as

    Psi S(up) + (I - Psi) S(down),   Psi = (1 - psi_s) I + (psi_h + psi_s - 1) P_h ,

S = (S_c, S_f) the parts' friction slopes, P_h the projector onto the depth mode's slopes along the
split mode's (each node's, from the 2x2 linearization of the rows at its state; the reach's the mean
of its two ends'), psi_h = psi(rho_h) on the upper node, psi_s = psi(rho_s) on the lower, rho from the
harmonic mean of the ends' lengths over L (as `_split_pair`).
Variants (attribute `trial`):
  "modal"   P_h modal, lam_h and lam_s the eigenvalues' lengths (exact for both modes, linearized)
  "sbar"    P_h = e w' (e = (1, 1), w the discharge shares: the split-weight build's S_bar), the
            same exact lengths (isolates the decomposition from the lengths)
  "sbar.K"  the build's S_bar, psi_h from h_K / (kappa S), psi_s from lambda's closed form
  "nomirror" the build's fitted depth weight on BOTH rows (psi_h on the upper node of the floodplain's
            row too: the build without decision 3's mirror)
  "sbar.div" the build's split_weight="fitted" with fit 10/3 (psi_h from h / (kappa S)): a check
            that these rows are the build's
The outlet's row and the heads' rows are the build's. The Jacobian is by central differences of
these rows (a trial: no analytic derivatives).

The per-node modes: with M = d(l_c, l_f)/d(h, sigma), N = d(S_c, S_f)/d(h, sigma) (`_parts_two`),
the rows linearized are M y' = -N y; a mode y ~ exp(x / l) has det(l N + M) = 0:
    c0 l^2 + c1 l + c2 = 0,  c0 = det N, c1 = M11 N22 + M22 N11 - M12 N21 - M21 N12, c2 = det M.
lam_h = the positive root (decay upstream), lam_s = minus the negative root (decay downstream).
In bank (c2 = 0) the roots are 0 (the split, lam_s = 0) and -c1 / c0 (the divided channel's backwater,
(1 - Fr^2)-like, exact). Where there is no positive root (no subcritical depth mode) lam_h = 0 (psi_h 1):
a guard, a proposal; not reached in the cases run.
"""
import numpy as np
from fluvtree.solvers.evolving_channel import _fitted_psi, EvolvingChannelSolver

KAPPA = 10.0 / 3.0


def node_modes(p):
    """lam_h, lam_s and the depth projector P_h (n x 2 x 2) of every node, from `_parts_two`'s p."""
    M11, M12, M21, M22 = p["dlc_dh"], p["dlc_ds"], p["dlf_dh"], p["dlf_ds"]
    N11, N12, N21, N22 = p["dSc_dh"], p["dSc_ds"], np.zeros_like(p["dSc_dh"]), p["dSf_ds"]
    c0 = N11 * N22 - N12 * N21
    c1 = M11 * N22 + M22 * N11 - M12 * N21 - M21 * N12
    c2 = M11 * M22 - M12 * M21
    ok = (c0 != 0)
    c0s = np.where(ok, c0, -1.0)
    disc = np.maximum(c1 * c1 - 4.0 * c0s * c2, 0.0)
    q = -0.5 * (c1 + np.where(c1 >= 0, 1.0, -1.0) * np.sqrt(disc))
    r1 = q / c0s
    r2 = np.where(q != 0, c2 / np.where(q != 0, q, 1.0), 0.0)
    lam_h = np.where(ok, np.maximum(np.maximum(r1, r2), 0.0), 0.0)
    lam_s = np.where(ok, np.maximum(-np.minimum(r1, r2), 0.0), 0.0)
    vec = []
    for l in (lam_h, -lam_s):
        A11, A12, A21, A22 = l * N11 + M11, l * N12 + M12, l * N21 + M21, l * N22 + M22
        top = np.abs(A11) + np.abs(A12) >= np.abs(A21) + np.abs(A22)
        v1, v2 = np.where(top, -A12, -A22), np.where(top, A11, A21)     # null vector of A
        zero = (v1 == 0) & (v2 == 0)
        v1, v2 = np.where(zero, 0.0, v1), np.where(zero, 1.0, v2)
        vec.append((N11 * v1 + N12 * v2, N21 * v1 + N22 * v2))          # its slopes, N v
    (e0, e1), (d0, d1) = vec
    den = d1 * e0 - d0 * e1
    bad = ~ok | (np.abs(den) < 1e-14 * ((np.abs(e0) + np.abs(e1)) * (np.abs(d0) + np.abs(d1)) + 1e-300))
    dens = np.where(bad, 1.0, den)
    P = np.empty((M11.size, 2, 2))
    P[:, 0, 0] = np.where(bad, 1.0, e0 * d1 / dens)
    P[:, 0, 1] = np.where(bad, 0.0, -e0 * d0 / dens)
    P[:, 1, 0] = np.where(bad, 0.0, e1 * d1 / dens)
    P[:, 1, 1] = np.where(bad, 0.0, -e1 * d0 / dens)
    return lam_h, lam_s, P


def _pair_psi(lu, ld, L):
    tot = lu + ld
    z = tot <= 0
    rho = np.where(z, 0.0, 2.0 * lu * ld / (np.where(z, 1.0, tot) * L))
    return _fitted_psi(rho)[0]


def attach(s, trial):
    """Replace the instance's `_energy_rows_two` by the trial rows."""
    base = EvolvingChannelSolver._energy_rows_two.__get__(s)
    s.trial = trial

    def rows(zt, zf, h, sig, b, partials=False):
        G0 = base(zt, zf, h, sig, b, False)[0]          # the build: heads, outlet, dry nodes
        n = s._n
        H = zf - zt
        Hp = np.maximum(H, 0.0)
        Q, B = s._Qn, s._Bn
        p = s._parts_two(h, sig, Hp, b, Q, B)
        i, L = s._inn, s._Ldown
        dn = s._down[i]
        Lc, Lf = zt + p["lc"], zt + p["lf"]
        if getattr(s, "frozen", None) is not None:
            # the weights LAGGED: formed from the state s.frozen = (h, sigma), held through the solve
            hw, sw_ = s.frozen
            pw = s._parts_two(hw, sw_, Hp, b, Q, B)
            ph, ps, Pr = weights(s, s.trial, hw, sw_, Hp, b, Q, B, pw)
        else:
            ph, ps, Pr = weights(s, s.trial, h, sig, Hp, b, Q, B, p)
        kb = ph + ps - 1.0
        Su = np.stack([p["Sc"][i], p["Sf"][i]], axis=1)
        Sd = np.stack([p["Sc"][dn], p["Sf"][dn]], axis=1)
        diff = Su - Sd
        fr = (1.0 - ps)[:, None] * Su + ps[:, None] * Sd + kb[:, None] * np.einsum("kab,kb->ka", Pr, diff)
        if s.trial == "sbar.div" and getattr(s, "frozen", None) is None:
            # the build's form: each node's own S_bar (P applied at its node)
            Pn = weights.P
            fr = (1.0 - ps)[:, None] * Su + ps[:, None] * Sd + kb[:, None] * (
                np.einsum("kab,kb->ka", Pn[i], Su) - np.einsum("kab,kb->ka", Pn[dn], Sd))
        return finish(s, G0, fr, Lc, Lf, i, dn, L, Q, n, zt, zf, h, sig, b, partials, rows)

    s._energy_rows_two = rows
    return s


def weights(s, trial, h, sig, Hp, b, Q, B, p):
    """psi_h, psi_s of each reach (by the solver's inner nodes) and the reach's projector P."""
    n = s._n
    i, L = s._inn, s._Ldown
    dn = s._down[i]
    if True:
        if trial in ("modal", "sbar"):
            lam_h, lam_s, P = node_modes(p)
        if s.trial == "sbar.K":
            g = s._geometry_two(h, Hp, b, B)
            Kt = g["K_c"] + g["K_f"]
            dK = g["dK_c"] + g["dK_f"]
            on = (Q > 0) & (dK > 0) & (p["S"] > 0)
            lam_h = np.where(on, (5.0 / 3.0) * Kt / np.where(on, dK, 1.0)
                             / (KAPPA * np.where(on, p["S"], 1.0)), 0.0)
            lam_s = s._split_length(h, Hp, b, B)[0]
        if s.trial == "sbar.div":            # the build's split_weight="fitted", fit 10/3 (a check)
            on = (Q > 0) & (p["S"] > 0)
            lam_h = np.where(on, h / (KAPPA * np.where(on, p["S"], 1.0)), 0.0)
            lam_s = s._split_length(h, Hp, b, B)[0]
        if s.trial == "nomirror":            # the build without the mirror: psi_h on both rows
            on = (Q > 0) & (p["S"] > 0)
            lam_h = np.where(on, h / (KAPPA * np.where(on, p["S"], 1.0)), 0.0)
            lam_s = lam_h
        if s.trial in ("sbar", "sbar.K", "sbar.div", "nomirror"):
            Qs = np.where(Q > 0, Q, 1.0)
            wc, wf = np.where(Q > 0, p["Qc"] / Qs, 1.0), np.where(Q > 0, p["Qf"] / Qs, 0.0)
            P = np.zeros((n, 2, 2))
            P[:, 0, 0], P[:, 0, 1], P[:, 1, 0], P[:, 1, 1] = wc, wf, wc, wf
        ph = _pair_psi(lam_h[i], lam_h[dn], L[i])
        ps = _pair_psi(lam_s[i], lam_s[dn], L[i])
        if s.trial == "nomirror":
            ps = 1.0 - ph                      # kb = 0: Psi = psi_h I on both parts
        weights.P = P
        return ph, ps, 0.5 * (P[i] + P[dn])


def finish(s, G0, fr, Lc, Lf, i, dn, L, Q, n, zt, zf, h, sig, b, partials, rows):
    if True:
        Gc, Gf = G0[:n].copy(), G0[n:].copy()
        Gc[i] = Lc[i] - Lc[dn] - L[i] * fr[:, 0]
        w = s._q_share[i]
        Gf_new = np.zeros(n)
        np.add.at(Gf_new, dn, w * (Lf[i] - Lf[dn] - L[i] * fr[:, 1]))
        Q_above = np.zeros(n)
        np.add.at(Q_above, dn, Q[i])
        top = (Q_above == 0) & (Q > 0)
        dry = Q == 0
        Gf = np.where(top | dry, Gf, Gf_new)
        Gc = np.where(dry, Gc, Gc)
        G = np.concatenate([Gc, Gf])
        if not partials:
            return G, None
        x = np.concatenate([h, sig])
        J = np.zeros((2 * n, 2 * n))
        for k in range(2 * n):
            e = 1e-6 * max(abs(x[k]), 1e-6)
            xp, xm = x.copy(), x.copy()
            xp[k] += e
            xm[k] -= e
            J[:, k] = (rows(zt, zf, xp[:n], xp[n:], b)[0] - rows(zt, zf, xm[:n], xm[n:], b)[0]) / (2 * e)
        from scipy import sparse
        return G, sparse.csr_matrix(J)


def solve_lagged(s, h, sig, passes=30, tol=1e-9):
    """The flow solve with the weights lagged (Picard on the weights): each pass solves the rows
    with the weights of the last pass's state, until the state moves by less than tol. Returns h, sigma,
    converged, passes."""
    for k in range(passes):
        s.frozen = (h.copy(), sig.copy())
        h2, sig2, ok = s._flow_once_two(h.copy(), sig.copy(), tol, 60)
        if not ok:
            s.frozen = None
            return h2, sig2, False, k + 1
        moved = np.max(np.abs(h2 - h))
        h, sig = h2, sig2
        if moved < tol:
            s.frozen = None
            return h, sig, True, k + 1
    s.frozen = None
    return h, sig, False, passes
