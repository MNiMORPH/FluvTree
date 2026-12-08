"""
A TRIAL of the build's fitted depth weight in evolve with two flows, STATE-DEPENDENT as the divided
channel's is in evolve today (the smallest step: the split-weight build's rows with psi_h of h / (kappa S),
kappa = 10/3, in place of 1/2), without touching src. The rows of `_rows_two_system` with
split_weight="fitted":
    (1 - psi_s) S_p(up) + psi_s S_p(down) + (psi_h + psi_s - 1) (S_bar(up) - S_bar(down)),
psi_h = `_fitted_weight(s, h)` of the reach (the divided section's friction slope S and the depth h of
both ends, as the divided channel's evolve), psi_s of lambda (state-dependent, as built). The Jacobian:
the build's `_jacobian_two_split` with psi_h per reach, plus the terms through psi_h, as the divided
channel's `_system` writes them (lines "through the weight"):
    q = -w L (S_bar(up) - S_bar(down)) d psi_h / d rho,  d rho = c_u (S dh - h dS)(up) + c_d (...)(down),
with dS the section's partials (the width following), by "h", "H" and "sigma" (S does not depend on sigma:
its partial is zero).
"""
import numpy as np
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as E

KAPPA = 10.0 / 3.0


def attach_state(s):
    s.split_weight = "fitted"
    rows0 = E._rows_two_system.__get__(s)

    def fitted(sec):
        saved = s._friction_fit
        s._friction_fit = KAPPA
        try:
            return s._fitted_weight(sec, sec["h_two"])
        finally:
            s._friction_fit = saved

    def rows(zt, H, b, sec, kind):
        Gc, Gf, low = rows0(zt, H, b, sec, kind)
        n = s._n
        i, L = s._inn, s._Ldown
        dn = s._down[i]
        psi_h = fitted(sec)[0][i]
        pss = s._split_pair(sec["lam2"][i], sec["lam2"][dn], L[i])[0]
        kb = psi_h + pss - 1.0
        lc, lf = zt + sec["lc"], zt + sec["lf"]
        fr = lambda S_p: (1.0 - pss) * S_p[i] + pss * S_p[dn] + kb * (sec["Sb2"][i] - sec["Sb2"][dn])
        Gc_new = Gc.copy()
        Gc_new[i] = lc[i] - lc[dn] - L[i] * fr(sec["Sc2"])
        Gf_new = np.zeros(n)
        w = s._q_share[i]
        np.add.at(Gf_new, dn, w * (lf[i] - lf[dn] - L[i] * fr(sec["Sf2"])))
        Q = s._Qn
        dry = Q == 0
        keep_f = np.zeros(n, bool)
        keep_f[low[0]] = True
        return np.where(dry, Gc, Gc_new), np.where(dry | keep_f, Gf, Gf_new), low

    def jac(add, add_section, sec, d, kind, low):
        n, o = s._n, s._out
        i, L = s._inn, s._Ldown
        dn = s._down[i]
        w = s._q_share[i]
        psi, dpsi, c_u, c_d, _, _ = fitted(sec)
        psi_h, dpsi_h, cu, cd = psi[i], dpsi[i], c_u[i], c_d[i]
        lam, Sb = sec["lam2"], sec["Sb2"]
        pss, dpss, e_u, e_d = s._split_pair(lam[i], lam[dn], L[i])
        kb = psi_h + pss - 1.0
        h = sec["h_two"]
        S = sec["S"]
        for r, wr, l_p, S_p in ((2 * n + i, 1.0, "lc", "Sc2"), (3 * n + dn, w, "lf", "Sf2")):
            q = -wr * L[i] * (sec[S_p][dn] - sec[S_p][i] + Sb[i] - Sb[dn]) * dpss   # through psi_s
            qh = -wr * L[i] * (Sb[i] - Sb[dn]) * dpsi_h                            # through psi_h
            add(r, i, wr)
            add(r, dn, -wr)
            add_section(r, i, lambda k, wr=wr, l_p=l_p, S_p=S_p, q=q, qh=qh: wr * (
                d[k][l_p][i] - L[i] * ((1.0 - pss) * d[k][S_p][i] + kb * d[k]["Sb2"][i]))
                + q * e_u * d[k]["lam2"][i]
                + qh * cu * ((S[i] if k == "h" else 0.0) - h[i] * d[k]["S"][i]))
            add_section(r, dn, lambda k, wr=wr, l_p=l_p, S_p=S_p, q=q, qh=qh: wr * (
                -d[k][l_p][dn] - L[i] * (pss * d[k][S_p][dn] - kb * d[k]["Sb2"][dn]))
                + q * e_d * d[k]["lam2"][dn]
                + qh * cd * ((S[dn] if k == "h" else 0.0) - h[dn] * d[k]["S"][dn]))
        top, out = low
        oa = np.array([o])
        if top.size:
            add_section(3 * n + top, top, lambda k: L[top] * (d[k]["Sf2"][top] - d[k]["Sc2"][top]))
        if kind == "level":
            e0, by_H, by_b = out
            add(2 * n + oa, oa, 1.0)
            add_section(2 * n + oa, oa, lambda k: d[k]["lc"][oa] - L[o] * d[k]["Sc2"][oa]
                        - (by_H if k == "H" else 0.0) - by_b * d[k]["b"][oa])
        else:
            add(2 * n + oa, n + oa, -1.0)
            add_section(2 * n + oa, oa, lambda k: (d[k]["Sc2"] * L)[oa])

    s._rows_two_system = rows
    s._jacobian_two_system = jac
    return s
