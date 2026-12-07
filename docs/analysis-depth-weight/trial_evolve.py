"""
A TRIAL of the lagged depth and split weights in evolve (flow_parts="two"), without touching src: the
instance's `_rows_two_system` and `_jacobian_two_system` are replaced by rows whose friction term of each
reach is, in slope space (S = (S_c, S_f)),

    Psi S(up) + (I - Psi) S(down),   Psi = (1 - psi_s) I + (psi_h + psi_s - 1) P_h ,

with Psi formed ONCE per Newton solve (per part of a step) from the state at its start (the accepted
state: h and sigma of the last part, the bed and widths as they stand), and held: a constant matrix per
reach, so the Jacobian has no terms through the weights. The weights are those of trial_modal.py
(`weights`): "modal", "sbar", "sbar.K", "sbar.div"; or "half" (Psi = I / 2: the build's rows, a check).
The heads' and the outlet's rows are the build's.
"""
import numpy as np
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as E
import trial_modal as TM


def psi_matrix(s):
    """Psi of every reach (by the solver's inner nodes) from the state at hand (s.h, sigma kept)."""
    n = s._n
    i = s._inn
    if s.trial == "half":
        Psi = np.zeros((i.size, 2, 2))
        Psi[:, 0, 0] = Psi[:, 1, 1] = 0.5
        return Psi
    H = s.z_f - s.z_t
    Hp = np.maximum(H, 0.0)
    h = s.h.copy()
    sig = s._sigma_start(h)
    p = s._parts_two(h, sig, Hp, s.b, s._Qn, s._Bn)
    ph, ps, Pr = TM.weights(s, s.trial, h, sig, Hp, s.b, s._Qn, s._Bn, p)
    kb = ph + ps - 1.0
    Psi = kb[:, None, None] * Pr
    Psi[:, 0, 0] += 1.0 - ps
    Psi[:, 1, 1] += 1.0 - ps
    return Psi


def attach_evolve(s, trial):
    s.trial = trial
    rows0 = E._rows_two_system.__get__(s)
    newton0 = E._newton.__get__(s)

    def newton(dt, tol, max_iter):
        s._Psi = psi_matrix(s)                 # lagged: from the state at the start of the part
        return newton0(dt, tol, max_iter)

    def rows(zt, H, b, sec, kind):
        Gc, Gf, low = rows0(zt, H, b, sec, kind)
        n = s._n
        i, L = s._inn, s._Ldown
        dn = s._down[i]
        Psi = s._Psi
        lc, lf = zt + sec["lc"], zt + sec["lf"]
        Su = np.stack([sec["Sc2"][i], sec["Sf2"][i]], axis=1)
        Sd = np.stack([sec["Sc2"][dn], sec["Sf2"][dn]], axis=1)
        fr = np.einsum("kab,kb->ka", Psi, Su) + Sd - np.einsum("kab,kb->ka", Psi, Sd)
        Q = s._Qn
        dry = Q == 0
        top = low[0]
        Gc_new = Gc.copy()
        Gc_new[i] = lc[i] - lc[dn] - L[i] * fr[:, 0]
        Gf_new = np.zeros(n)
        w = s._q_share[i]
        np.add.at(Gf_new, dn, w * (lf[i] - lf[dn] - L[i] * fr[:, 1]))
        keep_f = np.zeros(n, bool)
        keep_f[top] = True
        Gc = np.where(dry, Gc, Gc_new)
        Gf = np.where(dry | keep_f, Gf, Gf_new)
        return Gc, Gf, low

    def jac(add, add_section, sec, d, kind, low):
        n, o = s._n, s._out
        i, L = s._inn, s._Ldown
        dn = s._down[i]
        w = s._q_share[i]
        P = s._Psi
        cc, cf, fc, ff = P[:, 0, 0], P[:, 0, 1], P[:, 1, 0], P[:, 1, 1]
        top, out = low
        oa = np.array([o])
        add(2 * n + i, i, 1.0)
        add(2 * n + i, dn, -1.0)
        add_section(2 * n + i, i, lambda k: d[k]["lc"][i] - L[i] * (cc * d[k]["Sc2"][i] + cf * d[k]["Sf2"][i]))
        add_section(2 * n + i, dn, lambda k: -d[k]["lc"][dn] - L[i] * ((1.0 - cc) * d[k]["Sc2"][dn]
                                                                       - cf * d[k]["Sf2"][dn]))
        add(3 * n + dn, i, w)
        add(3 * n + dn, dn, -w)
        add_section(3 * n + dn, i, lambda k: w * (d[k]["lf"][i] - L[i] * (fc * d[k]["Sc2"][i]
                                                                          + ff * d[k]["Sf2"][i])))
        add_section(3 * n + dn, dn, lambda k: w * (-d[k]["lf"][dn] - L[i] * (-fc * d[k]["Sc2"][dn]
                                                                             + (1.0 - ff) * d[k]["Sf2"][dn])))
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

    s._newton = newton
    s._rows_two_system = rows
    s._jacobian_two_system = jac
    return s
