"""Prototype (no change to src): the modal weight's projector at a reach formed from its two ends'
projectors weighted as the harmonic mean of the depth mode's lengths weights them,
    P = a_u P_h(up) + a_d P_h(down),  a_u = lam_d / (lam_u + lam_d), a_d = lam_u / (lam_u + lam_d)
(the shorter length's end dominates; 1/2 each on a uniform reach, the build as it is; 1/2 each where
both lengths are zero), against the build ((P_h(up) + P_h(down)) / 2) and P_h(down) alone. Light Y,
two flows, modal weight, fit 10/3: one 0.1-yr step and 0.1 yr in 200 steps (dz_t 5-9, odd-even
amplitude, alternations as in tests/test_bed_odd_even.py), departure ratios at the end of the one
step; the lone bankfull fill (diag_d_fill.py), 0.2 yr, one step and 200.
Run: python proto_projector.py
"""
import warnings
import numpy as np
import reach
from reach import YR, oe_amp
import beaver_y as Y
from diag_two_march import ratios
warnings.simplefilter("ignore")
np.set_printoptions(precision=4, suppress=True, linewidth=220)


def flips(d):
    df = np.diff(d)
    return int(np.sum((df[:-1] * df[1:] < 0) & (np.abs(df[:-1]) > 1e-3) & (np.abs(df[1:]) > 1e-3)))


def patch(s, kind):
    def w(h, sig, H, b):
        p = s._parts_two(h, sig, np.maximum(H, 0.0), b, s._Qn, s._Bn)
        lam_h, lam_s, P = s._modes_two(p)
        lam_h = lam_h * (10.0 / 3.0) / s._friction_fit
        i, L = s._inn, s._Ldown
        dn = s._down[i]
        psi_h = s._split_pair(lam_h[i], lam_h[dn], L[i])[0]
        psi_s = s._split_pair(lam_s[i], lam_s[dn], L[i])[0]
        if kind == "down":
            Pm = P[dn]
        else:
            tot = lam_h[i] + lam_h[dn]
            z = tot <= 0
            au = np.where(z, 0.5, lam_h[dn] / np.where(z, 1.0, tot))
            Pm = au[:, None, None] * P[i] + (1.0 - au)[:, None, None] * P[dn]
        Psi = ((psi_h + psi_s - 1.0)[:, None, None] * Pm).copy()
        Psi[:, 0, 0] += 1.0 - psi_s
        Psi[:, 1, 1] += 1.0 - psi_s
        return psi_h, psi_s, Psi
    if kind != "built":
        s._modal_weights = w


if __name__ == "__main__":
    print(__doc__)
    for kind in ("built", "harmonic", "down"):
        for N in (1, 200):
            net, s = Y.build("two")
            s._friction_fit, s.depth_weight = 10.0 / 3.0, "modal"
            patch(s, kind)
            z0 = s.z_t.copy()
            try:
                tot = 0
                for _ in range(N):
                    s.evolve(1, 0.1 * YR / N)
                    tot += s.last_substeps
                d = s.z_t - z0
                extra = ("  A_9..6 %s" % ratios(s)) if N == 1 else ""
                print("Y    %-8s N %3d (%3d parts) dz_t 5-9 %s oe %+.4f flips %d%s" % (
                    kind, N, tot, d[5:10], oe_amp(d, np.arange(5, 10)), flips(d[5:10]), extra))
            except Exception as e:
                print("Y    %-8s N %3d FAILED %s" % (kind, N, str(e)[:70]))
    LAST = np.arange(22, 30)
    for kind in ("built", "harmonic"):
        for N in (1, 200):
            net, s = reach.build(n=30, rise=0.3, fit=10.0 / 3.0, flow_parts="two")
            s.depth_weight = "modal"
            patch(s, kind)
            z0 = s.z_t.copy()
            try:
                for _ in range(N):
                    s.evolve(1, 0.2 * YR / N)
                d = s.z_t - z0
                print("fill %-8s N %3d dz_t 22-29 %s oe %+.4f" % (kind, N, d[LAST], oe_amp(d, LAST[:-1])))
            except Exception as e:
                print("fill %-8s N %3d FAILED %s" % (kind, N, str(e)[:70]))
