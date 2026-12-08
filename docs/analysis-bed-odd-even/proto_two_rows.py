"""Round 4 prototype (no change to src): the two-flow analog of `_fit_length = "section"`. Each
reach's friction weights taken row by row from the rows' own decay at sigma held, no projector:
    Psi = diag(psi_c, 1 - psi_s),
psi_c = psi of the harmonic pair of the channel row's own lengths lam_c = max(dl_c/dh, 0) /
(-dS_c/dh) (times (10/3)/kappa, as the modal length), psi_s the split's as built. In bank
(P_h = [[1, 0], [0, 0]], lam_c = lam_h there) this is the modal weight as built; over the banks
the channel row's weight goes to 1 where dl_c/dh <= 0 at sigma held.
Measured: departure ratios at the as-built one-step end state (diag_two_march.ratios); the light Y
one 0.1-yr step and 200 steps; the 5- and 8-node bankfull fills at +0.1 and +0.3 m, one step and
200; flips and max |one step - 200 steps|; divided "section" alongside (diag_bank_cut_output.txt
holds its rows: refs and one steps).
Run: python proto_two_rows.py
"""
import time, warnings
import numpy as np
import reach
from reach import YR
import beaver_y as Y
from proto_projector import flips
from diag_two_march import ratios
warnings.simplefilter("ignore")
np.set_printoptions(precision=4, suppress=True, linewidth=220)


def patch(s):
    def w(h, sig, H, b):
        p = s._parts_two(h, sig, np.maximum(H, 0.0), b, s._Qn, s._Bn)
        lam_h, lam_s, P = s._modes_two(p)
        sc = -p["dSc_dh"]
        with np.errstate(divide="ignore", invalid="ignore"):
            lam_c = np.where(sc > 0, np.maximum(p["dlc_dh"], 0.0) / np.where(sc > 0, sc, 1.0), 0.0)
        lam_c = lam_c * (10.0 / 3.0) / s._friction_fit
        i, L = s._inn, s._Ldown
        dn = s._down[i]
        psi_c = s._split_pair(lam_c[i], lam_c[dn], L[i])[0]
        psi_s = s._split_pair(lam_s[i], lam_s[dn], L[i])[0]
        Psi = np.zeros((i.size, 2, 2))
        Psi[:, 0, 0] = psi_c
        Psi[:, 1, 1] = 1.0 - psi_s
        return psi_c, psi_s, Psi
    s._modal_weights = w


def build(case):
    if case == "Y":
        net, s = Y.build("two")
        s._friction_fit = 10.0 / 3.0
        k = np.arange(5, 10)
    else:
        n, rise = case
        net, s = reach.build(n=n, rise=rise, fit=10.0 / 3.0, flow_parts="two")
        k = np.arange(n)
    s.depth_weight = "modal"
    return s, k


if __name__ == "__main__":
    print(__doc__)
    net, s = Y.build("two")
    s._friction_fit, s.depth_weight = 10.0 / 3.0, "modal"
    s.evolve(1, 0.1 * YR)
    print("as-built end state, A_9..6 as built %s" % ratios(s))
    patch(s)
    print("                    A_9..6 rows    %s" % ratios(s))
    for case in ("Y", (5, 0.1), (5, 0.3), (8, 0.1), (8, 0.3)):
        out = {}
        for N in (200, 1):
            s, k = build(case)
            patch(s)
            z0 = s.z_t.copy()
            t0, P = time.time(), 0
            try:
                for _ in range(N):
                    s.evolve(1, 0.1 * YR / N)
                    P += s.last_substeps
                out[N] = (s.z_t - z0)[k]
                print("%-9s rows N %3d (%3d parts, %5.1f s) dz %s flips %d%s" % (
                    case, N, P, time.time() - t0, out[N], flips(out[N]),
                    ("  max |1 - 200| %.4f" % np.max(np.abs(out[1] - out[200]))) if N == 1 and 200 in out else ""))
            except Exception as e:
                print("%-9s rows N %3d FAILED %s" % (case, N, str(e)[:70]))
