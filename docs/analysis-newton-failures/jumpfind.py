"""
Find a jump in the rows along Newton's direction at a failed solve's last iterate
and say what jumps with it.

    python docs/analysis-newton-failures/jumpfind.py OUT_DIR CASE SID K_LO K_HI ROWBLOCK ROWNODE

Between d = 2^-K_HI and 2^-K_LO along the Newton step, on a grid of 120 and then
by bisection, the place where row (ROWBLOCK, ROWNODE) changes most, then print, at the two sides of it,
the state (h, H, y = h - H, b with the width solved) at nearby nodes and every
array of `_section` that changes there by more than 1e-6 of itself.
"""
import os
import pickle
import sys
import warnings

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np                                             # noqa: E402
from scipy import sparse                                       # noqa: E402
from scipy.sparse.linalg import spsolve                        # noqa: E402

import experiments as X                                        # noqa: E402

BLK = ("R_t", "R_f", "G", "Gf")


def main():
    out, name, sid = sys.argv[1], sys.argv[2], int(sys.argv[3])
    klo, khi, rb, rj = int(sys.argv[4]), int(sys.argv[5]), sys.argv[6], int(sys.argv[7])
    snaps = dict(pickle.load(open(os.path.join(out, name + ".snaps.pkl"), "rb")))
    log = {r["sid"]: r for r in pickle.load(open(os.path.join(out, name + ".log.pkl"), "rb"))}
    dt = log[sid]["dt"]
    s, (zt, zf, h, b) = X.solve(snaps[sid], dt)[:2]
    n = s._n
    old = (s.z_t, s.z_f, s.b)
    two = s.flow_parts == "two"
    h_ref = s._depth_scale()
    row = BLK.index(rb) * n + rj
    with warnings.catch_warnings(), np.errstate(all="ignore"):
        warnings.simplefilter("ignore")
        if two:
            s_ref = s._sigma_scale()
            sig = s._sig_now.copy()
            columns = sparse.diags(np.concatenate([np.ones(2 * n), h_ref, s_ref]))
        else:
            columns = sparse.diags(np.concatenate([np.ones(2 * n), h_ref]))
        res, b0, J = s._reduced(zt, zf, h, b.copy(), old, dt, True)
        p = spsolve((J @ columns).tocsc(), -res)

        def at(d):
            zt2, zf2, h2 = zt + d * p[:n], zf + d * p[n:2 * n], h + d * h_ref * p[2 * n:3 * n]
            if two:
                s._sig_now = sig + d * s_ref * p[3 * n:]
            r, b2, _ = s._reduced(zt2, zf2, h2, b0.copy(), old, dt, False)
            sec = s._section(h2, zf2 - zt2, b2)
            return r, (zt2, zf2, h2, b2), sec

        grid = np.geomspace(2.0 ** -khi, 2.0 ** -klo, 120)
        vals = np.array([at(d)[0][row] for d in grid])
        i = int(np.argmax(np.abs(np.diff(vals))))
        lo, hi = grid[i], grid[i + 1]
        rlo, rhi = vals[i], vals[i + 1]
        for _ in range(60):                # the half that holds the larger change
            mid = 0.5 * (lo + hi)
            if not lo < mid < hi:
                break
            rm = at(mid)[0][row]
            if abs(rm - rlo) > abs(rhi - rm):
                hi, rhi = mid, rm
            else:
                lo, rlo = mid, rm
        A, B_ = at(lo), at(hi)
        print("jump at d = %.15g: row %s %d from %.9g to %.9g (step in d %.2g)"
              % (lo, rb, rj, A[0][row], B_[0][row], hi - lo))
        print("rows that jump by > 1e-6:", [(BLK[i // n], i % n, "%.3g" % (B_[0][i] - A[0][i]))
                                            for i in np.flatnonzero(np.abs(B_[0] - A[0]) > 1e-6)][:12])
        nodes = range(max(rj - 2, 0), min(rj + 3, n))
        for lab, (r, (zt2, zf2, h2, b2), sec) in (("before", A), ("after", B_)):
            H2 = zf2 - zt2
            print(lab, " ".join("node %d: h %.9g H %.9g y %.3g b %.9g closed %s |" % (
                j, h2[j], H2[j], h2[j] - H2[j], b2[j], s._closed_fixed[j]) for j in nodes))
        for k in A[2]:
            a, c = np.asarray(A[2][k], float), np.asarray(B_[2][k], float)
            if a.shape != c.shape or a.ndim == 0:
                continue
            diff = np.abs(c - a) > 1e-6 * (np.abs(a) + 1e-12)
            if diff.any():
                js = np.flatnonzero(diff)[:6]
                print("  %-12s" % k, [(int(j), "%.6g -> %.6g" % (a[j], c[j])) for j in js])


if __name__ == "__main__":
    main()
