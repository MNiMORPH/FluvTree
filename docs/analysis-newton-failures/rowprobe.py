"""
Which column of a row is wrong (or kinked) at a failed solve's last iterate:
for the row where the linear model along Newton's step fails first (as in
classify.py, or given), every column of that row (all nodes): J[i, c] against one-sided differences of r_i
in the direction p takes column c (steps 1e-9 and 1e-6 of |p_c|); printed: the
nearby columns, and every column where the two differ.

    python docs/analysis-newton-failures/rowprobe.py OUT_DIR CASE SID ROWBLOCK ROWNODE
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
COL = ("zt", "zf", "h", "sig")


def main():
    out, name, sid = sys.argv[1], sys.argv[2], int(sys.argv[3])
    rb, rj = sys.argv[4], int(sys.argv[5])
    snaps = dict(pickle.load(open(os.path.join(out, name + ".snaps.pkl"), "rb")))
    log = {r["sid"]: r for r in pickle.load(open(os.path.join(out, name + ".log.pkl"), "rb"))}
    dt = log[sid]["dt"]
    s, (zt, zf, h, b) = X.solve(snaps[sid], dt)[:2]
    n = s._n
    old = (s.z_t, s.z_f, s.b)
    two = s.flow_parts == "two"
    h_ref = s._depth_scale()
    i = BLK.index(rb) * n + rj
    with warnings.catch_warnings(), np.errstate(all="ignore"):
        warnings.simplefilter("ignore")
        if two:
            s_ref = s._sigma_scale()
            sig = s._sig_now.copy()
            scale = np.concatenate([np.ones(2 * n), h_ref, s_ref])
        else:
            scale = np.concatenate([np.ones(2 * n), h_ref])
        res, b0, J = s._reduced(zt, zf, h, b.copy(), old, dt, True)
        p = spsolve((J @ sparse.diags(scale)).tocsc(), -res) * scale   # in z_t, z_f, h, sigma
        Jr = J.getrow(i).toarray().ravel()
        print("row %s %d: r %.6g, J p %.6g (= -r if solved); y at nodes %d..%d: %s" % (
            rb, rj, res[i], Jr @ p, rj - 1, rj + 1,
            np.round((h - (zf - zt))[max(rj - 1, 0):rj + 2], 5).tolist()))
        if two:
            print("sigma at those nodes:", sig[max(rj - 1, 0):rj + 2])

        def r_at(c, delta):
            blk, j = divmod(c, n)
            x = [zt.copy(), zf.copy(), h.copy()]
            if blk < 3:
                x[blk][j] += delta
                r = s._reduced(x[0], x[1], x[2], b0.copy(), old, dt, False)[0]
            else:
                s._sig_now = sig.copy()
                s._sig_now[j] += delta
                r = s._reduced(zt, zf, h, b0.copy(), old, dt, False)[0]
                s._sig_now = sig
            return r[i]

        tot_fd = 0.0
        for c in range(Jr.size):
            blk, j = divmod(c, n)
            base = max(abs(p[c]), 1e-12)
            dlt = 1e-9 * base * np.sign(p[c] if p[c] != 0 else 1.0)
            fw = (r_at(c, dlt) - res[i]) / dlt
            tot_fd += fw * p[c]
            bad = abs(fw - Jr[c]) > 1e-3 * max(abs(fw), abs(Jr[c])) and abs((fw - Jr[c]) * p[c]) > 1e-3 * abs(res[i])
            if bad or (abs(j - rj) <= 1 and Jr[c] != 0):
                dl6 = 1e-6 * base * np.sign(p[c] if p[c] != 0 else 1.0)
                print("  col %s %d: J %.6g, p %.3g, J p %.3g | one-sided along p: 1e-9 %.6g, 1e-6 %.6g%s" % (
                    COL[blk], j, Jr[c], p[c], Jr[c] * p[c], fw, (r_at(c, dl6) - res[i]) / dl6,
                    "   <-- differs" if bad else ""))
        print("sum over columns of (one-sided difference) * p = %.6g; J p = %.6g; -r = %.6g" % (
            tot_fd, Jr @ p, -res[i]))

if __name__ == "__main__":
    main()
