"""
One entry of the Jacobian of `_reduced` at the start of a failed solve, against
one-sided differences over a sweep of steps (noise moves with the step, a wrong
term or a kink does not).

    python docs/analysis-newton-failures/jacprobe.py OUT_DIR CASE SID COLBLOCK COLNODE ROWBLOCK ROWNODE [end]

COLBLOCK in zt, zf, h; ROWBLOCK in R_t, R_f, G, Gf. 'end': at the failed iterate.
"""
import os
import pickle
import sys
import warnings

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np                                             # noqa: E402

import experiments as X                                        # noqa: E402


def main():
    out, name, sid = sys.argv[1], sys.argv[2], int(sys.argv[3])
    cb, cj, rb, rj = sys.argv[4], int(sys.argv[5]), sys.argv[6], int(sys.argv[7])
    snaps = dict(pickle.load(open(os.path.join(out, name + ".snaps.pkl"), "rb")))
    log = {r["sid"]: r for r in pickle.load(open(os.path.join(out, name + ".log.pkl"), "rb"))}
    dt = log[sid]["dt"]
    s, st = X.solve(snaps[sid], dt, max_iter=(50 if "end" in sys.argv else 0))[:2]
    zt, zf, h, b = st
    n = s._n
    old = (s.z_t, s.z_f, s.b)
    c = ["zt", "zf", "h"].index(cb)
    r = ["R_t", "R_f", "G", "Gf"].index(rb) * n + rj
    with warnings.catch_warnings(), np.errstate(all="ignore"):
        warnings.simplefilter("ignore")
        res, b0, J = s._reduced(zt, zf, h, b.copy(), old, dt, True)
        print("analytic J = %.6g   (state: H %.6g, h %.6g, b %.6g at col node; H %.6g at row node)"
              % (J.toarray()[r, c * n + cj], (zf - zt)[cj], h[cj], b0[cj], (zf - zt)[rj]))
        for eps in (1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-9):
            v = []
            for sgn in (1, -1):
                x = [zt.copy(), zf.copy(), h.copy()]
                x[c][cj] += sgn * eps
                rr = s._reduced(x[0], x[1], x[2], b0.copy(), old, dt, False)[0]
                v.append((rr[r] - res[r]) / (sgn * eps))
            print("eps %.0e  forward %.6g  backward %.6g" % (eps, v[0], v[1]))


if __name__ == "__main__":
    main()
