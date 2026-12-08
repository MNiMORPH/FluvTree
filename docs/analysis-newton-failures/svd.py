"""
Condition of Newton's matrix (the Jacobian in the solver's own columns: z_t, z_f,
eta, s) at the last iterate of each failed snapshot, and the unknowns that make up
its smallest singular vector.

    python docs/analysis-newton-failures/svd.py OUT_DIR CASE
"""
import os
import pickle
import sys
import warnings

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np                                             # noqa: E402
from scipy import sparse                                       # noqa: E402

import experiments as X                                        # noqa: E402

COL = ("zt", "zf", "h", "sig")


def main():
    out, name = sys.argv[1], sys.argv[2]
    snaps = pickle.load(open(os.path.join(out, name + ".snaps.pkl"), "rb"))
    log = {r["sid"]: r for r in pickle.load(open(os.path.join(out, name + ".log.pkl"), "rb"))}
    for sid, snap in snaps:
        dt = log[sid]["dt"]
        s, (zt, zf, h, b) = X.solve(snap, dt)[:2]
        n = s._n
        sc = np.concatenate([np.ones(2 * n), s._depth_scale()]
                            + ([s._sigma_scale()] if s.flow_parts == "two" else []))
        with warnings.catch_warnings(), np.errstate(all="ignore"):
            warnings.simplefilter("ignore")
            res, b0, J = s._reduced(zt, zf, h, b.copy(), (s.z_t, s.z_f, s.b), dt, True)
        S, Vt = np.linalg.svd((J @ sparse.diags(sc)).toarray())[1:]
        v = Vt[-1]
        top = np.argsort(np.abs(v))[::-1][:2]
        y = h - (zf - zt)
        extra = ""
        if s.flow_parts == "two":
            j = top[0] % n
            extra = " | y there %.4f, sigma %.3g" % (y[j], s._sig_now[j])
        print("%s %d: cond %.3g, smallest singular vector %s%s" % (
            name, sid, S[0] / S[-1], [(COL[c // n], int(c % n), round(float(v[c]), 3)) for c in top], extra),
            flush=True)


if __name__ == "__main__":
    main()
