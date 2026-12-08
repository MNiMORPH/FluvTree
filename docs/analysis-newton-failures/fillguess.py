"""
For the solves that failed with a channel filling inside the part: the fraction of
the part at which the first Newton step (from the start state) brings the pinned
cell's bank height to zero, H0 / (-(p_zf - p_zt)), against the longest part that
converges (experiments.py) and the march's forecast.

    python docs/analysis-newton-failures/fillguess.py OUT_DIR CASE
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


def main():
    out, name = sys.argv[1], sys.argv[2]
    snaps = dict(pickle.load(open(os.path.join(out, name + ".snaps.pkl"), "rb")))
    log = {r["sid"]: r for r in pickle.load(open(os.path.join(out, name + ".log.pkl"), "rb"))}
    for r in pickle.load(open(os.path.join(out, name + ".exp.pkl"), "rb")):
        j = r["pinned"]
        if j is None or not r.get("close_ok"):
            continue
        dt = log[r["sid"]]["dt"]
        s, (zt, zf, h, b) = X.solve(snaps[r["sid"]], dt, max_iter=0)[:2]
        n = s._n
        sc = np.concatenate([np.ones(2 * n), s._depth_scale()]
                            + ([s._sigma_scale()] if s.flow_parts == "two" else []))
        with warnings.catch_warnings(), np.errstate(all="ignore"):
            warnings.simplefilter("ignore")
            res, b0, J = s._reduced(zt, zf, h, b.copy(), (s.z_t, s.z_f, s.b), dt, True)
            p = spsolve((J @ sparse.diags(sc)).tocsc(), -res)
        dH = p[n + j] - p[j]
        H0 = (zf - zt)[j]
        print("%s solve %d node %d: H0 %.4g m, first step dH %.4g m -> fraction %.3g; longest part %.3g;"
              " march forecast %s" % (name, r["sid"], j, H0, dH, H0 / -dH if dH < 0 else np.inf,
                                      r["part_frac"] or np.nan, "%.3g" % r["frac_march_forecast"]
                                      if "frac_march_forecast" in r else "none"))


if __name__ == "__main__":
    main()
