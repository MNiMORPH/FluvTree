"""How converged is the 200-step reference? 0.1 yr in 1000 steps (no Courant evaluation) against
200 steps, max |difference| of the channel bed's change over the nodes reported, for every case
and method of diag_parts.py. Run: python ref_check.py (8 processes)."""
import os, sys, pickle
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
import instrument as I
from diag_parts import CASES, METHODS, OUT, tag
np.set_printoptions(precision=4, suppress=True, linewidth=220)


def job(a):
    c, m = a
    path = os.path.join(OUT, tag(c, m, 1000) + ".pkl")
    if os.path.exists(path):
        return pickle.load(open(path, "rb"))
    try:
        o = I.run(c, m, 1000, with_courant=False); o.pop("s"); o.pop("rec"); o["error"] = None
    except Exception as e:
        o = dict(error=str(e)[:200])
    o.update(name=c, method=m)
    pickle.dump(o, open(path, "wb"))
    return o


if __name__ == "__main__":
    print(__doc__)
    with Pool(8) as p:
        res = p.map(job, [(c, m) for c in CASES for m in METHODS], chunksize=1)
    for o in res:
        r = pickle.load(open(os.path.join(OUT, tag(o["name"], o["method"], 200) + ".pkl"), "rb"))
        if o["error"]:
            print(o["name"], o["method"], "FAILED", o["error"][:80]); continue
        print("%-9s %-6s 1000 steps dz %s  max|200 - 1000| %.4f  flips %d  %.0f s" % (
            o["name"], o["method"], o["dz"], np.max(np.abs(r["dz"] - o["dz"])), I.flips(o["dz"]), o["time"]))
