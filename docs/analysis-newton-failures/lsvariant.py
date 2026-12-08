"""
Each failed snapshot solved again with a trial line search (newtonlog.py,
NL_MERIT = l2 or nm) and, separately, with 200 iterations of it.

    NL_MERIT=l2 python docs/analysis-newton-failures/lsvariant.py OUT_DIR CASE
"""
import copy
import os
import pickle
import sys
import warnings

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import newtonlog as NL                                         # noqa: E402


def main():
    out, name = sys.argv[1], sys.argv[2]
    snaps = pickle.load(open(os.path.join(out, name + ".snaps.pkl"), "rb"))
    log = {r["sid"]: r for r in pickle.load(open(os.path.join(out, name + ".log.pkl"), "rb"))}
    NL.SNAP_MAX = 0
    ok = 0
    for sid, snap in snaps:
        s = copy.deepcopy(snap)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            r = NL.logging_newton(s, log[sid]["dt"], 1e-6, 50)
        rec = NL.LOG[-1]
        ok += int(r[4])
        print("%s %s solve %d: %s after %d iterations, %d evaluations (logged: %d), max|res| %.3g" % (
            NL.MERIT, name, sid, "CONVERGED" if r[4] else "fails", len(rec["iters"]), rec["nres"],
            log[sid]["nres"], rec["norm"]), flush=True)
    print("%s %s: %d of %d failed solves converge" % (NL.MERIT, name, ok, len(snaps)))


if __name__ == "__main__":
    main()
