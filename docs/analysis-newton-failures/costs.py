"""
Residual evaluations of each case by cause (newtonlog.py logs, classify.py causes).

    python docs/analysis-newton-failures/costs.py OUT_DIR CASE [CASE ...]

Converged solves are split into 'converged, creeping on H = 0' (more than 20
evaluations, and more than half of the refused trials refused for a held bank
height at one cell) and 'converged'. Failed solves without a snapshot (after the
first 40) are 'failed, not classified'.
"""
import collections
import os
import pickle
import sys


def main():
    out = sys.argv[1]
    for name in sys.argv[2:]:
        log = pickle.load(open(os.path.join(out, name + ".log.pkl"), "rb"))
        cls = {r["sid"]: r["cause"] for r in pickle.load(open(os.path.join(out, name + ".class.pkl"), "rb"))}
        tot = sum(r["nres"] for r in log)
        by = collections.Counter()
        nby = collections.Counter()
        for r in log:
            if r["ok"]:
                neg = collections.Counter()
                for it in r["iters"]:
                    for t in it["trials"]:
                        if t[0] == "neg":
                            for kind, nodes in t[3]:
                                neg[(kind, nodes[0] if nodes else -1)] += 1
                top = neg.most_common(1)
                creep = r["nres"] > 20 and top and top[0][0][0] == "H" and top[0][1] > 0.5 * sum(neg.values())
                key = "converged, creeping on H = 0" if creep else "converged"
            else:
                key = "failed: " + cls.get(r["sid"], "not classified")
            by[key] += r["nres"]
            nby[key] += 1
        print("case %s: %d evaluations" % (name, tot))
        for k, v in sorted(by.items(), key=lambda kv: -kv[1]):
            print("  %-34s %3d solves %6d evaluations (%4.1f %%)" % (k, nby[k], v, 100.0 * v / tot))


if __name__ == "__main__":
    main()
