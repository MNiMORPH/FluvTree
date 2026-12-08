"""
Summary of a Newton log written by newtonlog.py.

    python docs/analysis-newton-failures/summarize.py OUT_DIR CASE [--each]

Counts: residual evaluations (each a width solve and a section), in solves that
converged and in those that failed; how each failure ended; the trial outcomes of
its last iteration; and where (block, node) the largest residual sat.
"""
import collections
import os
import pickle
import sys

import numpy as np

YR = 3.15576e7


def main():
    out, name = sys.argv[1], sys.argv[2]
    log = pickle.load(open(os.path.join(out, name + ".log.pkl"), "rb"))
    tot = sum(r["nres"] for r in log)
    bad = [r for r in log if not r["ok"]]
    secs = sum(r["secs"] for r in log)
    print("case %s: %d solves, %d failed; residual evaluations %d, in failed %d (%.0f %%);"
          " time in Newton %.1f s, in failed %.1f s"
          % (name, len(log), len(bad), tot, sum(r["nres"] for r in bad),
             100.0 * sum(r["nres"] for r in bad) / max(tot, 1), secs,
             sum(r["secs"] for r in bad)))
    print("ends:", collections.Counter(r["end"] for r in log))
    print("evaluations per solve: converged mean %.1f, failed mean %.1f" % (
        np.mean([r["nres"] for r in log if r["ok"]] or [0]),
        np.mean([r["nres"] for r in bad] or [0])))
    last = collections.Counter()
    for r in bad:
        if r["iters"]:
            kinds = collections.Counter(t[0] for t in r["iters"][-1]["trials"])
            last[tuple(sorted(kinds.items()))] += 1
    print("last-iteration trials of failed solves:", dict(last))
    wh = collections.Counter(r.get("where_end", ("?", -1)) for r in bad)
    print("largest residual at failure (block, node):", wh.most_common(12))
    if "--each" in sys.argv:
        for r in log:
            ks = [len(it["trials"]) for it in r["iters"]]
            print("#%d dt %.4g yr %s %s iters %d nres %d trials/iter %s norms %s"
                  % (r["sid"], r["dt"] / YR, "OK " if r["ok"] else "FAIL", r["end"],
                     len(r["iters"]), r["nres"], ks,
                     " ".join("%.1e" % x for x in r["norms"][-6:])))
            if not r["ok"] and r["iters"]:
                it = r["iters"][-1]
                print("     last trials:", [(t[0], "%.2g" % t[1]) + tuple(t[3:]) for t in it["trials"][:4]],
                      "...", len(it["trials"]))
                print("     at", r.get("where_end"), {k: (round(v, 4) if isinstance(v, float) else v)
                                                   for k, v in r.get("state_end", {}).items()})


if __name__ == "__main__":
    main()
