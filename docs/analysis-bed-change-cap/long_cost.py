"""Step 3b: a long run's cost with the cap on. Two whole runs of the long tier
(tests/test_dynamic_runs.py), cap off and on (form "depth"; caps 0.1 and 0.05; max_parts None):
- sand: the sand river at twice its supply, 20 steps of 1 yr (the long test runs 40; every step there
  is one part with the cap off);
- gravel: the filling gravel river (Xi = 0.01, banks of widening time 0.07 yr, the tapered law,
  supply twice its initial load), 12 steps of 1 yr (the long test's whole run).
Per run: parts summed over the steps, parts taken again (cuts), wall time, and the head's
valley-mean rise and max |difference of z_t| from the cap-off run (what the cap changes).
Run: python long_cost.py [sand|gravel] [cap ...]   (one process each; run several at once)
"""
import os, sys, time, pickle, warnings
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "src"))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tests"))
import numpy as np
warnings.simplefilter("ignore")
import test_dynamic_runs as D
YR = 3.15576e7


def run(which, cap):
    if which == "sand":
        s, steps = D._sand_river(2.0), 20
    else:
        s, steps = D._filling_river()[0], 12
    s._bed_cap = cap
    s.max_parts = None
    m0 = D._valley_mean(s).copy()
    parts = cuts = 0
    t0 = time.time()
    per = []
    for _ in range(steps):
        s.evolve(1, YR)
        parts += s.last_substeps
        cuts += s.last_bed_cuts
        per.append(s.last_substeps)
    return dict(parts=parts, cuts=cuts, per=per, time=time.time() - t0,
                rise=float(D._valley_mean(s)[0] - m0[0]), zt=s.z_t.copy(), closed=int(s._closed.sum()))


if __name__ == "__main__":
    which = sys.argv[1]
    for a in sys.argv[2:]:
        cap = None if a == "off" else float(a)
        o = run(which, cap)
        pickle.dump(o, open(os.path.join(HERE, "results", "long_%s_%s.pkl" % (which, a)), "wb"))
        print("%s cap %s: parts %d (per step %s), cuts %d, %.1f s, head valley-mean rise %.4f m, "
              "cells with no channel %d" % (which, a, o["parts"], o["per"], o["cuts"], o["time"],
                                            o["rise"], o["closed"]), flush=True)
