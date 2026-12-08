"""
C and D with the relief floor (ref_floor.py) by step length, and against the floor-off
references (docs/analysis-newton-failures/reference_out, reference.py).

    python docs/analysis-time-scales/compare_floor.py OUT_DIR CASE K_REF K [K ...]

Columns, every one defined here (end state of the case):
  dz_t max [m] (node), med   max and median over all nodes of |z_t(K) - z_t(ref)|
  dz_f, db                   the same for z_f and the width b
  parts, failed              parts accepted; Newton solves that did not converge
                             (failed is -1 for the floor-off references: not counted)
  wall [s]                   wall time (three runs at once)
Tables: (1) floor on against floor on at K_REF; (2) floor off against floor off at
K_REF; (3) floor on against floor off, each at the same K (their starts differ: the
floor-on start is built with relief 0.05 m).
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REF = os.path.join(HERE, "..", "analysis-newton-failures", "reference_out")


def load(path):
    f = np.load(path, allow_pickle=True)
    return {k: f[k] for k in ("z_t", "z_f", "b")} | dict(
        parts=int(f["parts"]), failed=int(f["failed"]), wall=float(f["wall"]))


def diff(a, b):
    d = np.abs(a - b)
    k = int(np.argmax(d))
    return "%8.4f (%3d) %8.2e" % (d[k], k, np.median(d))


def table(title, runs, refs):
    print("\n== " + title)
    print("    K   dz_t max (node)   med     dz_f max (node)   med     db max (node)     med"
          "      parts failed   wall")
    for K in sorted(runs):
        r, q = runs[K], refs[K]
        print("%5d  %s  %s  %s  %6d %5d %6.1f" % (K, diff(r["z_t"], q["z_t"]),
              diff(r["z_f"], q["z_f"]), diff(r["b"], q["b"]), r["parts"], r["failed"], r["wall"]))


def main():
    d, case, Kref = sys.argv[1], sys.argv[2], int(sys.argv[3])
    Ks = sorted(set([int(k) for k in sys.argv[4:]] + [Kref]))
    print(__doc__.split("Columns,")[1].strip())
    on = {K: load(os.path.join(d, "%s_floor_s0.05_K%d.npz" % (case, K))) for K in Ks}
    off = {K: load(os.path.join(REF, "%s_K%d.npz" % (case, K))) for K in Ks
           if os.path.exists(os.path.join(REF, "%s_K%d.npz" % (case, K)))}
    table("%s floor on, s = 0.05 m, against floor on at K = %d" % (case, Kref), on,
          {K: on[Kref] for K in on})
    if Kref in off:
        table("%s floor off, against floor off at K = %d" % (case, Kref), off,
              {K: off[Kref] for K in off})
    both = [K for K in on if K in off]
    table("%s floor on against floor off, same K" % case, {K: on[K] for K in both},
          {K: off[K] for K in both})


if __name__ == "__main__":
    main()
