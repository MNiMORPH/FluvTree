"""
The end states of reference.py against the shortest steps (K = 64).

    python docs/analysis-newton-failures/reference_compare.py OUT_DIR [REF]

For each case and run, against REF (default K64): the largest |z_t - z_t(REF)| [m] and its node, the
median of |z_t - z_t(K=64)| over the nodes [m], the same largest for z_f [m],
the number of nodes whose z_t differs by more than 0.1 m, the parts taken, and
the wall time [s]. "K1" is the case as run in NOTES.md section 4; "K1_stall"
the same with the stall rule (proposal 1).
"""
import os
import sys

import numpy as np

out = sys.argv[1]
REF = sys.argv[2] if len(sys.argv) > 2 else "K64"
print("columns: run | max|dz_t| [m] at node | median|dz_t| [m] | max|dz_f| [m] | "
      "nodes |dz_t|>0.1 m | parts | wall [s]; differences against %s of the same case" % REF)
for case in ("C", "D", "E"):
    ref_path = os.path.join(out, "%s_%s.npz" % (case, REF))
    if not os.path.exists(ref_path):
        print("%s: no %s run" % (case, REF))
        continue
    ref = np.load(ref_path)
    for run in ("K1", "K1_stall", "K4", "K16", "K64", "K256"):
        p = os.path.join(out, "%s_%s.npz" % (case, run))
        if not os.path.exists(p):
            print("%s %-9s missing" % (case, run))
            continue
        r = np.load(p)
        dz = np.abs(r["z_t"] - ref["z_t"])
        dzf = np.abs(r["z_f"] - ref["z_f"])
        j = int(np.argmax(dz))
        print("%s %-9s %8.4f at %3d | %9.2e | %8.4f | %3d | %5d | %6.1f"
              % (case, run, dz[j], j, np.median(dz), dzf.max(), int((dz > 0.1).sum()),
                 int(r["parts"]), float(r["wall"])))
