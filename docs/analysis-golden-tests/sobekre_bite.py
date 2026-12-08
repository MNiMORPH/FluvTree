"""Do the SOBEK-RE golden tests fail when the model is changed? The largest
difference from the reference against the tolerance, for: the supply raised by
2 % (bed), and Manning's n raised by 1 % (flow).
Run from the repository root: PYTHONPATH=src python docs/analysis-golden-tests/sobekre_bite.py
(output: sobekre_bite_output.txt)"""
import sys
import numpy as np
sys.path.insert(0, "tests")
import test_golden_sobekre as T
import test_golden_flow as F
R = T._REF
for case in ("case0", "caseA", "caseB"):
    for f in (1.0, 1.02):
        x, beds = T._bed(case, supply_factor=f)
        d = [np.max(np.abs(z - T._at(x, R["bed__%s__x" % case], R["bed__%s__bed" % case][k]))) for k, z in enumerate(beds)]
        print("bed %s supply x %.2f: max |FT - S| %s; tolerance %s -> %s" % (case, f, " ".join("%.4f" % v for v in d), T.TOL_BED[case],
              "passes" if all(v <= t for v, t in zip(d, T.TOL_BED[case])) else "FAILS"))
n0 = F.G["n"]
for case in F.CASES:
    for f in (1.0, 1.01):
        F.G["n"] = n0 * f
        x, w = F._water_surface(case)
        d = np.max(np.abs(w - T._at(x, R["flow__%s__x" % case], R["flow__%s__water" % case])))
        print("flow %s n x %.2f: max |FT - S| %.5f; tolerance %g -> %s" % (case, f, d, T.TOL_FLOW[case], "passes" if d <= T.TOL_FLOW[case] else "FAILS"))
F.G["n"] = n0
