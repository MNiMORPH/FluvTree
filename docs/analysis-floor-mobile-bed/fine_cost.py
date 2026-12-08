"""
A1 on fine nodes where the floor acts: steep_cases.py's cobble reach with its
width on its law (dyn-up-inc of critical_runs.py: S 0.04, Froude 1.37,
supply 0.8), 10-m nodes over LEN m, one step of 1 yr, under "none" and "both";
counted as cost.py counts (its `measure`).
Columns as cost.py's.
Run: PYTHONPATH=src:tests:docs/analysis-floor-mobile-bed python docs/analysis-floor-mobile-bed/fine_cost.py [LEN]
"""
import sys
import cost
import steep_cases as SC
from test_dynamic_against_base import YR

L = float(sys.argv[1]) if len(sys.argv) > 1 else 2000.0
print(__doc__)
print("LEN %g m" % L)
for o in ("none", "both"):
    m = cost.measure(lambda: SC.make("dynamic", "uniform", 10.0, L, supply=0.8, **cost.OPTS[o])[0], 1, YR)
    c = m["cnt"]
    print("%-5s wall %8.2f table %8.2f share %.3f builds %d calls %d newton %d sys %d jac %d parts %d done %d/%d %s"
          % (o, m["wall"], c["t"], c["t"] / m["wall"], c["builds"], c["calls"], c["newton"], c["sys"], c["jac"],
             m["parts"], m["done"], m["nt"], m["err"]), flush=True)
