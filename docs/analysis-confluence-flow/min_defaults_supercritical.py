"""
Minimal reproduction 4: under the solver's defaults (no floor, friction weight
1/2, _outlet_fit False) a supercritical reach is not solved; is it the
junction or the reach?

Case: sub + sup into sub, 1:1 (tributary 2 at Froude 1.3 drops into a trunk at
Froude 0.5; the reference has a jump 6 m above the junction), defaults, nodes
1,000, 100 and 10 m apart. Against it, the single reach with the same bed as
tributary 2 + trunk (Froude 1.3 for 10 km, then 0.5; tests/mixed_regime_cases
solver and reference). Columns: dx; network: converged A, B and tributary 2's
largest relative depth error over its far nodes (> 500 m from junction and
jumps); single reach: converged and largest relative error over x < 9,500 m.

Run: PYTHONPATH=src:tests python docs/analysis-confluence-flow/min_defaults_supercritical.py
"""
import os
import sys
import warnings

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import confluence_cases as N            # noqa: E402
import mixed_regime_cases as C          # noqa: E402

print(__doc__)
print("Provenance:", N.provenance())
nc = N.NetCase("sub", "sup", "sub", "1:1")
case = C.Case("sup_then_sub", "", ((0.0, nc.tribs[1].Sa), (N.XJ, nc.trunk.Sa)), b=100.0, Q=100.0)
rs = C.reference(case)
for dx in (1000.0, 100.0, 10.0):
    rows, (ha, hb, xs, s) = N.score(nc, dx, N.OPTIONS["defaults"])
    s1, x1 = C.solver(case, dx)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        h1, ok1 = s1._flow_only(tol=1e-9, max_iter=200)
    up = x1 < N.XJ - 500.0
    r1 = rs["h"][np.searchsorted(rs["x"], x1 - 1e-6)]
    e1 = np.max(np.abs(h1[up] - r1[up]) / r1[up])
    print("dx %5g  network: converged %s %s, tributary 2 far error %.4f | single reach: converged %s, "
          "error above 9,500 m %.4f" % (dx, rows[1]["okA"], rows[1]["okB"], rows[1]["err_far"], ok1, e1))
