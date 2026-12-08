"""Rerun of the F_jump relief probe (fjump_probe.py: banks 0.3 m; in-bank Froude 1.5 then 0.45 from 10 km;
10-m nodes; divided channel, floor 0.1, fitted weight 10/3) with today's code, where the floor was derived
again for the corrected length and the anchor below the lowest range now stands at that range's top
(docs/analysis-floor-exact/NOTES.md). Lengths "exact" (default) and "section". Printed: whether the floor's
anchor passes converge, and the upper reach's depth at x = 5,000 m against the reference's supercritical
0.2953 m (critical depth there 0.3812 m; the wrong, subcritical branch was 0.4089 m at relief 0.3 m).
Run from the worktree root."""
import os, sys, time, warnings
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import relief_cases as R
print(__doc__)
case = R.M.CASES["F_jump"]
for length in ("exact", "section"):
    for rel in (0.0, 0.1, 0.2, 0.25, 0.3):
        s, x = R.solver(case, 10.0, "plain", rel)
        s._fit_length = length
        t0 = time.time()
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            s._energy_floor, s._friction_fit, s._outlet_fit = 0.1, 10.0 / 3.0, True
            try:
                h, ok = s._flow_only(tol=1e-9, max_iter=200)
                msg = "converged %s; h at 5,000 m %.4f m" % (ok, h[np.argmin(abs(x - 5000.0))])
            except Exception as e:
                msg = "FAILED %s: %s" % (type(e).__name__, str(e)[:80])
        print("%-8s relief %.2f m: %s (%.0f s)" % (length, rel, msg, time.time() - t0), flush=True)
