"""F_jump (banks 0.3 m; in-bank Froude 1.5 then 0.45 from 10 km), nodes 10 m apart,
the divided channel with the floor 0.1 and the fitted weight: which reliefs converge,
in how many iterations, and, where not, the residual's history and where it sits.
Run from the worktree root."""
import os
import sys
import warnings

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import relief_cases as R                                    # noqa: E402

M = R.M
case = M.CASES["F_jump"]
for rel in [float(v) for v in sys.argv[1].split(",")]:
    for max_iter in (200, 1000):
        s, x = R.solver(case, 10.0, "plain", rel)
        log = []
        orig = s._flow_only

        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            s._energy_floor, s._friction_fit, s._outlet_fit = 0.1, 10.0 / 3.0, True
            h, ok = s._flow_only(tol=1e-9, max_iter=max_iter)
        H = s.z_f - s.z_t
        print("relief %.3f max_iter %4d: converged %s; h at 9,990 to 10,050 m: %s; banks %.2f m"
              % (rel, max_iter, ok, np.round(h[(x >= 9990) & (x <= 10050)], 4), H[0]), flush=True)
