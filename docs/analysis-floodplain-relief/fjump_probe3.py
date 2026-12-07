"""F_jump, nodes 10 m apart, floor 0.1 and fitted weight: the solve with up to 200 anchor
passes (``_floor_anchor_passes``; 50 in the solver), and the profile it ends on against the
first pass's and the reference's (the divided section with relief), at reliefs given.
Run from the worktree root."""
import os
import sys
import warnings

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import relief_cases as R                                    # noqa: E402

case = R.M.CASES["F_jump"]
for rel in [float(v) for v in sys.argv[1].split(",")]:
    ref = R.M.reference(case, 2.0, R.relief_section("plain", rel))
    s, x = R.solver(case, 10.0, "plain", rel)
    hr = ref["h"][np.searchsorted(ref["x"], x)]
    s._energy_floor, s._friction_fit, s._outlet_fit = 0.1, 10.0 / 3.0, True
    s._floor_anchor_passes = 1
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        h1, ok1 = s._flow_only(tol=1e-9, max_iter=200)
        s._floor_anchor_passes = 200
        h, ok = s._flow_only(tol=1e-9, max_iter=200)
    H = s.z_f - s.z_t
    print("relief %.2f: converged %s after %d passes; reference jump at %s m; critical depth at the head %.4f m"
          % (rel, ok, s.last_anchor_passes, ref["jumps"], ref["hc"][0]))
    for xx in (0, 2000, 5000, 8000, 9500, 9900, 9980, 10000, 10100, 15000, 19990):
        j = int(np.argmin(np.abs(x - xx)))
        print("   x %6.0f m: first pass %.4f, last %.4f, reference %.4f m (bank %.2f m)" % (x[j], h1[j], h[j], hr[j], H[j]))
