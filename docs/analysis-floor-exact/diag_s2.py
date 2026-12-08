"""
S_Fr2_to_1.2 on 10-m cells with the corrected length ("exact"): why the floored solve does not
converge. Prints, per length and start, whether the solve converged, the anchor passes, and where the
two starts' answers differ; then n of the floor (``_floor_parts``) at normal depth above and below the
break, and the range of depths where n < mu.
Run: cd tests && PYTHONPATH=../src:. python ../docs/analysis-floor-exact/diag_s2.py [name dx]
"""
import sys, warnings
import numpy as np
warnings.simplefilter("ignore")
import mixed_regime_cases as C

name = sys.argv[1] if len(sys.argv) > 1 else "S_Fr2_to_1.2"
dx = float(sys.argv[2]) if len(sys.argv) > 2 else 10.0
for mode in ("depth", "exact"):
    s, x = C.solver(C.CASES[name], dx)
    s._fit_length, s._energy_floor, s._friction_fit, s._outlet_fit = mode, 0.1, 10.0 / 3.0, True
    start = s.h.copy()
    res = []
    for f in (1.0, 1.3):
        s.h = f * start
        h, ok = s._flow_only(tol=1e-9, max_iter=200)
        res.append((h, ok))
        print("%s start %.1f converged %s, anchor passes %s" % (mode, f, ok, getattr(s, "last_anchor_passes", None)))
    d = np.abs(res[0][0] - res[1][0])
    print("   max |h(1.0) - h(1.3)| %.3e m at x %.0f" % (d.max(), x[np.argmax(d)]))
    H = np.maximum(s.z_f - s.z_t, 0.0)
    s.h = start
    e, f_ = s._floor_parts(start, H, s.b)
    n = e + f_
    for k in (100, x.size - 100):
        print("   x %6.0f  h_n %.4f  dE/dh %.4f  (psi-1/2)Ls %.4f  n %.4f" % (x[k], start[k], e[k], f_[k], n[k]))
    t = s._floor_table(H, s.b, 0.1)
    for k in (100, x.size - 100):
        print("   x %6.0f  edges %s unstable %s" % (x[k], np.round(t["edges"][k], 4), t["unstable"][k]))
