"""
Failure mode (d) away from base level: a change of bed slope at 10 km whose
profile passes through the stable middle band, with normal flow at base level.
Section: b 100 m, H 1.2 hc = 0.5607 m, B 5000 m, Q 100 m3/s (hc 0.4672 m); bands
with raw n < 0.1 on 10-m nodes 0.2385-0.4750 and 0.5609-0.6136 m (middle_band.py).
Slopes: in-bank Froude a above 10 km, c below; in-bank normal depths 0.5418 (0.8),
0.5204 (0.85), 0.5012 (0.9) m, all in the middle band.
Reference: gvf_check.ref_profile from the normal depth of the last reach (the
standard step on 1-m nodes without a critical-depth clamp; not an outside model).
Solver: start 1 and start 2 (1.3 times), floor+fit and fit, as flow_cases.py.
Columns: setting, conv (start 1, start 2), |h1 - h2| max [m], largest relative error
against the reference over all nodes and more than 500 m from the break, and the
largest |h_floor+fit - h_fit| [m].
"""
import os, sys, warnings
import numpy as np
from scipy.optimize import brentq
sys.path.insert(0, os.path.dirname(__file__))
import mixed_regime_cases as C
from gvf_check import ref_profile, sec

hc = ((C.Q0 / C.B0) ** 2 / C.G) ** (1.0 / 3.0)
print(__doc__)
for a, c in ((0.9, 0.8), (0.8, 0.9), (0.9, 0.85), (0.85, 0.9)):
    slope = ((0.0, C.slope_for_froude(a)), (10000.0, C.slope_for_froude(c)))
    case = C.Case("B_%g_%g" % (a, c), "", slope, H=1.2 * hc, B=5000.0)
    hn = brentq(lambda h: sec.S(h, 1.2 * hc, 100.0, 5000.0, 100.0) - C.slope_for_froude(c), 0.05, 5.0, xtol=1e-14)
    refc = C.Case("r", "", slope, H=1.2 * hc, B=5000.0, level=hn)
    xr, hr, ok = ref_profile(refc, 1.0)
    for dx in (10.0, 30.0, 100.0):
        s, x = C.solver(case, dx)
        ref = hr[np.searchsorted(xr, x)]
        far = np.abs(x - 10000.0) > 500.0
        got = {}
        line = []
        for lab, floor in (("floor+fit", 0.1), ("fit", None)):
            out = []
            for f in (1.0, 1.3):
                s, x = C.solver(case, dx)
                s._energy_floor, s._friction_fit, s._outlet_fit = floor, 10.0 / 3.0, True
                s.h = f * s.h
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    out.append(s._flow_only(tol=1e-9, max_iter=200))
            got[lab] = out[0][0]
            e = np.abs(out[0][0] - ref) / ref
            line.append("  %-9s conv %s%s  a-b %.1e  max %.4f  far %.4f"
                        % (lab, "y" if out[0][1] else "N", "y" if out[1][1] else "N",
                           np.max(np.abs(out[0][0] - out[1][0])), e.max(), e[far].max()))
        print("\nFroude %g then %g, dx %g: reference %.4f to %.4f m, dE/dh > 0 throughout %s"
              % (a, c, dx, ref.min(), ref.max(), bool(ok)))
        print("\n".join(line))
        print("  largest |h_floor+fit - h_fit| %.4f m" % np.max(np.abs(got["floor+fit"] - got["fit"])))
