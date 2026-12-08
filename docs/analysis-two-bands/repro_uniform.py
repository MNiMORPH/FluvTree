"""
Minimal reproduction of failure modes (a) and (c): the floor leaves the lower
band untreated and the flow solve fails there.

Case (as tests/mixed_regime_cases.py builds cases): 20-km reach, uniform bed slope
of in-bank Froude 1.3 (C.slope_for_froude(1.3)), b 100 m, Q 100 m3/s (hc 0.4672 m),
banks H = 1.5 hc = 0.7008 m, valley B = 2000 m (B/b 20), normal flow at base
level; nodes 10 m apart. Control: the same with banks 30 m deep (the suite's
U_Fr1.3). Settings: `_energy_floor = 0.1`, `_friction_fit = 10/3`,
`_outlet_fit = True`, `_flow_only(tol=1e-9, max_iter=200)` from the solver's
starting depths (start 1, here the normal depth) and 1.3 times them (start 2).
Printed per bank height: the bands with raw n < 0.1 and h*; the depths where the
floored n < 0 (2001-point grid, 0.05-20 hc); n at the normal depth with and without
the floor; whether each start converges and the largest |h1 - h2| [m].
"""
import os, sys, warnings
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
import mixed_regime_cases as C
import twoband_lib as T

hc = ((C.Q0 / C.B0) ** 2 / C.G) ** (1.0 / 3.0)
print(__doc__)
for H, B in ((1.5 * hc, 2000.0), (30.0, 300.0)):
    case = C.Case("u", "", ((0.0, C.slope_for_froude(1.3)),), H=H, B=B)
    s, x = C.solver(case, 10.0)
    s._friction_fit = 10.0 / 3.0
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        rows, hg, nr, nf, Er, Ef = T.characterize(s, 0.1, T.depth_grid(s, 2001))
        Hs = s.z_f - s.z_t
        n_off = T.raw_n(s, s.h, np.maximum(Hs, 0))[0]
        s._energy_floor = 0.1
        n_on = T.floored_n(s, s.h, Hs)[0]
    r = rows[0]
    f = lambda bl: ", ".join("%.4f-%.4f" % b for b in bl) or "none"
    print("H %.4f m, B %g m: normal depth %.4f m; bands n<0.1: %s; h* %.4f; floored n < 0 at: %s"
          % (H, B, s.h[0], f(r["bands"]), r["hstar"], f(T.bands(hg[:, 0], nf[:, 0] < 0))))
    print("  n at normal depth: floor off %.4f, floor on %.4f" % (n_off, n_on))
    out = []
    for fac in (1.0, 1.3):
        s, x = C.solver(case, 10.0)
        s._energy_floor, s._friction_fit, s._outlet_fit = 0.1, 10.0 / 3.0, True
        s.h = fac * s.h
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            out.append(s._flow_only(tol=1e-9, max_iter=200))
    print("  floor+fit: start 1 converged %s, start 2 converged %s, largest |h1 - h2| %.3e m"
          % (out[0][1], out[1][1], np.max(np.abs(out[0][0] - out[1][0]))))
