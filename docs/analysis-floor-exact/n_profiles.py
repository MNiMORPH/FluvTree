"""
n(h) of the floor (``_floor_parts``, fitted weight 10/3) with the corrected length, on candidate
sections of the floor's tests: the least n over depths 0.3 to 3 times normal depth, and the ranges
of n < 0.1 of the floor's table at the first node. Sections: U_Fr1.3, U_Fr2 (in bank) and the
two-range sections of test_fixed_channel_flow (TWO_STEEP: Froude 1.3, banks 1.5 hc, valley 2000 m;
and the same at Froude 2), on 10-m and 5-m nodes.
Run: cd tests && PYTHONPATH=../src:. python ../docs/analysis-floor-exact/n_profiles.py
"""
import warnings
import numpy as np
warnings.simplefilter("ignore")
import mixed_regime_cases as C

HC = ((C.Q0 / C.B0) ** 2 / C.G) ** (1.0 / 3.0)
cases = {"U_Fr1.3": C.CASES["U_Fr1.3"], "U_Fr2": C.CASES["U_Fr2"],
         "TWO_STEEP": C.Case("two_steep", "", ((0.0, C.slope_for_froude(1.3)),), H=1.5 * HC, B=2000.0),
         "TWO_STEEP_Fr2": C.Case("two_steep2", "", ((0.0, C.slope_for_froude(2.0)),), H=1.5 * HC, B=2000.0)}
for mode in ("depth", "exact"):
    for name, case in cases.items():
        for dx in (10.0, 5.0):
            s, x = C.solver(case, dx)
            s._friction_fit, s._fit_length = 10.0 / 3.0, mode
            H = np.maximum(s.z_f - s.z_t, 0.0)
            fs = np.exp(np.linspace(np.log(0.3), np.log(3.0), 200))
            nmin, at = 9.0, 0.0
            for f in fs:
                e, fr = s._floor_parts(f * s.h, H, s.b)
                if e[0] + fr[0] < nmin:
                    nmin, at = e[0] + fr[0], f * s.h[0]
            t = s._floor_table(H, s.b, 0.1)
            e0, f0 = s._floor_parts(s.h, H, s.b)
            print("%-5s %-14s dx %4g  h_n %.4f  n(h_n) %+.4f  least n %+.4f at %.4f  edges %s unstable %s" % (
                mode, name, dx, s.h[0], e0[0] + f0[0], nmin, at, np.round(t["edges"][0], 4), t["unstable"][0]))
