"""Least floored stability quantity n under a fitted length (argv[1]: "exact" or "section") on uniform
reaches with a floodplain: Froude in bank 0.6, 0.9, 1.3; banks 0.8, 1.2, 1.5, 2.5 critical depths;
valley 500, 2000, 10000 m; nodes 5, 20, 100 m apart (20 nodes); plain and Debord floodplains. n at the
head node on 1500 depths from 0.1 to 4 critical depths, floor mu = 0.1, fit 10/3. Prints one row per
case: least floored n, its depth over the bank top / bank height, depths (of 1500) with n < mu - 1e-4,
and with n <= 0."""
import sys, os, itertools, warnings
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "..", "tests"))
sys.path.insert(0, os.path.join(here, "..", "..", "src"))
import numpy as np
import mixed_regime_cases as C
import test_fixed_channel_flow as T

length = sys.argv[1]
# n does not depend on the bed slope (it is a function of the section, the discharge and the cell):
# argv[2] the Froude numbers, "0.6" alone gives every distinct case
FRS = tuple(float(v) for v in (sys.argv[2] if len(sys.argv) > 2 else "0.6,0.9,1.3").split(","))
HC = T.HC
print("length", length)
print("form    Fr   H/hc  B      dx    least_n   at(h-H)/H  n<mu-1e-4  n<=0")
worst = 1.0
for form, Fr, Hf, B, dx in itertools.product(("plain", "debord"), FRS, (0.8, 1.2, 1.5, 2.5),
                                             (500.0, 2000.0, 10000.0), (5.0, 20.0, 100.0)):
    C.LENGTH = 20 * dx
    case = C.Case("sweep", "", ((0.0, C.slope_for_froude(Fr)),), H=Hf * HC, B=B)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s, x = C.solver(case, dx, form)
    s._friction_fit, s._fit_length, s._energy_floor = T.FIT, length, T.FLOOR
    H = (s.z_f - s.z_t)[0]
    depths = np.linspace(0.1, 4.0, 1500) * HC
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        n = np.array([T._stability_quantity(s, d / s.h)[0] for d in depths])
    k = n.argmin()
    worst = min(worst, n[k])
    print("%-7s %.1f  %.1f  %6.0f %5.0f  %+.5f  %+.4f    %4d       %4d" % (
        form, Fr, Hf, B, dx, n[k], (depths[k] - H) / H, np.sum(n < T.FLOOR - 1e-4), np.sum(n <= 0)))
    sys.stdout.flush()
print("least over all cases: %.5f" % worst)
