"""The light Y (docs/analysis-two-flow/beaver_y.py, divided, the fitted weight 10/3) from the solver's
start: one 0.1-yr step and 200 steps of 0.0005 yr, under "exact" and "section" (the default). Printed:
the thalweg's change over Beaver Creek's nodes 5-9, its alternations (test_bed_odd_even's count:
interior sign changes of successive differences, each > 1 mm), and max |one step - 200 steps| over
every node."""
import os, sys, warnings
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "..", "tests"))
sys.path.insert(0, os.path.join(here, "..", "..", "src"))
import numpy as np
import test_two_flow as T
import test_bed_odd_even as B

YR = B.YR
for length in ("exact", "section"):
    dz = {}
    for N in (1, 200):
        net, s = T._beaver_y("divided")
        s._friction_fit, s._fit_length = 10.0 / 3.0, length
        z0 = s.z_t.copy()
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            s.evolve(N, 0.1 * YR / N)
        dz[N] = s.z_t - z0
    for N in (1, 200):
        d = dz[N][5:10]
        print("%-8s %3d step(s): dz_t 5-9 = %s  alternations %d" % (length, N, " ".join("%+.4f" % v for v in d), B._alternations(d)))
    print("%-8s max |one step - 200 steps| = %.4f m" % (length, np.max(np.abs(dz[1] - dz[200]))), flush=True)
