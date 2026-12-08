"""Same light Beaver Y, one 0.1-yr step from normal flow, bed change per node 4-9, under: divided (default),
divided with the fitted weight 10/3, two flows plain (no fit), two flows modal. Is the bed's odd-even
pattern there without two flows?"""
import os, sys, warnings
import numpy as np
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")
sys.path.insert(0, os.path.join(R, "src")); sys.path.insert(0, os.path.join(R, "tests"))
import test_two_flow as T
np.set_printoptions(precision=4, suppress=True, linewidth=200)
for parts, fit, dw in (("divided", None, None), ("divided", 10/3, None), ("two", None, None), ("two", 10/3, "modal")):
    net, s = T._beaver_y(parts)
    if dw: s.depth_weight = dw
    s._friction_fit = fit
    z0 = s.z_t.copy()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            s.evolve(1, 0.1 * 3.15576e7); msg = "%d parts" % s.last_substeps
        except Exception as e:
            msg = "FAILED %s" % str(e)[:60]
    print("%-8s fit %-5s %-6s %s  dz_t 4-9 %s  y 4-9 %s" % (parts, fit and "10/3", dw, msg, (s.z_t - z0)[4:10], (s.h - s.z_f + s.z_t)[4:10]))
