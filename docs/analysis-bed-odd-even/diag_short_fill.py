"""Is the two-flow one-step pattern the head's? A lone bankfull reach as short as Beaver Creek (5
nodes of 100 m; and 8 nodes), its head supplied at capacity, the water level at base level 0.1 or
0.3 m over the outlet's normal surface (the fill from below, as the trunk gives the creek). 0.1 yr in
one step and in 200; dz_t over the reach, odd-even amplitude, depth over the banks at the end.
Two flows modal (fit 10/3) against the divided channel with `_fit_length` "exact" and "section".
Run: python diag_short_fill.py
"""
import warnings
import numpy as np
import reach
from reach import YR, oe_amp
warnings.simplefilter("ignore")
np.set_printoptions(precision=4, suppress=True, linewidth=220)
print(__doc__)
for n in (5, 8):
    for rise in (0.1, 0.3):
        for parts, length in (("two", None), ("divided", "exact"), ("divided", "section")):
            for N in (1, 200):
                net, s = reach.build(n=n, rise=rise, fit=10.0 / 3.0, flow_parts=parts)
                if parts == "two":
                    s.depth_weight = "modal"
                else:
                    s._fit_length = length
                z0 = s.z_t.copy()
                try:
                    tot = 0
                    for _ in range(N):
                        s.evolve(1, 0.1 * YR / N)
                        tot += s.last_substeps
                    d = s.z_t - z0
                    print("n %d rise %.1f %-7s %-7s N %3d (%3d parts) dz_t %s oe %+.4f y %s" % (
                        n, rise, parts, length or "modal", N, tot, d, oe_amp(d, np.arange(n)),
                        s.h - s.z_f + s.z_t))
                except Exception as e:
                    print("n %d rise %.1f %-7s %-7s N %3d FAILED %s" % (n, rise, parts, length, N, str(e)[:60]))
