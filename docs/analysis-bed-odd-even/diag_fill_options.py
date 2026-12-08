"""The lone reach's bankfull backwater fill (diag_d_fill.py; 30 cells of 100 m, water level at base
level 0.3 m over the outlet's normal surface), 0.2 yr in 200 steps and in one, under the options
that act on the bank top: the divided channel as it is, with the stability floor (0.1), with a
floodplain relief of 0.1 m, and two flows (no fit; fitted with the modal depth weight). The change
of the channel bed at nodes 22-29 and its odd-even amplitude (nodes 22-28).
Run: python diag_fill_options.py
"""
import warnings
import numpy as np
import reach
from reach import YR, oe_amp
warnings.simplefilter("ignore")
np.set_printoptions(precision=4, suppress=True, linewidth=220)
LAST = np.arange(22, 30)
CASES = (("divided", None, {}, None), ("divided", 10 / 3, {}, None),
         ("divided", None, dict(stability_floor=0.1), None), ("divided", 10 / 3, dict(stability_floor=0.1), None),
         ("divided", None, dict(floodplain_relief=0.1), None), ("divided", 10 / 3, dict(floodplain_relief=0.1), None),
         ("two", None, {}, None), ("two", 10 / 3, {}, "modal"))
print(__doc__)
for parts, fit, kw, dw in CASES:
    for N in (200, 1):
        try:
            net, s = reach.build(n=30, rise=0.3, fit=fit, flow_parts=parts, **kw)
            if dw:
                s.depth_weight = dw
            z0 = s.z_t.copy()
            tot = 0
            for _ in range(N):
                s.evolve(1, 0.2 * YR / N)
                tot += s.last_substeps
            d = s.z_t - z0
            print("%-7s fit %-5s %-26s N %3d (%3d parts): dz_t 22-29 %s oe %+.4f | y %s" % (
                parts, fit and "10/3", kw or dw or "", N, tot, d[LAST], oe_amp(d, LAST[:-1]),
                (s.h - s.z_f + s.z_t)[LAST]))
        except Exception as e:
            print("%-7s fit %-5s %-26s N %3d FAILED %s" % (parts, fit and "10/3", kw or dw or "", N, str(e)[:80]))
