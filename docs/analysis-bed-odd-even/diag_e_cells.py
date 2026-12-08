"""Diagnostic (e): cell size. The lone reach's bankfull backwater fill (diag_d_fill.py: 3 km, Beaver
Creek's discharge and slope, water level at base level 0.3 m over the outlet's normal surface),
0.2 yr in 200 steps (step-converged; the alternation there is not the long step's), cells of 50,
100 and 200 m. Printed: the change of the channel bed over the lower 800 m, at the nodes there, and
its odd-even amplitude over those nodes; and the depth over the banks.
Run: python diag_e_cells.py [none|fit]
"""
import sys, warnings
import numpy as np
import reach
from reach import YR, oe_amp
warnings.simplefilter("ignore")
np.set_printoptions(precision=4, suppress=True, linewidth=220)
fit = 10.0 / 3.0 if (sys.argv[1] if len(sys.argv) > 1 else "none") == "fit" else None
print(__doc__)
print("friction_fit", fit)
for dx in (50.0, 100.0, 200.0):
    n = int(round(3000.0 / dx))
    last = np.arange(n - int(round(800.0 / dx)), n)
    net, s = reach.build(n=n, dx=dx, rise=0.3, fit=fit)
    z0 = s.z_t.copy()
    try:
        for _ in range(200):
            s.evolve(1, 0.2 * YR / 200)
        d = s.z_t - z0
        print("dx %4.0f: dz_t lower 800 m %s  oe %+.4f\n          y %s" % (
            dx, d[last], oe_amp(d, last[:-1]), (s.h - s.z_f + s.z_t)[last]))
    except Exception as e:
        print("dx %4.0f FAILED %s" % (dx, str(e)[:80]))
    sys.stdout.flush()
