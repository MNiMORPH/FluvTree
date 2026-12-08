"""The floor's integral of its friction term over the upper range of TWO_STEEP (5-m nodes, head node)
under "section": Gauss's 16-point rule in one interval, split at critical depth alone (the "exact"
corner), and split at every e = 0 (the section's corners), against scipy's quad (with the corners as
breakpoints). Then the least floored n over the two ranges on 4001 depths."""
import sys, os
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "..", "tests"))
sys.path.insert(0, os.path.join(here, "..", "..", "src"))
import numpy as np
from scipy.integrate import quad
import mixed_regime_cases as C
import test_fixed_channel_flow as T
from fluvtree.solvers.evolving_channel import _gauss_split

C.LENGTH = 100.0
s, x = C.solver(T.TWO_STEEP, T.DX_TWO)
s._friction_fit, s._fit_length = T.FIT, "section"
Hp = np.maximum(s.z_f - s.z_t, 0.0)
full = lambda hh: np.full(s._n, hh)
fr = lambda hh: s._floor_parts(full(hh), Hp, s.b)[1][0]
kinks = s._floor_kink(Hp, s.b, s._Qn, s._Bn)
print("corners (node 0):", [float(k[0]) for k in kinks])
t = s._floor_table(Hp, s.b, T.FLOOR)
top = t["edges"][0][0]
print("upper range: %.6f - %.6f m" % (t["edges"][0][1], top))
worst = {}
for lo in np.linspace(t["edges"][0][1], top, 41)[:-1]:
    q = quad(fr, lo, top, points=[k[0] for k in kinks if lo < k[0] < top], limit=200, epsabs=1e-14)[0]
    for name, kk in (("one interval", None), ("critical depth", kinks[0]), ("every e = 0", kinks)):
        g = _gauss_split(lambda pts: s._floor_parts(pts, Hp, s.b)[1], full(lo), full(top - lo), kk)[0]
        worst[name] = max(worst.get(name, 0.0), abs(g - q))
for name, v in worst.items():
    print("  max |Gauss - quad| over 40 lower ends, %-15s %.2e m" % (name, v))
s._energy_floor = T.FLOOR
depths = np.linspace(0.1, 0.8, 4001)
n_fl = np.array([T._stability_quantity(s, d / s.h)[0] for d in depths])
print("least floored n %.6f at %.5f m (mu %.2f)" % (n_fl.min(), depths[n_fl.argmin()], T.FLOOR))
up = (depths > 0.70) & (depths < 0.76)
print("least floored n over 0.70-0.76 m: %.6f" % n_fl[up].min())
