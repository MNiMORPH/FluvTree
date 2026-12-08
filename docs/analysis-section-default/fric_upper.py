"""The floor's friction term (psi - 1/2) L s, e and X/h over the upper range of TWO_STEEP
(5-m nodes, head node), "exact" and "section"; and D of the upper range by the solver's
16-point Gauss rule against scipy's quad."""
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
for length in ("exact", "section"):
    s, x = C.solver(T.TWO_STEEP, T.DX_TWO)
    s._friction_fit, s._fit_length = T.FIT, length
    Hp = np.maximum(s.z_f - s.z_t, 0.0)
    b = s.b
    full = lambda hh: np.full(s._n, hh)
    fr = lambda hh: s._floor_parts(full(hh), Hp, b)[1][0]
    ee = lambda hh: s._floor_parts(full(hh), Hp, b)[0][0]
    print("== %s" % length)
    for hh in (0.700, 0.7005, 0.701, 0.702, 0.704, 0.708, 0.712, 0.72, 0.73, 0.74, 0.75, 0.76):
        f = s._fit_ratio(full(hh), Hp, b, s._Qn, s._Bn)[0][0]
        print("  h %.4f  e %+.5f  fric %+.5f  n %+.5f  X/h %.5f" % (hh, ee(hh), fr(hh), ee(hh) + fr(hh), f))
    t = s._floor_table(Hp, b, T.FLOOR)
    top = t["edges"][0][0]
    for lo in (0.7090, 0.7097, 0.715, 0.73):
        g = _gauss_split(lambda pts: s._floor_parts(pts, Hp, b)[1], full(lo), full(top - lo), t["kink"])[0]
        q = quad(fr, lo, top, limit=200, epsabs=1e-13)[0]
        print("  int fric from %.4f to top %.5f: gauss %.8e quad %.8e diff %.2e" % (lo, top, g, q, g - q))
