"""The cases the sweep leaves under mu - 1e-4 after the split: where, and the range table there."""
import sys, os, warnings
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "..", "tests"))
sys.path.insert(0, os.path.join(here, "..", "..", "src"))
import numpy as np
from scipy.integrate import quad
import mixed_regime_cases as C
import test_fixed_channel_flow as T
from fluvtree.solvers.evolving_channel import _gauss_split
for Hf, B, dx in ((1.5, 2000.0, 20.0), (1.2, 10000.0, 5.0)):
    C.LENGTH = 20 * dx
    case = C.Case("sweep", "", ((0.0, C.slope_for_froude(0.6)),), H=Hf * T.HC, B=B)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s, x = C.solver(case, dx)
    s._friction_fit, s._fit_length = T.FIT, "section"
    Hp = np.maximum(s.z_f - s.z_t, 0.0)
    full = lambda hh: np.full(s._n, hh)
    t = s._floor_table(Hp, s.b, T.FLOOR)
    k = s._floor_kink(Hp, s.b, s._Qn, s._Bn)
    print("H/hc %.1f B %.0f dx %.0f: bank %.5f m; edges %s unstable %s corners %s" % (
        Hf, B, dx, Hp[0], np.round(t["edges"][0], 6), t["unstable"][0], np.round([kk[0] for kk in k], 6)))
    s._energy_floor = T.FLOOR
    d = np.linspace(Hp[0] - 0.02, Hp[0] + 0.1, 2401)
    n = np.array([T._stability_quantity(s, dd / s.h)[0] for dd in d])
    bad = n < T.FLOOR - 1e-4
    print("  least n %.5f at %.6f m; under mu - 1e-4 at %s" % (n.min(), d[n.argmin()], np.round(d[bad], 5)))
    fr = lambda hh: s._floor_parts(full(hh), Hp, s.b)[1][0]
    for lo in d[bad][:3]:
        kk = [x for x in t["edges"][0] if x > lo]
        if not kk:
            continue
        top = min(kk)
        q = quad(fr, lo, top, points=[c[0] for c in k if lo < c[0] < top] + [Hp[0]], limit=400, epsabs=1e-15)[0]
        g = _gauss_split(lambda pts: s._floor_parts(pts, Hp, s.b)[1], full(lo), full(top - lo), k)[0]
        print("  from %.6f to %.6f: Gauss %.6e quad %.6e diff %.1e" % (lo, top, g, q, g - q))
