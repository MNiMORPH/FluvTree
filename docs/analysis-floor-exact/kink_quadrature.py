"""
The floor's offset D where a range of n < mu spans the corner of n at critical depth (reaches 1 and
2 m long, in bank, the corrected length): D of the solver at depths inside the range, with its
quadrature split at the corner (_floor_kink, as built) and not split (kink None), against
D = integral of max(mu - n, 0) by scipy's quad with the corner given as a break point.
Run: cd tests && PYTHONPATH=../src:. python ../docs/analysis-floor-exact/kink_quadrature.py
"""
import warnings
import numpy as np
from scipy.integrate import quad
warnings.simplefilter("ignore")
import mixed_regime_cases as C

s, x = C.solver(C.CASES["U_Fr1.3"], 100.0)
s._friction_fit, s._energy_floor = 10.0 / 3.0, 0.1
n = s._n
H = np.full(n, C.DEEP)
real_kink = s._floor_kink
for L in (1.0, 2.0):
    s._Ldown = np.full(n, L)
    kink = real_kink(H, s.b, s._Qn, s._Bn)[0]
    nof = lambda h: float(sum(a[0] for a in s._floor_parts(np.full(n, h), H, s.b)))
    for split in (True, False):
        s._floor_kink = real_kink if split else (lambda *a: None)
        s._floor_key = None
        t = s._floor_table(H, s.b, 0.1)
        top = t["edges"][0][t["unstable"][0]].max()
        errs = []
        for h in (0.25, 0.35, 0.45):
            hh = np.full(n, h)
            D = s._floor_drop_from_above(hh, s._floor_raw(hh, H, s.b)[0], H, s.b, 0.1)[0][0]
            ref = quad(lambda y: max(0.1 - nof(y), 0.0), h, top, points=[kink] if h < kink < top else None,
                       epsabs=1e-13, epsrel=1e-12, limit=200)[0]
            errs.append(D - ref)
        print("L %g m  kink %.5f  range top %.5f  split %-5s  D - quad at 0.25, 0.35, 0.45 m: %s" % (
            L, kink, top, split, " ".join("%+.2e" % e for e in errs)))
    s._floor_kink = real_kink
