"""
The Froude fade in the solver (``EvolvingChannelSolver._felt``), read where it
acts: the energy head felt by a section against the depth h_L that a level
offered from below gives it, across critical depth, against the note's
closed form (docs/note-froude-fade, Eqs. felt and w), computed here
independently by scipy's quad for a rectangular channel:

    E(h) = h + q^2 / (2 g h^2),  x = 1 - (h_c / h)^3,
    E_felt(h_L) = E(h_top) - integral from h_L to h_top of w(x(h)) dh,
    h_top = the depth where x = delta (h_c at delta = 0),
    w = max(x, 0) at delta = 0; (x + delta)^2 / (4 delta) inside |x| < delta.

Section: tributary 0 of the gravel Y (tests/test_junction_level.py:
160 m3/s in 100 m, q = 1.6 m2/s, bank 30 m, valley 300 m, depth for
radius, g = 9.805), both hydraulics forms. Columns: h_L [m]; Fr^2 at h_L;
E(h_L) [m]; E_felt by the solver [m]; by the closed form [m]; their
difference [m]; dE_felt/dh_L by central difference (step 1e-6 m) against
w(x); h_s, the depth at which the friction slope is taken [m]. Last: the
largest jump of E_felt and of its slope between neighbors of a grid of
2,001 depths across the band (step 1e-4 m), against what a smooth curve
moves over that step, and the note's example (trunk 0.392 m).

Run: PYTHONPATH=src:tests python docs/analysis-section-below/fade_check.py
"""
import sys
import os
import warnings

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tests"))
import test_junction_level as TJ          # noqa: E402

print(__doc__)
Hp, b, Q, B = np.array([30.0]), np.array([100.0]), np.array([160.0]), np.array([300.0])
G = 9.805
q = 1.6
hc = (q * q / G) ** (1 / 3.0)
E = lambda h: h + q * q / (2 * G * h * h)
X = lambda h: 1.0 - (hc / h) ** 3


def closed(hL, dl):
    if dl == 0:
        w = lambda x: max(x, 0.0)
        top = hc
    else:
        w = lambda x: (x + dl) ** 2 / (4 * dl) if abs(x) < dl else max(x, 0.0)
        top = brentq(lambda h: X(h) - dl, 0.5 * hc, 3 * hc, xtol=1e-15)
    if hL >= top:
        return E(hL)
    pts = [p for p in (brentq(lambda h: X(h) + dl, 0.1 * hc, 3 * hc, xtol=1e-15),) if dl > 0 and p > hL]
    return E(top) - quad(lambda h: w(X(h)), hL, top, points=pts or None, epsabs=1e-14, epsrel=1e-13,
                         limit=200)[0]


worst = 0.0
for form in ("plain", "scaled"):
    for dl in (0.0, 0.1, 0.3):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            s = TJ._solver("sub", "sub", "sup", 1000.0, "level", hydraulics_form=form, froude_fade_width=dl)
        felt = lambda h: s._felt(np.array([h]), Hp, b, Q, B)
        print("\nform %s, froude_fade_width %.1f, h_c %.6f m, E_c %.6f m" % (form, dl, hc, E(hc)))
        print("%8s %7s %10s %12s %12s %10s %10s %10s %9s" % ("h_L", "Fr^2", "E(h_L)", "E_felt", "closed",
                                                              "diff", "dE/dh_L", "w(x)", "h_s"))
        for r in (0.4, 0.613, 0.8, 0.95, 0.98, 0.995, 1.0, 1.005, 1.02, 1.05, 1.1, 1.2, 1.5, 2.0):
            hL = r * hc
            h_s, Ef, Es = felt(hL)
            c = closed(hL, dl)
            d = 1e-6
            slope = (felt(hL + d)[1][0] - felt(hL - d)[1][0]) / (2 * d)
            x = X(hL)
            w = s._fade_weight(np.array([x]))[0][0]
            worst = max(worst, abs(Ef[0] - c))
            print("%8.5f %7.4f %10.6f %12.9f %12.9f %10.1e %10.6f %10.6f %9.6f"
                  % (hL, 1 - x, E(hL), Ef[0], c, Ef[0] - c, slope, w, h_s[0]))
        grid = hc * (0.9 + 1e-4 * np.arange(2001))
        Ef = np.array([felt(v)[1][0] for v in grid])
        sl = np.diff(Ef) / 1e-4 / hc
        print("over 0.9 to 1.1 h_c in steps of 1e-4 h_c: largest |change of E_felt| %.2e m, of its "
              "slope %.2e (slope at most %.3f)" % (np.max(np.abs(np.diff(Ef))), np.max(np.abs(np.diff(sl))),
                                                     np.max(sl)))
        h_s, Ef, Es = felt(0.392)
        print("note's example, trunk at 0.392 m: E(0.392) %.4f m, felt %.4f m, h_s %.4f m"
              % (E(0.392), Ef[0], h_s[0]))
print("\nlargest |solver - closed form| over the tables: %.1e m" % worst)
