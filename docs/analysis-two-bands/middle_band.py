"""
Bands of one section and how much the floor changes E in its stable middle band.
Inputs: twoband_lib.static_solver (GravelClosure D 0.03, b 100 m), mu 0.1, fit 10/3.
Usage: python middle_band.py Q H/hc B/b L
Prints: hc, H, h*, the bands with raw n < mu and < 0, and on 81 depths from 0.5 hc to h*:
  h [m], n_raw, n_floor (solver's E), E_floor - E_raw [m].
"""
import os, sys, warnings
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
import twoband_lib as T
Q, Hh, Bb, L = (float(v) for v in sys.argv[1:5])
print(__doc__)
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    s, hc = T.static_solver(Q, Hh, Bb, L)
    rows, hg, nr, nf, Er, Ef = T.characterize(s, 0.1, T.depth_grid(s, 4001))
r = rows[0]
f = lambda bl: ", ".join("%.4f-%.4f" % b for b in bl)
print("Q %g H/hc %g B/b %g L %g: hc %.4f H %.4f h* %.4f\n bands n<mu: %s\n bands n<0: %s\n middle grid pts %d changed %d max|dE| %.5f"
      % (Q, Hh, Bb, L, r["hc"], r["H"], r["hstar"], f(r["bands"]), f(r["neg"]), r["n_mid"], r["n_mid_touched"], r["dE_mid"]))
hs = r["hstar"] if r["hstar"] > 0 else 2 * hc
one = np.ones(s._n)
H = s.z_f - s.z_t
print("%8s %9s %9s %11s" % ("h", "n_raw", "n_floor", "E_fl-E_raw"))
for h in np.linspace(0.5 * hc, hs, 81):
    s._energy_floor = None
    nraw = T.raw_n(s, h * one, np.maximum(H, 0))[0]; er = T.section_E(s, h * one, H)[0]
    s._energy_floor = 0.1
    print("%8.4f %9.4f %9.4f %11.2e" % (h, nraw, T.floored_n(s, h * one, H)[0], T.section_E(s, h * one, H)[0] - er))
