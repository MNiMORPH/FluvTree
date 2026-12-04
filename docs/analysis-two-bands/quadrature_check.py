"""
Is the 'line' failure of static_map.py the solver's 16-point Gauss quadrature of
the integral in E_mu across the kink of the section at bankfull (h = H)?

For one section, at depths below h*: n with the solver's floored E (n_solver),
and n with E_mu recomputed with scipy.integrate.quad split at h = H (n_exact),
both by central differences of 1e-6 h, plus the integrand (psi - 1/2) L s on each
side of H. If n_exact = mu where n_solver is not, the quadrature is the cause.
Inputs: static_solver of twoband_lib (GravelClosure D 0.03, b 100 m), mu 0.1, fit 10/3.
Usage: python quadrature_check.py Q H/hc B/b L
Columns: h [m]; n_raw; n_solver; n_exact (min(E_raw, E_mu exact)); which E is used;
  dE = solver E - min(E_raw, E_mu exact) [m]. Also the integrand at H(1 + e) for e = -1e-2 ... 1e-2.
"""
import os, sys, warnings
import numpy as np
from scipy.integrate import quad
sys.path.insert(0, os.path.dirname(__file__))
import twoband_lib as T

Q, Hh, Bb, L = (float(v) for v in sys.argv[1:5])
MU = 0.1
print(__doc__)
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    s, hc = T.static_solver(Q, Hh, Bb, L)
H = s.z_f - s.z_t
Hp = np.maximum(H, 0.0)
s._energy_floor = MU
hs, Es = s._floor_depth(Hp, s.b, MU)
hs, Es, Hb = float(hs[0]), float(Es[0]), float(Hp[0])
print("Q %g b 100 B %g L %g H %.5f hc %.5f h* %.5f E(h*) %.6f" % (Q, Bb * 100, L, Hb, hc, hs, Es))
one = np.ones(s._n)
g = lambda h: float(s._floor_parts(h * one, Hp, s.b)[1][0])
Eraw = lambda h: float(s._floor_raw(h * one, Hp, s.b)[0][0])
print("integrand (psi-1/2) L s just below / above H: %.5f / %.5f" % (g(Hb * (1 - 1e-6)), g(Hb * (1 + 1e-6))))
for e in (-1e-2, -1e-3, -1e-4, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 3e-2):
    print("  integrand at H(1%+g): %.6f" % (e, g(Hb * (1 + e))))
def Emu(h):
    pts = [Hb] if h < Hb < hs else None
    return Es - MU * (hs - h) + quad(g, h, hs, points=pts, limit=200, epsabs=1e-13, epsrel=1e-12)[0]
Ef = lambda h: min(Eraw(h), Emu(h))
s._energy_floor = None
print("%8s %9s %9s %9s %-6s %10s" % ("h", "n_raw", "n_solver", "n_exact", "used", "dE"))
worst = [np.inf, np.inf]
for h in np.linspace(0.5 * hc, hs * 0.999, 60):
    d = 1e-6 * h
    s._energy_floor = None
    nr = T.raw_n(s, h * one, Hp)[0]
    s._energy_floor = MU
    ns = T.floored_n(s, h * one, H)[0]
    ne = (Ef(h + d) - Ef(h - d)) / (2 * d) + g(h)
    worst = [min(worst[0], ns), min(worst[1], ne)]
    dE = float(T.section_E(s, h * one, H)[0]) - Ef(h)
    print("%8.4f %9.4f %9.4f %9.4f %-6s %10.2e" % (h, nr, ns, ne, "E_mu" if Emu(h) < Eraw(h) else "E_raw", dE))
print("least n_solver %.4f, least n_exact %.4f over these depths" % tuple(worst))
