"""Diagnostic (d), continued: the uniform reach at its bankfull start with an odd-even perturbation
of bed and floodplain together ("valley": the water over the banks at every other node), where
diag_d_uniform.py measured G < 0. Which process turns the pattern over? One step of dt = 0.01 and
0.1 yr, a = 1 mm and 5 cm, G as there, and the depth over the banks y at nodes 10-13 after the
step, with one thing changed at a time:
  default; Xi = 0 (no exchange between channel and floodplain); the width held (width "fixed" is a
  constructor option: here the width coefficients made negligible, k_w = k_n = 1e-30 is refused, so
  the exchange's own k_n stays: see the line printed); banks raised 0.03 m (the water stays in bank).
Run: python diag_d_switches.py
"""
import warnings
import numpy as np
import reach
from reach import YR, oe_amp
warnings.simplefilter("ignore")
np.set_printoptions(precision=4, suppress=True, linewidth=200)
N, P, M = 30, np.arange(5, 25), np.arange(7, 23)


def one(dt, a, fit, extra=0.0, Xi=None):
    out = []
    for amp in (0.0, a):
        net, s = reach.build(n=N, extra=extra, fit=fit)
        if Xi is not None:
            s.Xi = Xi
        zt, zf = s.z_t.copy(), s.z_f.copy()
        p = np.zeros(N)
        p[P] = amp * (-1.0) ** P
        s.z_t, s.z_f = zt + p, zf + p
        zb = s.z_t.copy()
        s.evolve(1, dt)
        out.append((zb, s.z_t.copy(), s))
    (b0, a0, s0), (b1, a1, s1) = out
    y = (s1.h - s1.z_f + s1.z_t)[10:14]
    return oe_amp(a1 - a0, M) / oe_amp(b1 - b0, M), y, s1.last_substeps


if __name__ == "__main__":
    print(__doc__)
    _, s = reach.build(n=N)
    print("Xi attribute:", [k for k in vars(s) if k.lower().startswith("xi")])
    for fit in (None, 10.0 / 3.0):
        for name, kw in (("default", {}), ("Xi = 0", dict(Xi=0.0)), ("banks +0.03 m", dict(extra=0.03))):
            for a in (0.001, 0.05):
                for dt in (0.01, 0.1):
                    try:
                        G, y, parts = one(dt * YR, a, fit, **kw)
                        print("fit %-5s %-14s a %.3f dt %.2f yr: G %+8.4f (%d parts)  y 10-13 after %s" % (
                            fit and "10/3", name, a, dt, G, parts, y))
                    except Exception as e:
                        print("fit %-5s %-14s a %.3f dt %.2f yr: FAILED %s" % (fit and "10/3", name, a, dt, str(e)[:60]))
