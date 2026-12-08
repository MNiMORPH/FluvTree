"""Does a floodplain floor vanish at the onset of floodplain flow?

A wide floodplain W = 200 m, Manning n = 0.035 (K_f = W y**(5/3) / n), the state
sigma = Q_f / K_f held at sqrt(1e-3), reach L = 1000 m, mu = 0.1. The floor's
offset D_f at the depth y over the banks, with the floodplain's discharge
Q_f = K_f(y) sigma held, D_f = integral from y up of max(mu - n_f, 0), for
n_f = 1 - Fr_f**2 + (w - 1/2) L s_f, s_f = 2 Q_f**2 K_f' / K_f**3, w the
floodplain row's weight on its upper node. w = 1/2 (constant weight), and
w = 1 - psi with psi = 0.9 (the mirrored fitted weight on a long reach).
Prints D_f against y, and (psi - 1/2) L sigma**2."""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

g, W, n_m, L, mu = 9.805, 200.0, 0.035, 1000.0, 0.1
sig = np.sqrt(1e-3)
K = lambda y: W * y ** (5 / 3.0) / n_m
dK = lambda y: W * (5 / 3.0) * y ** (2 / 3.0) / n_m


def n_f(yp, Q, w):
    return 1.0 - Q * Q / (g * W * W * yp ** 3) + (w - 0.5) * L * 2.0 * Q * Q * dK(yp) / K(yp) ** 3


print("w = 1 - psi, psi = 0.9:   (psi - 1/2) L sigma^2 = %.6e m" % (0.4 * L * sig ** 2))
for w in (0.5, 0.1):
    print("weight on the upper node w = %.1f" % w)
    for y in (1e-1, 1e-2, 1e-3, 1e-4, 1e-5):
        Q = K(y) * sig
        f = lambda yp: mu - n_f(yp, Q, w)
        if f(y) <= 0:
            print("  y = %.0e m  Fr_f = %.3e  n_f(y) = %.4f >= mu: D_f = 0" % (
                y, Q / (W * y) / np.sqrt(g * y), n_f(y, Q, w)))
            continue
        top = brentq(f, y, 1e3)
        D = quad(f, y, top, limit=200, points=[y * 10 ** k for k in range(1, 8) if y * 10 ** k < top])[0]
        print("  y = %.0e m  Fr_f = %.3e  n_f(y) = %.4e  top of range %.4e m  D_f = %.6e m" % (
            y, Q / (W * y) / np.sqrt(g * y), n_f(y, Q, w), top, D))
