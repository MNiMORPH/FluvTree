"""When can no channel hold its banks at their threshold because it would be too
narrow?  Gravel closure (D 30 mm), with the hydraulic radius. A rectangular channel
of hydraulic radius R* = (1 + epsilon) tau*_c R D / S (banks at threshold) carries
Q = K S**0.5 R***(2/3) b h with b h / (b + 2 h) = R*. For a given area A = b h the
largest hydraulic radius a rectangle can have is that of b = 2 h, so widths exist
only if A >= 8 R***2: Q >= Q_min = 8 K S**0.5 R***(8/3), which goes as S**(-13/6).
At Q_min the channel is 4 R* wide and 2 R* deep (twice as wide as deep, the
narrowest channel the solver holds).
Run: PYTHONPATH=../../src python too_narrow.py"""
import numpy as np
from scipy.optimize import brentq
from fluvtree.closures.gravel import GravelClosure
c = GravelClosure(D=0.03, hydraulic_radius=True); cw = GravelClosure(D=0.03)
K = c._resistance_coefficient(); S0, Q, B = 0.005, 100.0, 500.0
Rs = lambda S: (1 + c.epsilon) * c.tau_star_c * c.R * c.D / S
Qmin = lambda S: 8 * K * S ** 0.5 * Rs(S) ** (8 / 3.0)
def widths(Q, S):
    A = Q / (K * S ** 0.5 * Rs(S) ** (2 / 3.0)); disc = (A / Rs(S)) ** 2 - 8 * A
    if disc < 0: return None
    return 0.5 * (A / Rs(S) + disc ** 0.5), 0.5 * (A / Rs(S) - disc ** 0.5), A
print(__doc__)
print("slope | R* [m] | least discharge for a threshold channel [m3/s] | at Q = 100 m3/s: width [m], depth [m], width / depth (the wide root); wide-channel formula's width")
for S in (0.01, 0.005, 0.0025, 0.0015, 0.0012, 0.0011, 0.001, 0.0005):
    w = widths(Q, S)
    print("  %.4f | %.3f | %8.2f | %s | %.2f" % (S, Rs(S), Qmin(S), "none: too narrow" if w is None else "%.2f, %.3f, %.1f" % (w[0], w[2] / w[0], w[0] ** 2 / w[2]), float(cw.channel_width(Q, S))))
Sx = brentq(lambda S: Qmin(S) - Q, 1e-4, 1e-2)
print("for Q = 100 m3/s no threshold channel exists below a slope of %.5f (%.3f of the test river's 0.005)" % (Sx, Sx / S0))
print("for the test river's slope 0.005 none exists below Q = %.2f m3/s; with 3 %% of the water in the channel (a closed cell of the runs) the channel has %.1f m3/s" % (Qmin(S0), 0.03 * Q))
print("the too-wide limit at Q = 100 m3/s: the wide root equals the 500 m valley at a slope of %.5f (%.2f of 0.005)" % (
    brentq(lambda S: widths(Q, S)[0] - B, 0.006, 0.05), brentq(lambda S: widths(Q, S)[0] - B, 0.006, 0.05) / S0))
