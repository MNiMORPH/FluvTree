"""One cell, fixed slope and discharge, normal flow in bank: the width law
db/dt = widening - narrowing, taken over a step three ways.
(AW, 2026-11-29: "simplify our joint widening and narrowing equations ... into
what the equilibrium width will be as we allow time to go to infinity ... a
variable substitution from widening and narrowing into time.")

  reference   the law integrated in 20,000 small explicit steps
  backward    backward Euler: the roots of (b - b0) - dt G(b), G = widening -
              narrowing at the new width (what the solver does); how many roots
  relaxed     b = b_eq + (b0 - b_eq) exp(-dt / tau), with b_eq the width at which
              widening equals narrowing and tau = (b_eq - b0) / G(b0): the law's
              own rate at the start, its own equilibrium at the end, one answer

Gravel test river (Q 100 m3/s, slope 0.005), tapered transport, k_n = 0.08, banks
widening in 0.07 yr; bank height equal to the flow depth (bankfull) at every width.
Run: PYTHONPATH=../../src python width_relaxation.py"""
import sys
import numpy as np
from scipy.optimize import brentq
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.closures.gravel import GravelClosure
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
r = RIVERS["gravel"]; c = GravelClosure(D=0.03, transport_law="wong_parker_tapered")
s = EvolvingChannelSolver(net(r, 1.0), c, Xi=0.01, k_w=k_w_for_widening_time(r, 0.07))
Q, S, B = r["Q"], r["S0"], r["B"]
one = np.ones(1)
def G(b):                                   # m of width per year
    h = c.flow_depth_fixed_width(Q, S, b)
    return float(s._section(h * one, h * one, b * one, Q=Q * one, B=B * one, rouse=False)["dbdt"][0]) * YR
print(__doc__)
b_eq = brentq(G, 20.0, 103.6)
bb = np.linspace(5, 300, 2000); gg = np.array([G(x) for x in bb])
print("equilibrium (widening = narrowing): b_eq = %.3f m; the closure's threshold width %.3f m" % (b_eq, float(c.channel_width(Q, S))))
print("rate G [m/yr] at widths 10, 30, 60, 90, 100, 110, 150, 250 m: " + ", ".join("%.3g" % G(x) for x in (10, 30, 60, 90, 100, 110, 150, 250)))
print("sign changes of G between 5 and 300 m: at " + ", ".join("%.1f" % bb[i] for i in np.flatnonzero(np.sign(gg[1:]) != np.sign(gg[:-1]))))
def reference(b0, dt, n=20000):
    b = b0
    for _ in range(n): b += dt / n * G(b)
    return b
def backward(b0, dt):
    f = np.array([(x - b0) - dt * G(x) for x in bb]); i = np.flatnonzero(np.sign(f[1:]) != np.sign(f[:-1]))
    return [brentq(lambda x: (x - b0) - dt * G(x), bb[j], bb[j + 1]) for j in i]
def relaxed(b0, dt):
    g0 = G(b0)
    if g0 == 0.0: return b0
    return b_eq + (b0 - b_eq) * np.exp(-dt * g0 / (b_eq - b0))
print("\nstart width, step [yr] | reference | backward Euler root(s) | relaxed")
for b0 in (30.0, 60.0, 150.0, 250.0):
    for dt in (0.01, 0.1, 1.0, 10.0):
        print("  %5.0f m %5.2f | %8.3f | %s | %8.3f" % (b0, dt, reference(b0, dt), ", ".join("%.3f" % x for x in backward(b0, dt)), relaxed(b0, dt)))
