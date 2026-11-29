"""The head cell in the first years after the supply doubles, at a bank speed of
0.07 yr, in short steps: what happens to the channel?
Gravel test river, tapered transport law, Xi = 0.01 (k_n = 0.08), seed from
Manning's n, flat floodplain (or FP_RELIEF [m]); steps of 0.01 yr, halved on a
failed solve. Columns: time [yr]; bank height H [m]; flow depth in the channel h
[m]; channel width b [m]; share of the water over the floodplain; channel's load
over the supply; floodplain's load over the supply; bank stress over its
threshold; channel Shields stress over the threshold of motion; widening and
narrowing rates [m/yr]; failed solves since the last line.
Run: PYTHONPATH=../../src python head_collapse.py"""
import os, sys
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.closures.gravel import GravelClosure
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
r = RIVERS["gravel"]; c = GravelClosure(D=0.03, transport_law="wong_parker_tapered")
s = EvolvingChannelSolver(net(r, 2.0), c, Xi=0.01, k_w=k_w_for_widening_time(r, 0.07))
s._floodplain_relief = float(os.environ.get("FP_RELIEF", 0.0))
sec0 = s._section(s.h, s.z_f - s.z_t, s.b)
s._supply = np.where(s._supply > 0, 2.0 * (sec0["Qc"] + sec0["Qf"]), 0.0)
print(__doc__)
print("solver: git", __import__("subprocess").check_output(["git", "-C", "/home/awickert/models/FluvTree-backwater", "rev-parse", "--short", "HEAD"]).decode().strip(), "(working tree); floodplain relief %g m; seed %.4f m by %.2f m" % (s._floodplain_relief, s._seed_height, s._seed_aspect * s._seed_height))
sup = s._supply.sum()
def line(t, fails):
    H = s.z_f - s.z_t; sc = s._section(s.h, H, s.b)
    tb = c.rho * c.g * s.h[0] * sc["S_channel"][0]
    print("%6.3f %7.4f %7.4f %8.3f %7.4f %7.4f %9.2e %7.4f %7.4f %10.3e %10.3e %3d" % (
        t, H[0], s.h[0], s.b[0], sc["phi"][0], sc["Qc"][0] / sup, sc["Qf"][0] / sup, tb / (1 + c.epsilon) / s._tau_c,
        tb / (c.tau_star_c * c.R * c.rho * c.g * c.D), s.intermittency * s.k_w * sc["widening"][0] * YR, s.intermittency * s.k_n * sc["narrowing"][0] * YR, fails))
print("     t       H       h        b     phi  Qc/sup    Qf/sup   bank/c   bed/c   widening  narrowing fail")
t, dt, fails, nxt = 0.0, 0.01, 0, 0.0
line(t, 0)
import time; t0 = time.time()
while t < 6.0 and time.time() - t0 < 200:
    out = s._newton(dt * YR, 1e-6, 50)
    if not out[4]:
        fails += 1; dt *= 0.5
        if dt < 1e-7: print("no step down to 1e-7 yr converges at t = %.5f" % t); break
        continue
    s.z_t, s.z_f, s.h, s.b = out[:4]; s._finish_step(); t += dt; dt = min(2 * dt, 0.01)
    if t >= nxt:
        line(t, fails); fails = 0
        nxt += 0.05 if t < 1.0 else 0.25
print("stopped at t = %.4f yr after %.0f s" % (t, time.time() - t0))
