"""Does the gravel run go through at 1-yr steps when widening and narrowing are both
slower by the same factor?  (The equilibrium channel is the same: it is where the
two balance.)  Gravel test river, tapered transport, Xi = 0.01, seed from Manning's
n, supply twice the initial channel's load, 1-yr target step halved on a failed
solve. Arguments: factor f (k_n = 0.08 / f, widening time 0.07 f yr); floodplain
relief [m]; wall-time budget [s].
Prints the initial channel with its widening and narrowing rates, then the time
reached, the failed solves, and the head cell at marks.
Run: PYTHONPATH=../../src python slow_banks.py 40 0 240"""
import sys, time
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.closures.gravel import GravelClosure
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
f, relief, budget = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3])
r = RIVERS["gravel"]; c = GravelClosure(D=0.03, transport_law="wong_parker_tapered")
s = EvolvingChannelSolver(net(r, 2.0), c, Xi=0.01, k_n=0.08 / f, k_w=k_w_for_widening_time(r, 0.07 * f))
s._floodplain_relief = relief
sec0 = s._section(s.h, s.z_f - s.z_t, s.b)
s._supply = np.where(s._supply > 0, 2.0 * (sec0["Qc"] + sec0["Qf"]), 0.0)
print(__doc__.strip().splitlines()[0])
print("solver: git", __import__("subprocess").check_output(["git", "-C", "/home/awickert/models/FluvTree-backwater", "rev-parse", "--short", "HEAD"]).decode().strip(), "(working tree)")
print("factor %g: k_n %.4g, widening time %.3g yr (k_w %.4g m/(Pa s)); floodplain relief %g m" % (f, s.k_n, 0.07 * f, s.k_w, relief))
print("initial channel: width %.3f m, bank height %.4f m, bank stress over its threshold %.4f; widening %.3f m/yr, narrowing %.3f m/yr; supply %.6g m3/s" % (
    s.b[0], (s.z_f - s.z_t)[0], c.rho * c.g * s.h[0] * sec0["S"][0] / (1 + c.epsilon) / s._tau_c,
    s.k_w * sec0["widening"][0] * YR, s.k_n * sec0["narrowing"][0] * YR, s._supply.sum()))
t, dt, t0, steps, fails, first, marks = 0.0, 1.0, time.time(), 0, 0, None, [1, 2, 5, 10, 20, 50, 100, 200, 500, 1000]
def head():
    H = s.z_f - s.z_t; sc = s._section(s.h, H, s.b)
    return "t %.2f yr: head width %.2f m, bank height %.3f m, depth %.3f m, water over the floodplain %.3f, bank stress / threshold %.3f; narrowest channel %.2f m (cell %d); cells with bank within 1 mm of the seed's %d" % (
        t, s.b[0], H[0], s.h[0], sc["phi"][0], c.rho * c.g * s.h[0] * sc["S_channel"][0] / (1 + c.epsilon) / s._tau_c, s.b.min(), s.b.argmin(), int((H <= s._seed_height + 1e-3).sum()))
status = "reached the end"
while t < 2000 * (1 - 1e-12):
    if time.time() - t0 > budget: status = "wall-time budget spent"; break
    out = s._newton(dt * YR, 1e-6, 50)
    if not out[4]:
        fails += 1; first = t if first is None else first; dt *= 0.5
        if dt < 1e-6: status = "no step down to 1e-6 yr converges"; break
        continue
    s.z_t, s.z_f, s.h, s.b = out[:4]; s._finish_step(); t += dt; steps += 1
    if marks and t >= marks[0]: print("  " + head()); marks.pop(0)
    dt = min(2 * dt, 1.0, 2000 - t) if t < 2000 else dt
print("  " + head())
print("%s at %.3f yr after %d steps and %d failed solves, %.0f s; first failed solve at %s" % (status, t, steps, fails, time.time() - t0, "none" if first is None else "%.3f yr" % first))
