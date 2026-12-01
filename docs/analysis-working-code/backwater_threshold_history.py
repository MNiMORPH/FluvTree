"""Does the sand backwater stall when a bank's stress goes below its threshold?
Sand river, Xi 0.1, banks 0.07 yr, steady supply, water level at base level 3 m
above the valley floor there; steps of 0.25 yr from the start until a step meets
ten failed solves. For every step: whether any node's bank stress crossed its
threshold during it, which way (down: from above to below; up: from below to
above), and the parts the step took. Then a table each year of the bank stress
over its threshold at nodes 80 to 96.
Run: PYTHONPATH=../../src python backwater_threshold_history.py"""
import sys, warnings
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, x_bl, k_w_for_widening_time
from fluvtree.processes import build_network
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
warnings.simplefilter("ignore")
r = RIVERS["sand"]; c = r["c"]; X = r["X"]
def network(Qs):
    return build_network([[]], [[]], x=[X.copy()], z=[r["S0"] * (x_bl(r) - X)], Q=[np.full(X.size, r["Q"])],
                         B=[np.full(X.size, r["B"])], S0=r["S0"], x_bl=x_bl(r), z_bl=0.0, Q_s_0=Qs)
k_w = k_w_for_widening_time(r, 0.07)
first = EvolvingChannelSolver(network(1e-6), c, Xi=0.1, k_w=k_w)
sec = first._section(first.h, first.z_f - first.z_t, first.b); Qs = float((sec["Qc"] + sec["Qf"])[0])
s = EvolvingChannelSolver(network(Qs), c, Xi=0.1, k_w=k_w, water_level=3.0)
print(__doc__)
def ratio():
    q = s._section(s.h, s.z_f - s.z_t, s.b)
    return c.rho * c.g * s.h * q["S"] / (1 + c.epsilon) / c.critical_bank_stress()
class Stuck(Exception): pass
inner = s._newton; fails = [0]
def guarded(dt, tol, mi):
    out = inner(dt, tol, mi)
    if not out[4]:
        fails[0] += 1
        if fails[0] >= 10: raise Stuck
    return out
s._newton = guarded
r0 = ratio(); t = 0.0; rows = []; events = []
print("initial bank stress over threshold: %.5f at every node" % r0[0])
try:
    for k in range(400):
        fails[0] = 0; s.evolve(1, 0.25 * YR); t += 0.25; r1 = ratio()
        down = np.flatnonzero((r0 >= 1) & (r1 < 1)); up = np.flatnonzero((r0 < 1) & (r1 >= 1))
        if down.size or up.size or s.last_substeps > 1:
            events.append("to %5.2f yr: parts %2d (failed solves %d) | went below: %s | came back above: %s" % (t, s.last_substeps, fails[0], down.tolist(), up.tolist()))
        if abs(t - round(t)) < 1e-9: rows.append((t, r1[80:97].copy(), s.b[80:97].copy()))
        r0 = r1
    print("no step met ten failed solves in %g yr" % t)
except Stuck:
    r1 = ratio()
    print("STUCK in the step after %.2f yr; at the last accepted state, nodes below threshold: %s" % (t, np.flatnonzero(r1 < 1).tolist()))
    rows.append((t, r1[80:97].copy(), s.b[80:97].copy()))
print("\nsteps in which a node crossed its bank threshold, or that took more than one part:")
for e in events: print("  " + e)
print("\nbank stress over threshold, nodes 80 to 96, by year (last row: the state where it stuck)")
for tt, rr, bb in rows: print("%6.2f | " % tt + " ".join("%.3f" % v for v in rr))
print("\nchannel width [m], nodes 80 to 96")
for tt, rr, bb in rows: print("%6.2f | " % tt + " ".join("%5.0f" % v for v in bb))
