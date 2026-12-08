"""The dynamic model against the base model with the SAME supply, case B of
check_run.py (Xi = 0.01, banks of widening time 0.07 yr, tapered law, steps of
1 yr; no seed, capacity rule, no blend, flat floodplain).

Both networks are built with the same Q_s_0: twice the load of the dynamic
model's own initial channel (found from a first solver on a network with any
supply). Base model: FiniteVolumeSolver, same closure, backward Euler, same steps.
At the years given: the head's rise in each [m]; valley-mean elevation of the
dynamic model less the base bed, at the head and the largest over the nodes [m];
outflow over supply of the dynamic model; cells without a channel; channels
erased and formed so far (with the year of each erasure); parts of steps so far.
Run: PYTHONPATH=../../src python matched_supply.py 25 50 100 200 400"""
import sys, time, warnings
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, x_bl, k_w_for_widening_time
from fluvtree.processes import build_network
from fluvtree.closures.gravel import GravelClosure
from fluvtree.solvers import FiniteVolumeSolver
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
r = RIVERS["gravel"]; c = GravelClosure(D=0.03, transport_law="wong_parker_tapered")
def network(Qs):
    X = r["X"]
    return build_network([[]], [[]], x=[X.copy()], z=[r["S0"] * (x_bl(r) - X)], Q=[np.full(X.size, r["Q"])],
                         B=[np.full(X.size, r["B"])], S0=r["S0"], x_bl=x_bl(r), z_bl=0.0, Q_s_0=Qs)
k_w = k_w_for_widening_time(r, 0.07)
first = EvolvingChannelSolver(network(1e-3), c, Xi=0.01, k_w=k_w)
sec = first._section(first.h, first.z_f - first.z_t, first.b)
Qs = 2.0 * float((sec["Qc"] + sec["Qf"])[0])
rn, rb = network(Qs), network(Qs)
s = EvolvingChannelSolver(rn, c, Xi=0.01, k_w=k_w); fv = FiniteVolumeSolver(rb, c)
print(__doc__)
print("supply of both: %.6f m3/s (dynamic model holds %.6f); closure's load at the initial slope %.6f; width relaxed %s; partition %s; blend %s" % (
    Qs, s._supply.sum(), float(c.sediment_discharge(r["Q"], r["S0"])), s._width_relaxed, s.sediment_partition, s.channel_blend))
mean = lambda: (s.b * s.z_t + (s._Bn - s.b) * s.z_f) / s._Bn
m0 = mean().copy(); zb0 = rb.get_segment_field(0, "z").copy()
t = 0; parts = erased = born = 0; when = []; t0 = time.time()
warnings.simplefilter("ignore")
for T in [int(a) for a in sys.argv[1:]]:
    for _ in range(T - t):
        s.evolve(1, YR); t += 1; parts += s.last_substeps; born += s.last_births
        if s.last_erased: when.append(t); erased += s.last_erased
        fv._zold2 = None; fv.evolve(nt=1, dt=YR, step_control=False)
    zb = rb.get_segment_field(0, "z"); m = mean(); sup, out = s.boundary_fluxes()
    print("t %4d yr | head rise: dynamic %.3f, base %.3f m | dynamic less base: head %+.3f, largest %.3f m (node %d) | outflow/supply %.4f | no channel: %s | erased %d (yr %s), formed %d | parts %d | wall %.0f s" % (
        t, m[0] - m0[0], zb[0] - zb0[0], m[0] - zb[0], np.max(np.abs(m - zb)), int(np.argmax(np.abs(m - zb))), out / sup,
        np.flatnonzero(s._closed).tolist(), erased, when, born, parts, time.time() - t0), flush=True)
