"""Stage 3: a gravel channel with no exchange, filling at short steps.

Gravel river, supply doubled, Xi = 0 (so k_n = 0), banks responding in 1e-6 yr;
steps of 0.02 yr (the case of analysis-weak-exchange/approach.py, in which the
head channel filled in 0.08 yr and the old solver then stopped at 0.28 yr).
Per line: time [yr]; head cell: bank height [m], flow depth [m], width [m],
floodplain's share of the water; number of cells closed (bank height at one
grain); sub-steps and Newton iterations of the step; relative error of the
bed-material budget of the step.
"""
import sys, time, warnings
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

r = RIVERS["gravel"]; D = r["c"].D
s = EvolvingChannelSolver(net(r, 2.0), r["c"], Xi=0.0, k_w=k_w_for_widening_time(r, 1e-6))
dt, t, t0 = 0.02, 0.0, time.time()
print(f"{'t':>5} {'H head':>8} {'h head':>7} {'b head':>8} {'phi head':>8} {'closed':>6} {'sub':>4} {'it':>3} {'budget':>8}")
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    for k in range(int(sys.argv[1]) if len(sys.argv) > 1 else 60):
        if time.time() - t0 > 100:
            print("stopped by the 100-s budget"); break
        before = s.stored_volume()
        s.evolve(1, dt * YR); t += dt
        supplied, leaving = s.boundary_fluxes()
        change = s.stored_volume() - before
        err = abs(change - dt * YR * (supplied - leaving)) / abs(change) if s.last_substeps == 1 else np.nan
        H = s.z_f - s.z_t
        phi = s._section(s.h, H, s.b)["phi"]
        if k < 12 or k % 5 == 4:
            print(f"{t:>5.2f} {H[0]:>8.4f} {s.h[0]:>7.4f} {s.b[0]:>8.3f} {phi[0]:>8.4f} {int(np.sum(H <= 1.001 * D)):>6} {s.last_substeps:>4} {s.last_iterations:>3} {err:>8.1e}")
