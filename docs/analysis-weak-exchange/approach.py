"""Bank height of the head cell through time as its channel fills, at short steps.

Question (AW, 2026-11-27): does the channel reach the filled state in finite time,
or approach it ever more slowly? And at which point does the solve fail?
Gravel test river of tests/test_evolving_channel.py; supply doubled; solver as
committed (no bound in the solve). Columns: time [yr]; bank height H and flow
depth h of the head cell [m]; H/h; Newton iterations; status of the step.
A step that fails is not retried here (evolve's own halving is left on, so a
'failed' line means twelve halvings of dt also failed).
"""
import sys, warnings
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/src')
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/tests')
import test_evolving_channel as T
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as E

def run(Xi, dt_yr, nmax):
    s = E(T._net(2.0), T.GRAVEL, Xi=Xi)
    print(f"Xi = {Xi}, supply x 2, dt = {dt_yr} yr")
    print(f"{'t [yr]':>8} {'H [m]':>9} {'h [m]':>8} {'H/h':>7} {'iter':>5}  status")
    t = 0.0
    H = s.z_f - s.z_t
    print(f"{t:>8.3f} {H[0]:>9.5f} {s.h[0]:>8.4f} {H[0]/s.h[0]:>7.4f} {'':>5}  start")
    for k in range(nmax):
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                s.evolve(1, dt_yr * T.YR)
        except Exception as e:
            print(f"{t + dt_yr:>8.3f} {'':>9} {'':>8} {'':>7} {'':>5}  failed: {type(e).__name__}: {str(e)[:60]}")
            break
        t += dt_yr
        H = s.z_f - s.z_t
        print(f"{t:>8.3f} {H[0]:>9.5f} {s.h[0]:>8.4f} {H[0]/s.h[0]:>7.4f} {s.last_iterations:>5}  ok")
        if H[0] <= 0:
            print("head cell filled"); break

for Xi, dt in ((0.01, 0.02), (0.0, 0.02)):
    run(Xi, dt, 40); print()
