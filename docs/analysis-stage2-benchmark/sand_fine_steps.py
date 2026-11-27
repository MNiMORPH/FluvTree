"""Is the fill-and-reopen of the head channel in the equations or in the stepping?

AW, 2026-11-27: "I'm curious about the cycle and whether it's numerical or part of
the internal dynamics that we have in the system."
Sand river, supply doubled, Xi = 1, k_n = 8, banks responding in 1e-6 yr; solver at
db1a23d. The same run at three short steps, which resolve the filling, followed as
far as each will go (60-s budget each). Printed at the listed times: bank height /
flow depth, bank height [m], width [m] and floodplain elevation [m] of the head
cell; the lowest bank height / flow depth along the reach and its node.
Then the head cell of the long-step runs at the same times, for comparison.
"""
import sys, time, warnings
import numpy as np
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

r = RIVERS["sand"]
k_w = k_w_for_widening_time(r, 1e-6)
marks = [0.5, 1, 2, 3, 4, 5, 6, 8, 10, 15, 20, 30, 40, 50, 75, 100]

def follow(dt_yr, budget=60):
    s = EvolvingChannelSolver(net(r, 2.0), r["c"], Xi=1.0, k_w=k_w)
    t0, t, orig, halved = time.time(), 0.0, s._newton, 0
    def nw(*a):
        if time.time() - t0 > budget:
            raise TimeoutError
        return orig(*a)
    s._newton = nw
    print(f"\nsteps of {dt_yr} yr")
    print(f"{'t [yr]':>7} {'H/h head':>9} {'H head':>7} {'b head':>7} {'z_f head':>9} | {'min H/h':>8} {'node':>4} | steps halved so far")
    todo = list(marks)
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            while todo:
                s.evolve(1, dt_yr * YR); t += dt_yr; halved += s.last_substeps > 1
                if t >= todo[0] - 1e-9:
                    todo.pop(0)
                    H = s.z_f - s.z_t; q = H / s.h
                    print(f"{t:>7.2f} {q[0]:>9.4f} {H[0]:>7.3f} {s.b[0]:>7.0f} {s.z_f[0]:>9.3f} | {q.min():>8.4f} {int(q.argmin()):>4} | {halved}")
    except TimeoutError:
        H = s.z_f - s.z_t; q = H / s.h
        print(f"stopped by the budget at t = {t:.2f} yr: head H/h {q[0]:.4f}, H {H[0]:.4f} m, b {s.b[0]:.0f} m; min H/h {q.min():.4f} at node {int(q.argmin())}")

for dt in (0.1, 0.05, 0.025):
    follow(dt)
for dt in (50.0, 100.0):
    follow(dt, budget=30)
