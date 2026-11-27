"""After approach.py: (1) keep stepping after the head cell fills; (2) which step
lengths complete. Same river, supply doubled, Xi = 0.01, solver as committed.
Part 1 columns: time [yr]; H/h of cells 0, 1, 2; number of cells with H <= 0;
Newton iterations. Part 2: for each dt, steps completed of those asked, time
reached, cells filled, or the failure. evolve's own halving (12) is on.
"""
import sys, warnings
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/src')
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/tests')
import test_evolving_channel as T
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as E

def step(s, dt_yr):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s.evolve(1, dt_yr * T.YR)

print("Part 1: Xi = 0.01, dt = 0.02 yr, 60 steps")
s = E(T._net(2.0), T.GRAVEL, Xi=0.01); t = 0.0
print(f"{'t [yr]':>7} {'H/h 0':>7} {'H/h 1':>7} {'H/h 2':>7} {'filled':>6} {'iter':>5}")
import time
T0 = time.time()
for k in range(60):
    if time.time() - T0 > 240:
        print("stopped: 240 s budget for part 1"); break
    try:
        step(s, 0.02)
    except Exception as e:
        print(f"{t + 0.02:>7.2f} failed: {type(e).__name__}: {str(e)[:70]}"); break
    t += 0.02
    r = (s.z_f - s.z_t) / s.h
    if True:
        print(f"{t:>7.2f} {r[0]:>7.4f} {r[1]:>7.4f} {r[2]:>7.4f} {int(np.sum(r <= 0)):>6} {s.last_iterations:>5}")

print("\nPart 2: Xi = 0.01, 10 steps asked at each dt")
for dt in ():
    s = E(T._net(2.0), T.GRAVEL, Xi=0.01); done = 0; msg = "ok"
    for k in range(10):
        try:
            step(s, dt); done += 1
        except Exception as e:
            msg = f"failed: {type(e).__name__}: {str(e)[:50]}"; break
    r = (s.z_f - s.z_t) / s.h
    print(f"dt = {dt:>6} yr: {done:>2}/10 steps, t = {done * dt:>7.2f} yr, cells filled {int(np.sum(r <= 0)):>2}, {msg}")
