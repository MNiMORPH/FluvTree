"""A run with the floor and the fitted weight (the public options stability_floor=0.1,
friction_fit=10/3): the gravel network of tests/test_scaled_depth.py (three segments of 20 nodes,
junction "level"), set up and evolved 5 steps of 20 yr, plain and scaled, with _section_fast True
(this branch) and False (the reference path kept in the source). Prints each run's wall time
(set-up, evolve) and whether z_t, z_f, b, h are bitwise equal between the two.
python floor_evolve.py"""
import os, sys, time, warnings
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "..", "tests"))
sys.path.insert(0, os.path.join(here, "..", "..", "src"))
import numpy as np
import test_scaled_depth as SD
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as ECS

YR = 3.15576e7
for form in ("plain", "scaled"):
    out = {}
    for fast in (True, False):
        ECS._section_fast = fast
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            t0 = time.perf_counter()
            s = ECS(SD._network(100.0, 25.0), SD.GRAVEL, Xi=0.1, k_w=4.880e-4, junction="level",
                    stability_floor=0.1, friction_fit=10.0 / 3.0, hydraulics_form=form)
            t1 = time.perf_counter()
            s.evolve(5, 20 * YR)
            t2 = time.perf_counter()
        out[fast] = (s.z_t, s.z_f, s.b, s.h)
        print("%-6s fast=%-5s set-up %.2f s, evolve %.2f s" % (form, fast, t1 - t0, t2 - t1), flush=True)
    same = all(np.array_equal(a, b) for a, b in zip(out[True], out[False]))
    worst = max(float(np.max(np.abs(a - b))) for a, b in zip(out[True], out[False]))
    print("%-6s bitwise equal: %s (max |difference| %.1e)" % (form, same, worst), flush=True)
ECS._section_fast = True
