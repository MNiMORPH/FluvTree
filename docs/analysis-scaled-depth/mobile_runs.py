"""
Three mobile-bed runs of the evolving channel at ordinary discharge, made with
the solver as it stands ("write", before the scaled depth; "compare", after),
as in docs/analysis-energy-refusal/with_and_without.py:
  gravel  tests/test_evolving_channel.py's river at twice the supply, width on
          its own law (Xi 0.1, k_w 4.88e-4), 20 steps of 50 yr
  sand    tests/test_dynamic_against_base.py's sand river at twice the supply,
          width on its own law (Xi 0.1), 20 steps of 5 yr
  Y       tests/test_dynamic_confluence.py's sand Y (two tributaries of 6,000
          m3/s into a trunk), supply doubled, 10 steps of 25 yr
Printed per run: steps, parts, seconds; with "compare" whether thalweg,
floodplain, width and depth equal the stored run to the bit, and the largest
absolute difference of each [m].

    PYTHONPATH=src:tests python docs/analysis-scaled-depth/mobile_runs.py write|compare
"""
import os
import sys
import time
import warnings

import numpy as np

from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
import test_evolving_channel as E
import test_dynamic_against_base as D
import test_dynamic_confluence as Yc

warnings.simplefilter("ignore")
mode = sys.argv[1]
HERE = os.path.dirname(os.path.abspath(__file__))


def runs():
    yield "gravel", EvolvingChannelSolver(E._net(2.0), E.GRAVEL, Xi=0.1, k_w=E.K_W_FAST), 20, 50 * E.YR
    r = D.RIVERS["sand"]
    yield "sand", EvolvingChannelSolver(D.net(r, 2.0), r["c"], Xi=0.1,
                                        k_w=D.k_w_for_widening_time(r, 0.07)), 20, 5 * D.YR
    yield "Y", EvolvingChannelSolver(Yc._network(6000.0, 6000.0, 2.0), Yc.SAND, Xi=0.1,
                                     k_w=Yc._k_w(0.07)), 10, 25 * D.YR


for name, s, nt, dt in runs():
    parts, t0 = 0, time.time()
    for _ in range(nt):
        s.evolve(1, dt)
        parts += s.last_substeps
    state = dict(zt=s.z_t, zf=s.z_f, b=s.b, h=s.h)
    path = os.path.join(HERE, "mobile_%s.npz" % name)
    line = "%-6s %d steps in %d parts, %.1f s" % (name, nt, parts, time.time() - t0)
    if mode == "write":
        np.savez(path, **state)
    else:
        with np.load(path) as f:
            bit = all(state[k].tobytes() == f[k].tobytes() for k in state)
            line += "; equal to the bit: %s; largest difference thalweg %.2e, floodplain %.2e, " \
                    "width %.2e, depth %.2e m" % ((bit,) + tuple(
                        np.max(np.abs(state[k] - f[k])) for k in ("zt", "zf", "b", "h")))
    print(line, flush=True)
