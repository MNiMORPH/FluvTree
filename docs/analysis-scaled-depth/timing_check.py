"""
Cost of the two forms of the hydraulics. Best of five, each form in turn in one
process:
  section     one call of ``_section`` at the state (60 nodes), and with
              ``only_width=True`` (the width law's call) [microseconds]
  step        one ``evolve`` step of 20 yr from the same state on
              tests/test_scaled_depth.py's network (gravel, 60 nodes, one part) [s]
  mobile      the three mobile-bed runs of agreement_check.py (gravel 20 steps
              of 50 yr, sand 20 of 5 yr, sand Y 10 of 25 yr), one each [s]

    PYTHONPATH=src:tests python docs/analysis-scaled-depth/timing_check.py
"""
import time
import timeit
import warnings

import numpy as np

import test_scaled_depth as T
import test_evolving_channel as E
import test_dynamic_against_base as D
import test_dynamic_confluence as Yc
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

warnings.simplefilter("ignore")
print(__doc__)
res = {}
for form in ("plain", "scaled", "plain", "scaled"):
    s = EvolvingChannelSolver(T._network(100.0, 100.0), T.GRAVEL, Xi=0.1, k_w=4.880e-4,
                              hydraulics_form=form)
    s.evolve(1, 20 * T.YR)
    H = s.z_f - s.z_t
    sec = min(timeit.repeat(lambda: s._section(s.h, H, s.b), number=200, repeat=5)) / 200 * 1e6
    wid = min(timeit.repeat(lambda: s._section(s.h, H, s.b, only_width=True),
                            number=200, repeat=5)) / 200 * 1e6
    state = [a.copy() for a in (s.z_t, s.z_f, s.b, s.h)]
    best = np.inf
    for _ in range(5):
        s.z_t, s.z_f, s.b, s.h = (a.copy() for a in state)
        t0 = time.perf_counter()
        s.evolve(1, 20 * T.YR)
        best = min(best, time.perf_counter() - t0)
    r = res.setdefault(form, [np.inf] * 3)
    res[form] = [min(r[0], sec), min(r[1], wid), min(r[2], best)]
for form in ("plain", "scaled"):
    print("%-7s section %7.1f us   only_width %6.1f us   step %.4f s" % (form, *res[form]))

for form in ("plain", "scaled"):
    out = []
    runs = [(EvolvingChannelSolver(E._net(2.0), E.GRAVEL, Xi=0.1, k_w=E.K_W_FAST,
                                   hydraulics_form=form), 20, 50 * E.YR),
            (EvolvingChannelSolver(D.net(D.RIVERS["sand"], 2.0), D.RIVERS["sand"]["c"], Xi=0.1,
                                   k_w=D.k_w_for_widening_time(D.RIVERS["sand"], 0.07),
                                   hydraulics_form=form), 20, 5 * D.YR),
            (EvolvingChannelSolver(Yc._network(6000.0, 6000.0, 2.0), Yc.SAND, Xi=0.1,
                                   k_w=Yc._k_w(0.07), hydraulics_form=form), 10, 25 * D.YR)]
    for s, nt, dt in runs:
        t0 = time.perf_counter()
        s.evolve(nt, dt)
        out.append(time.perf_counter() - t0)
    print("%-7s mobile gravel %.2f s   sand %.2f s   Y %.2f s" % (form, *out))
