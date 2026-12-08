"""
The budget of the evolving channel with sources and flow: over each part of a
step, the change of the bed material stored in the valley against the part's
length times (supplied at the head - leaving at the outlet + brought by the
sources), each at the state at the end of the part (backward Euler). Summed
over the parts of each step, as in test_each_step_conserves_bed_material
(tests/test_evolving_channel.py), with its tolerance: each part converged to
1e-6 m of residual in every cell.

Run from the worktree root:
    PYTHONPATH=src:tests python docs/analysis-common-source/budget_check.py
"""

import warnings

import numpy as np

from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
from test_evolving_channel import GRAVEL, YR, _net

U = 1e-3 / YR


def run(setter, source_rate=None, Xi=0.1, k_w=1e-4, factor=1.0, dt=250 * YR, steps=4):
    net = _net(factor)
    s = EvolvingChannelSolver(net, GRAVEL, Xi=Xi, k_w=k_w)
    setter(net)
    budget = [0.0]
    finish = s._finish_step

    def finished():
        finish()
        supplied, leaving = s.boundary_fluxes()
        budget[0] += s.last_substep_lengths[-1] * (supplied - leaving + s.source_volume_rate())
    s._finish_step = finished
    rows = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for _ in range(steps):
            before, budget[0] = s.stored_volume(), 0.0
            s.evolve(nt=1, dt=dt, source_rate=source_rate)
            change = s.stored_volume() - before
            bound = s.last_substeps * 1e-6 * (1 - s.lambda_p) * np.sum(s._Bn * s._Lcell)
            rows.append((change, budget[0], abs(change - budget[0]), bound, s.last_substeps,
                         dt * s.source_volume_rate()))
    return rows


cases = {
    "source U by width": (lambda net: net.set_source(U), None),
    "source -U (sink) by width": (lambda net: net.set_source(-U), None),
    "source U, channel_fraction 0.8": (lambda net: net.set_source(U, channel_fraction=0.8), None),
    "channel_source U, floodplain_source -U": (
        lambda net: (net.set_channel_source(U), net.set_floodplain_source(-U)), None),
    "uplift U (source_rate)": (lambda net: None, U),
}
for name, (setter, rate) in cases.items():
    print(name)
    for change, budget, miss, bound, parts, by_sources in run(setter, rate):
        print("   change %.6e m3, budget %.6e m3 (sources %.6e), |miss| %.3e, bound %.3e, "
              "relative %.2e, parts %d" % (change, budget, by_sources, miss, bound,
                                           miss / abs(change), parts))
