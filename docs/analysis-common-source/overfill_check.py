"""
A source that takes one surface past the other: a channel source that fills
the channel above its banks within the step, and a floodplain sink that takes
the floodplain below the thalweg. With no discharge (the sources alone) and
with flow. Printed: what the solver does (parts, cells erased, the bank
height and the stored bed material against the budget).

Run from the worktree root:
    PYTHONPATH=src:tests python docs/analysis-common-source/overfill_check.py
"""

import warnings

import numpy as np

from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
from test_evolving_channel import GRAVEL, K_W_FAST, YR, _net


def run(name, setter, dry, T=100 * YR):
    net = _net()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = EvolvingChannelSolver(net, GRAVEL, Xi=0.1, k_w=K_W_FAST)
        if dry:
            net.set_segment_field(0, "Q", np.zeros(len(s.x[0])))
            net.set_Q_s_0(0.0)
        H0 = float(np.mean(s.z_f - s.z_t))
        setter(net, H0 / (0.5 * T))           # twice the bank height in the step
        before = s.stored_volume()
        try:
            s.evolve(1, T)
        except Exception as err:               # reported, not hidden
            print("%-40s dry=%s: %s: %s" % (name, dry, type(err).__name__, err))
            return
        sup, out = s.boundary_fluxes()
        print("%-40s dry=%s: parts %d, erased %d, cells with no channel %d of %d, "
              "bank height %.4g to %.4g m (start %.4g); store change %.6e m3, "
              "budget at the end state %.6e m3"
              % (name, dry, s.last_substeps, s.last_erased, int(s._closed.sum()), s._n,
                 (s.z_f - s.z_t).min(), (s.z_f - s.z_t).max(), H0,
                 s.stored_volume() - before, T * (sup - out + s.source_volume_rate())))


for dry in (True, False):
    run("channel_source fills the channel", lambda net, r: net.set_channel_source(r), dry)
    run("floodplain_source -r (sink below thalweg)",
        lambda net, r: net.set_floodplain_source(-r), dry)
