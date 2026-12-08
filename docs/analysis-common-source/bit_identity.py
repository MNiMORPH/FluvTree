"""
Runs whose forcing this change does not touch, saved bed by bed, to be run
under the code before the change and after it and compared to the bit:
the finite-volume and diffusion solvers with no source, with uplift, with the
field ``source``, with ``source_sink``, and with ``source`` changed between
steps held constant; the evolving channel with no source (dynamic width and
held width, with flow and at a confluence).

Run from the worktree root, once against each tree of sources:
    PYTHONPATH=<src>:tests python docs/analysis-common-source/bit_identity.py out.npz
"""

import sys
import warnings

import numpy as np

import fluvtree as ft
from fluvtree.processes import build_network
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
from test_evolving_channel import GRAVEL, K_W_FAST, YR, _net

U = 1e-3 / YR
out = {}


def reach():
    x = np.linspace(0.0, 9000.0, 10)
    return build_network([[]], [[]], x=[x], z=[0.001 * (10000.0 - x)], Q=[np.full(10, 50.0)],
                         B=[np.full(10, 200.0)], S0=0.001, x_bl=10000.0, z_bl=0.0)


with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    for confined in (True, False):
        for name, kw, field in (("none", {}, None), ("uplift", dict(uplift=U), None),
                                ("source_sink", dict(source_sink=-0.5 * U), None),
                                ("field", {}, U), ("both", dict(uplift=U), -2 * U)):
            net = reach()
            if field is not None:
                for s in net.segment_ids:
                    net.set_segment_field(s, "source", np.full(10, field))
            p = ft.GravelBed(net, D=0.03, valley_confined=confined, **kw)
            for _ in range(5):
                p.step(200 * YR)
            out["%s-%s" % ("fv" if confined else "diffusion", name)] = \
                np.asarray(net.get_segment_field(0, "z")).copy()

    s = EvolvingChannelSolver(_net(2.0), GRAVEL, Xi=0.1, k_w=K_W_FAST)
    s.evolve(3, 100 * YR)
    out["ec-dynamic"] = np.concatenate([s.z_t, s.z_f, s.b, s.h])

    net = _net(0.5)
    net.set_segment_field(0, "b_engineered", np.full(101, 40.0))
    s = EvolvingChannelSolver(net, GRAVEL, Xi=0.1, width="fixed")
    s.evolve(3, 50 * YR)
    out["ec-fixed"] = np.concatenate([s.z_t, s.z_f, s.b, s.h])

np.savez(sys.argv[1], **out)
print("saved", sorted(out))
