"""The fixed-channel cases of tests/mixed_regime_cases.py built with a floodplain
relief and a flow option: the same set-up as ``mixed_regime_cases.solver``, with
``_floodplain_relief`` given to the constructor (so the start sees it) and
``flow_parts``. Run scripts from the worktree root."""
import os
import sys
import warnings

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
for p in ("src", "tests", os.path.join("docs", "analysis-stage2-benchmark")):
    sys.path.insert(0, os.path.join(ROOT, p))

import mixed_regime_cases as M                      # noqa: E402


def solver(case, dx, floodplain="plain", relief=0.0, flow_parts="divided"):
    from fluvtree.closures.gravel import GravelClosure
    from fluvtree.processes import build_network
    from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
    x = np.arange(0.0, M.LENGTH - 0.5 * dx, dx)
    zt = case.zt(x)
    end = np.array([M.LENGTH])
    nw = build_network([[]], [[]], x=[x], z=[zt + case.H(x)], Q=[np.asarray(case.Q(x), float)],
                       B=[np.asarray(case.B(x), float)], x_bl=M.LENGTH,
                       z_bl=float(case.H(end)[0]), Q_s_0=1.0)
    nw.set_segment_field(0, "b_engineered", np.asarray(case.b(x), float))
    nw.set_segment_field(0, "thalweg", zt)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        f = M.FLOODPLAINS[floodplain]
        s = EvolvingChannelSolver(nw, GravelClosure(D=M.D), Xi=0.1, width="fixed", g=M.G,
                                  floodplain_manning_n=f["n"],
                                  floodplain_interaction="debord" if f["debord"] else None,
                                  water_level="normal" if case.level is None else float(case.level),
                                  flow_parts=flow_parts, _floodplain_relief=relief)
    return s, x
