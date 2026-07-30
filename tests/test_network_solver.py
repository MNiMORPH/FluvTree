"""
The power-law nonlinear-diffusion solver, on the shared network.

``NetworkDiffusionSolver`` walks the canonical :class:`RiverNetwork` -- its own
segment fields and topology -- and a transport closure, building no parallel
engine object. These tests pin that it is correct two independent ways:

  1. **Bit-for-bit vs external GRLP** in backward-Euler mode (fixed Picard count),
     on a single chain, a 1-into-1 series, and a multi-tributary confluence: the
     lifted interior stencil, head/outlet boundaries, and conservative confluence
     junction cell reproduce GRLP to float round-off. Needs ``grlp`` (CI skips).
  2. **Analytic steady state**, no external dependency: a network whose channel
     heads' summed sediment supply equals the outlet discharge relaxes to a
     uniform transport-limited slope ``S = S0``. This is the scheme-independent
     physics fixed point and runs without ``grlp``.
"""

import numpy as np
import pytest

from fluvtree.processes import build_network
from alluvial_core import GravelClosure
from alluvial_core._network_solver import NetworkDiffusionSolver


_D = 2000.0
NITER = 3


def _be_config(g):
    """Configure external grlp for backward Euler with a fixed Picard count."""
    g.set_time_integration(1)
    g.set_niter(NITER)


def _chain():
    x = [_D * np.arange(1, 9.0)]
    z = [0.015 * (_D * 9 - x[0])]
    return build_network([[]], [[]], x, z, [10 * np.ones(8)], [100.0 * np.ones(8)],
                         S0=0.015, x_bl=_D * 9, z_bl=0.0)


def _series():
    up, down = [[], [0]], [[1], []]
    x = [_D * np.arange(1, 5.0), _D * np.arange(5, 9.0)]
    z = [0.015 * (_D * 9 - xi) for xi in x]
    Q = [10 * np.ones(4), 10 * np.ones(4)]
    B = [100.0 * np.ones(4), 100.0 * np.ones(4)]
    return build_network(up, down, x, z, Q, B, S0=0.015, x_bl=_D * 9, z_bl=0.0)


def _confluence():
    up = [[], [], [], [], [0, 1], [4, 2], [5, 3]]
    down = [[4], [4], [5], [6], [5], [6], []]
    x = ([_D * np.arange(1, 5.0)] * 4
         + [_D * np.arange(5, 9.0), _D * np.arange(9, 13.0), _D * np.arange(13, 17.0)])
    Q = [5 * np.ones(4)] * 4 + [10 * np.ones(4), 15 * np.ones(4), 20 * np.ones(4)]
    z = [0.015 * (_D * 17 - xi) for xi in x]
    B = [100.0 * np.ones(len(xi)) for xi in x]
    return build_network(up, down, x, z, Q, B, S0=0.015, x_bl=_D * 17, z_bl=0.0)


@pytest.mark.parametrize("maker", [_chain, _series, _confluence],
                         ids=["chain", "series", "confluence"])
def test_backward_euler_matches_external_grlp(maker):
    pytest.importorskip("grlp")
    from fluvtree.processes import GRLPProcess

    rn_ext, rn_new = maker(), maker()
    p_ext = GRLPProcess(rn_ext, configure=_be_config)
    solver = NetworkDiffusionSolver(rn_new, GravelClosure())
    for _ in range(6):
        p_ext.step(3.15e10)
        solver.evolve(nt=1, dt=3.15e10, niter=NITER)
    for s in rn_new.segment_ids:
        assert np.allclose(rn_ext.get_segment_field(s, "z"),
                           rn_new.get_segment_field(s, "z"), rtol=0, atol=1e-9)


def test_steady_state_uniform_slope():
    # 4 heads (Q=5, S0=0.015) sum to the outlet discharge (20), so the
    # transport-limited steady state is a uniform slope S = S0 everywhere.
    rn = _confluence()
    solver = NetworkDiffusionSolver(rn, GravelClosure())
    solver.evolve(nt=400, dt=3.15e11, tol=1e-4)
    for s in rn.segment_ids:
        z = rn.get_segment_field(s, "z")
        x = rn.get_segment_field(s, "x")
        S = -np.diff(z) / np.diff(x)
        assert np.allclose(S, 0.015, rtol=2e-3)
