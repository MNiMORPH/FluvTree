"""
The evolving-channel solver: thalweg and floodplain as two stores of bed material,
with an exchange by lateral migration (step 1 of docs/DESIGN-evolving-channel.md).

What each test reads is what the mechanism sets: the thalweg and floodplain
elevations and the channel width that the solver holds, the bed material stored in
the valley against what crossed its boundaries, and, at full exchange, the bed of
the existing self-formed solver on the same river.
"""

import warnings

import numpy as np
import pytest

from fluvtree.processes import build_network
from fluvtree.solvers import FiniteVolumeSolver
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
from fluvtree.closures.gravel import GravelClosure

YR = 3.15e7
GRAVEL = GravelClosure(D=0.03)
Q, B, S0 = 100.0, 500.0, 0.005
X = np.linspace(0.0, 100e3, 101)
X_BL = X[-1] + (X[1] - X[0])
QS_EQ = float(GRAVEL.sediment_discharge(Q, S0))


def _net(supply_factor=1.0, valley=B):
    return build_network(
        [[]], [[]], x=[X.copy()], z=[S0 * (X_BL - X)], Q=[np.full(X.size, Q)],
        B=[np.full(X.size, valley)], S0=S0, x_bl=X_BL, z_bl=0.0,
        Q_s_0=supply_factor * QS_EQ)


def test_equilibrium_river_stays_put_and_bankfull():
    rn = _net()
    solver = EvolvingChannelSolver(rn, GRAVEL, Xi=1.0)
    z_f, z_t = solver.z_f.copy(), solver.z_t.copy()
    assert np.allclose(solver.b, GRAVEL.channel_width(Q, S0))
    assert np.allclose(z_f - z_t, GRAVEL.channel_depth(S0))     # bankfull at the start
    solver.evolve(nt=3, dt=100 * YR)
    assert np.allclose(solver.z_f, z_f, atol=1e-8) and np.allclose(solver.z_t, z_t, atol=1e-8)
    assert np.allclose(rn.get_segment_field(0, "thalweg"), z_t, atol=1e-8)
    assert np.allclose(rn.get_segment_field(0, "bank_height"), solver.h, atol=1e-8)


@pytest.mark.parametrize("factor", [2.0, 0.5])
def test_each_step_conserves_bed_material(factor):
    """Backward Euler: the change of bed material stored in the valley over a step
    is the step times what entered at the head less what left at the outlet in the
    new state. The channel width changes during these steps."""
    rn = _net(factor)
    solver = EvolvingChannelSolver(rn, GRAVEL, Xi=1.0)
    dt = 250 * YR
    b_start = solver.b.copy()
    for _ in range(4):
        before = solver.stored_volume()
        solver.evolve(nt=1, dt=dt)
        supplied, leaving = solver.boundary_fluxes()
        change = solver.stored_volume() - before
        assert abs(change) > 1e4
        assert change == pytest.approx(dt * (supplied - leaving), rel=1e-6)
    assert np.max(np.abs(solver.b / b_start - 1)) > 0.2            # the width did change


@pytest.mark.parametrize("factor", [2.0, 0.5])
def test_full_exchange_follows_the_self_formed_solver(factor):
    """With Xi = 1 the channel hands its gains and losses to the floodplain as they
    arise: it stays bankfull, and the valley floor follows the self-formed solver
    (both on backward Euler here) to within about one bank height, while the bed
    changes by tens of meters."""
    rn, rn1 = _net(factor), _net(factor)
    solver = EvolvingChannelSolver(rn, GRAVEL, Xi=1.0)
    case1 = FiniteVolumeSolver(rn1, GRAVEL)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        for _ in range(8):
            solver.evolve(nt=1, dt=250 * YR)
            assert solver.last_iterations <= 8
            case1._zold2 = None                                   # backward Euler
            case1.evolve(nt=1, dt=250 * YR, step_control=False)
    z1 = rn1.get_segment_field(0, "z")
    assert abs(z1[0] - S0 * X_BL) > 30.0                          # a large change
    assert np.max(np.abs(solver.z_f - z1)) < 1.5
    H = solver.z_f - solver.z_t
    assert np.allclose(H, solver.h, rtol=5e-3)                    # bankfull, unasked
    assert np.all(H > 0)


def test_xi_is_required_and_a_valley_filling_channel_is_refused():
    with pytest.raises(TypeError):
        EvolvingChannelSolver(_net(), GRAVEL)                     # no default
    with pytest.raises(ValueError, match="zero or positive"):
        EvolvingChannelSolver(_net(), GRAVEL, Xi=-0.1)
    with pytest.raises(NotImplementedError, match="as wide as its valley"):
        EvolvingChannelSolver(_net(valley=60.0), GRAVEL, Xi=1.0)
