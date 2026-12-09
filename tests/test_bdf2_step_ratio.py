"""
A step more than 1 + sqrt(2) times the one before it restarts BDF2.

Variable-step BDF2 is zero-stable only for step ratios up to 1 + sqrt(2): beyond it the
history term (z^n - z^{n-1}) is extrapolated with a weight above one. The solver takes
such a step as backward Euler. What each test reads is what that sets:
- the bed after one long step on a reach eroding to base level with no supply, whose
  exact solution never goes below base level (before the restart: 1.25 m below it);
- the time weight of the step, on either side of the limit.
The FiniteVolumeSolver takes the same limit from the engine's weights (with
step_control=False, or a dt changed between calls; its own step control grows a step
by at most 2 times); its tests read the weights its step was solved with.
"""

import numpy as np
import pytest

from fluvtree.processes import build_network
from fluvtree.solvers.diffusion import DiffusionSolver, MAX_BDF2_STEP_RATIO
from fluvtree.solvers.finite_volume import FiniteVolumeSolver
from fluvtree.closures.sand import SandClosure

C = SandClosure(D=5e-4, n=0.035, tau_crit_bank=6.0)
YR = 3.15576e7
X = np.arange(0.0, 50e3 + 1, 1e3)
X_BL = X[-1] + 1e3
DT0 = 20 * YR


def _reach():
    """Twice the equilibrium slope, no supply, base level 0 m."""
    return build_network([[]], [[]], x=[X.copy()], z=[4e-4 * (X_BL - X)],
                         Q=[np.full(X.size, 1000.0)], B=[np.full(X.size, 2000.0)],
                         x_bl=X_BL, z_bl=0.0, Q_s_0=0.0)


def _eroding(width_mode=None):
    """The reach after five steps of DT0."""
    rn = _reach()
    sv = DiffusionSolver(rn, C, width_mode=width_mode)
    for _ in range(5):
        sv.evolve(nt=1, dt=DT0, tol=1e-9, max_iter=500)
    return rn, sv


@pytest.mark.parametrize("width_mode", [None, "capped"])
def test_a_long_step_does_not_carry_the_bed_below_base_level(width_mode):
    # Without the restart, a step 20 times the last left the bed 1.2507 m (no width
    # mode) and 3.6633 m (capped) below base level.
    rn, sv = _eroding(width_mode)
    sv.evolve(nt=1, dt=20 * DT0, tol=1e-9, max_iter=500)
    assert rn.get_segment_field(0, "z").min() >= 0.0


@pytest.mark.parametrize("ratio, a", [(2.4, (1 + 2 * 2.4) / (1 + 2.4)), (2.5, 1.0)])
def test_the_time_weight_on_either_side_of_the_limit(ratio, a):
    assert 2.4 < MAX_BDF2_STEP_RATIO < 2.5
    rn, sv = _eroding()
    sv.evolve(nt=1, dt=ratio * DT0, tol=1e-9, max_iter=500)
    assert np.all(sv.step_weights["a"] == a)


def _fv_long_step(ratio):
    """The FiniteVolumeSolver on the reach: five steps of DT0, then one of ratio
    DT0, each one step; returns the network and the weights that step was solved
    with."""
    rn = _reach()
    sv = FiniteVolumeSolver(rn, C)
    for _ in range(5):
        sv.evolve(nt=1, dt=DT0, tol=1e-9, max_iter=500, step_control=False)
    used, weights = [], sv._bdf2_weights
    sv._bdf2_weights = lambda dt: used.append(weights(dt)) or used[-1]
    sv.evolve(nt=1, dt=ratio * DT0, tol=1e-9, max_iter=500, step_control=False)
    return rn, used


def test_finite_volume_a_long_step_does_not_carry_the_bed_below_base_level():
    # Without the limit, a step 20 times the last left the bed 3.6633 m below base
    # level.
    rn, _ = _fv_long_step(20.0)
    assert rn.get_segment_field(0, "z").min() >= 0.0


@pytest.mark.parametrize("ratio, weights", [
    (2.4, ((1 + 2 * 2.4) / (1 + 2.4), 1 + 2.4, 2.4 ** 2 / (1 + 2.4))),
    (2.5, (1.0, 1.0, 0.0))])
def test_finite_volume_the_time_weights_on_either_side_of_the_limit(ratio, weights):
    _, used = _fv_long_step(ratio)
    assert used == [weights]
