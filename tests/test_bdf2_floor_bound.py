"""
BDF2 against the tapered bedrock floor (cover factor g = 1 - exp(-h / H)).

BDF2's history term keeps moving a node whose outflow has shut off: with no flux in or
out, z^{n+1} - z^n = (1/3)(z^n - z^{n-1}), so a node that reached the floor on a big
step kept cutting below it (1.33 m in 20 steps here before the fix). The solver now
steps such nodes as backward Euler. What each test reads is what that sets:
- the bed against the floor, node by node, at convergence;
- the step's storage change with the per-node time weights actually used, against the
  fluxes through the head and the outlet (the mixed Euler/BDF2 step must conserve);
- the time weights where the floor is never reached (BDF2 kept, 3/2 everywhere);
- that Newton alone converges every step on the floor (the engine's line search on the
  residual's 2-norm; on its largest row it stopped at 1.87 m on the fifth step).
"""

import warnings

import numpy as np
import pytest

from fluvtree.processes import build_network
from fluvtree.solvers.diffusion import DiffusionSolver
from fluvtree.closures.sand import SandClosure

C = SandClosure(D=0.5e-3, n=0.035, tau_crit_bank=6.0)
Q = 12000.0
X = np.arange(0.0, 200e3 + 1.0, 2e3)
X_BL = X[-1] + 2e3
S_EQ = 1.5e-4
QS_EQ = C.sediment_discharge(Q, S_EQ)
UP = X < 100e3
H = 1.0
DT = 1e11


def _solver(depth, Q_s_0):
    z0 = S_EQ * (X_BL - X)
    floor = np.where(UP, z0 - depth, z0 - 1000.0)
    rn = build_network([[]], [[]], x=[X.copy()], z=[z0.copy()], Q=[np.full(X.size, Q)],
                       B=[np.full(X.size, 1.0e6)], S0=S_EQ, x_bl=X_BL, z_bl=0.0,
                       Q_s_0=Q_s_0)
    rn.set_segment_field(0, "z_floor", floor.copy())
    return rn, DiffusionSolver(rn, C, width_mode="capped", floor_scale=H), floor


def test_bdf2_does_not_carry_a_starved_node_below_the_floor():
    # Without the fix: min cover -0.8447 m after step 2, -1.3253 m by step 11.
    rn, sv, floor = _solver(3.0, 0.0)
    for _ in range(6):
        sv.evolve(nt=1, dt=DT, tol=1e-10, max_iter=500)
        h = rn.get_segment_field(0, "z") - floor
        assert h.min() >= -1e-8


def test_mixed_euler_bdf2_step_conserves_with_its_own_weights():
    Qs0 = 0.1 * QS_EQ
    rn, sv, floor = _solver(3.0, Qs0)
    A = (1.0 - C.lambda_p) * sv._node_area
    outf = sv._fd[sv._fu >= 0] < 0
    zm = zn = rn.get_segment_field(0, "z").copy()
    fired = 0
    for _ in range(5):
        sv.evolve(nt=1, dt=DT, tol=1e-11, max_iter=3000)
        z1 = rn.get_segment_field(0, "z").copy()
        wt = sv._step_weights
        fired += int(np.sum(wt["a"] == 1.0) < z1.size and np.any(wt["a"] == 1.0))
        export = float(np.sum(sv.face_state()["Q_s"][outf]))
        lhs = np.sum(A * (wt["a"] * z1 - wt["b"] * zn + wt["c"] * zm))
        assert lhs == pytest.approx(DT * (Qs0 - export), rel=1e-9)
        assert (z1 - floor).min() >= -1e-8
        zm, zn = zn, z1
    assert fired >= 1                     # some steps did mix Euler and BDF2 nodes


def test_bdf2_kept_where_the_floor_is_not_reached():
    rn, sv, floor = _solver(30.0, 0.5 * QS_EQ)
    for _ in range(3):
        sv.evolve(nt=1, dt=3e10, tol=1e-10, max_iter=500)
    assert np.all(sv._step_weights["a"] == 1.5)
    assert np.all(sv._step_weights["c"] == 0.5)


def test_newton_converges_on_the_floor():
    rn, sv, floor = _solver(3.0, 0.1 * QS_EQ)
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)    # "did not converge"
        for _ in range(5):
            sv.evolve(nt=1, dt=DT, tol=1e-10, max_iter=500, iteration="newton")
            assert (rn.get_segment_field(0, "z") - floor).min() >= -1e-8
