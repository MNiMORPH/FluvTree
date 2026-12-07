"""
``DiffusionSolver.step_weights``: the per-node time weights of the last step, read-only.

BDF2 conserves a V^{n+1} - b V^n + c V^{n-1} = dt F at every node, not V^{n+1} - V^n =
dt F, so a sediment budget kept from outside a run closes only with the weights the
solver used. Summed over a run (b = a + c):

    V^N - V^0 = sum_k dt_k F_k + sum_k [(1 - a_k) D_k + c_k D_{k-1}],   D_k = V^{k+1} - V^k.

The run here mixes everything that sets the weights: BDF2 at ratios 1, 2 and 1/2, a
restart (ratio 3, above 1 + sqrt(2)), and nodes stepped as backward Euler on a tapered
floor. The test reads the stored volume and the fluxes through the head and outlet,
step by step, and the weights.
"""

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
QS0 = 0.1 * C.sediment_discharge(Q, S_EQ)
DT = 1e11
STEPS = [1, 1, 2, 1, 3, 1, 1]                 # in DT: ratios 1, 2, 1/2, 3, 1/3, 1


def _solver():
    z0 = S_EQ * (X_BL - X)
    rn = build_network([[]], [[]], x=[X.copy()], z=[z0.copy()], Q=[np.full(X.size, Q)],
                       B=[np.full(X.size, 1.0e6)], S0=S_EQ, x_bl=X_BL, z_bl=0.0,
                       Q_s_0=QS0)
    rn.set_segment_field(0, "z_floor", np.where(X < 100e3, z0 - 3.0, z0 - 1000.0))
    return rn, DiffusionSolver(rn, C, width_mode="capped", floor_scale=1.0)


def test_a_run_budget_closes_with_the_step_weights():
    rn, sv = _solver()
    assert sv.step_weights is None
    A = (1.0 - C.lambda_p) * sv._node_area           # volume per meter of bed
    outlet = sv._fd[sv._fu >= 0] < 0
    V0 = V = A * rn.get_segment_field(0, "z")
    D_prev = np.zeros_like(V)
    flux_sum = correction = 0.0
    restarted = mixed = False
    for k in STEPS:
        sv.evolve(nt=1, dt=k * DT, tol=1e-11, max_iter=3000)
        V1 = A * rn.get_segment_field(0, "z")
        wt = sv.step_weights
        export = float(np.sum(sv.face_state()["Q_s"][outlet]))
        flux_sum += k * DT * (QS0 - export)
        D = V1 - V
        correction += float(np.sum((1.0 - wt["a"]) * D + wt["c"] * D_prev))
        restarted |= bool(np.all(wt["a"] == 1.0) and np.all(wt["c"] == 0.0))
        mixed |= bool(np.any(wt["a"] == 1.0) and np.any(wt["a"] != 1.0))
        V, D_prev = V1, D
    assert restarted and mixed                       # the run exercises both
    gap = float(np.sum(V - V0)) - flux_sum            # what V^N - V^0 = sum dt F misses
    throughput = sum(STEPS) * DT * QS0
    assert abs(gap) > 1e-4 * throughput               # the weights matter here
    assert gap - correction == pytest.approx(0.0, abs=1e-9 * throughput)


def test_step_weights_are_read_only():
    rn, sv = _solver()
    sv.evolve(nt=1, dt=DT, tol=1e-9, max_iter=500)
    with pytest.raises(AttributeError):
        sv.step_weights = {}
    sv.step_weights["a"][:] = -7.0
    assert np.all(sv.step_weights["a"] == 1.0)       # the first step is Euler
