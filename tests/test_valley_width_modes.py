"""
The valley-width modes of the diffusion solver: flow filling the valley wall to
wall (``width_mode="valley"``) and a self-formed channel capped by the valley walls
(``width_mode="capped"``), on the conservative face-flux assembly.

What each test reads is the quantity the mechanism sets:
- conservation: the change in stored sediment volume over a step against the
  sediment fluxes through the head and the outlet in that step;
- steady state: the sediment flux on every face, which must equal the supply, and
  the slope, which must invert the face's own transport law;
- the regime: which faces are wall-bound, against the reach's valley width.
"""

import numpy as np
import pytest

from fluvtree.processes import build_network
from fluvtree.solvers.diffusion import DiffusionSolver
from fluvtree.closures.sand import SandClosure

D, N, TAU = 0.5e-3, 0.035, 6.0
Q = 12000.0
X = np.arange(0.0, 200e3 + 1.0, 2e3)
X_BL = X[-1] + 2e3


def _closure():
    return SandClosure(D=D, n=N, tau_crit_bank=TAU)


def _solver(B, Q_s_0, width_mode, S_init=1.5e-4):
    rn = build_network(
        [[]], [[]], x=[X.copy()], z=[S_init * (X_BL - X)],
        Q=[np.full(X.size, Q)], B=[np.asarray(B, float).copy()],
        S0=S_init, x_bl=X_BL, z_bl=0.0, Q_s_0=Q_s_0)
    return rn, DiffusionSolver(rn, _closure(), width_mode=width_mode)


def _to_steady(solver):
    for _ in range(40):
        solver.evolve(nt=10, dt=3e11, tol=1e-9, max_iter=200)


def test_wall_bound_steady_state_inverts_the_fixed_width_law():
    c = _closure()
    B = np.full(X.size, 1500.0)
    S_target = 1.5e-4
    Q_s_0 = c.sediment_discharge_fixed_width(Q, S_target, 1500.0)
    rn, solver = _solver(B, Q_s_0, "valley", S_init=1.0e-4)
    _to_steady(solver)
    st = solver.face_state()
    assert np.allclose(st["Q_s"], Q_s_0, rtol=1e-6)
    assert np.allclose(st["S"], S_target, rtol=1e-5)


def test_capped_on_a_wide_valley_is_the_self_formed_channel():
    c = _closure()
    S_target = 1.5e-4
    B = np.full(X.size, 1.0e6)                     # walls never reached
    Q_s_0 = c.sediment_discharge(Q, S_target)
    rn, solver = _solver(B, Q_s_0, "capped", S_init=1.0e-4)
    _to_steady(solver)
    st = solver.face_state()
    assert not st["wall_bound"].any()
    assert np.allclose(st["Q_s"], Q_s_0, rtol=1e-6)
    assert np.allclose(st["S"], S_target, rtol=1e-5)


def test_capped_switches_regime_along_the_valley():
    # Narrow valley upstream (wall-bound), wide downstream (self-formed): one
    # supply, two slopes, each the inverse of its own reach's law.
    c = _closure()
    B = np.where(X < 100e3, 1500.0, 1.0e6)
    S_wall = 1.5e-4
    Q_s_0 = c.sediment_discharge_fixed_width(Q, S_wall, 1500.0)
    S_free = (Q_s_0 / (c.k_Qs * Q)) ** (1 / c.p)
    assert c.channel_width(Q, S_wall) > 1500.0      # upstream really is wall-bound
    assert c.channel_width(Q, S_free) < 1.0e6       # downstream really is free
    rn, solver = _solver(B, Q_s_0, "capped")
    _to_steady(solver)
    st = solver.face_state()
    assert np.allclose(st["Q_s"], Q_s_0, rtol=1e-6)
    Bv = st["B_valley"]
    narrow, wide = Bv == 1500.0, Bv == 1.0e6
    assert st["wall_bound"][narrow].all() and not st["wall_bound"][wide].any()
    assert np.allclose(st["S"][narrow], S_wall, rtol=1e-5)
    assert np.allclose(st["S"][wide], S_free, rtol=1e-5)
    assert S_wall < S_free     # the confined flow carries the load on a lower slope


@pytest.mark.parametrize("mode", ["valley", "capped"])
def test_one_step_conserves_sediment_across_a_regime_switch(mode):
    c = _closure()
    B = np.where(X < 100e3, 1500.0, 20000.0)
    Q_s_0 = 3.0 * c.sediment_discharge_fixed_width(Q, 1.5e-4, 1500.0)
    rn, solver = _solver(B, Q_s_0, mode)
    z0 = rn.get_segment_field(0, "z").copy()
    dt = 3e9
    solver.evolve(nt=1, dt=dt, tol=1e-12, max_iter=500)  # first step: backward Euler
    z1 = rn.get_segment_field(0, "z")
    st = solver.face_state()
    Qs_out = st["Q_s"][-1]                                  # the outlet face
    # storage length of each node, from the grid alone: half the spacing to each
    # neighbor, a full first spacing at the head (the ghost half-cell), and half
    # the base-level distance at the outlet
    Lnode = np.empty(X.size)
    Lnode[1:-1] = 0.5 * (X[2:] - X[:-2])
    Lnode[0] = X[1] - X[0]
    Lnode[-1] = 0.5 * (X[-1] - X[-2]) + 0.5 * (X_BL - X[-1])
    dV = np.sum((1.0 - c.lambda_p) * B * Lnode * (z1 - z0))
    assert dV == pytest.approx(dt * (Q_s_0 - Qs_out), rel=1e-8)
    assert dV != pytest.approx(0.0)                         # the step did something


def test_width_mode_must_be_known():
    rn = build_network([[]], [[]], x=[X.copy()], z=[1e-4 * (X_BL - X)],
                       Q=[np.full(X.size, Q)], B=[np.full(X.size, 1e3)],
                       S0=1e-4, x_bl=X_BL, z_bl=0.0)
    with pytest.raises(ValueError):
        DiffusionSolver(rn, _closure(), width_mode="walls")


def test_a_closure_with_no_fixed_width_law_refuses_a_width_mode():
    # (merge: the gravel closure now has a fixed-width law, Wickert and Schildgen
    # 2019, so the refusal is tested on the base closure, which has none)
    from fluvtree.closures.base import TransportClosure
    from fluvtree.closures.gravel import GravelClosure
    rn = build_network([[]], [[]], x=[X.copy()], z=[1e-3 * (X_BL - X)],
                       Q=[np.full(X.size, 100.)], B=[np.full(X.size, 1e3)],
                       S0=1e-3, x_bl=X_BL, z_bl=0.0)
    with pytest.raises(NotImplementedError):
        DiffusionSolver(rn, TransportClosure(), width_mode="capped")
    assert DiffusionSolver(rn, GravelClosure(D=0.02),
                           width_mode="capped").width_mode == "capped"


def test_sandbed_process_passes_width_mode_to_its_solver():
    from fluvtree.processes.alluvial import SandBed
    c = _closure()
    B = np.full(X.size, 1500.0)
    Q_s_0 = c.sediment_discharge_fixed_width(Q, 1.5e-4, 1500.0)
    rn, direct = _solver(B, Q_s_0, "valley")
    rn2, _ = _solver(B, Q_s_0, "valley")
    proc = SandBed(rn2, D=D, n=N, tau_crit_bank=TAU, width_mode="valley", tol=1e-9)
    assert proc.solver.width_mode == "valley"
    direct.evolve(nt=3, dt=3e10, tol=1e-9)
    proc.step(3e10, nt=3)
    assert np.array_equal(rn.get_segment_field(0, "z"), rn2.get_segment_field(0, "z"))
