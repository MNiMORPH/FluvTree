"""
The finite-volume solver: channels confined by their valley, on any closure.

What each test reads is the quantity the mechanism sets:
- conservation: the change in stored sediment volume over a step, computed from the
  grid alone (width x cell length x bed change), against the sediment that crossed
  the head and the outlet in that step;
- steady state: the sediment flux on every face, which must equal the supply, and
  the slope, which must invert the face's own transport law at the face's own width;
- the regime: which faces are wall-bound, against the reach's valley width;
- the two solvers: the bed itself, node by node.
"""

import warnings

import numpy as np
import pytest

from fluvtree.processes import build_network
from fluvtree.solvers import DiffusionSolver, FiniteVolumeSolver
from fluvtree.closures.gravel import GravelClosure
from fluvtree.closures.sand import SandClosure

YR = 3.15e7
Q = 12000.0
X = np.arange(0.0, 200e3 + 1.0, 2e3)
X_BL = X[-1] + 2e3
SAND = SandClosure(D=0.5e-3, n=0.035, tau_crit_bank=6.0)


def _reach(closure, B, Q_s_0, S_init=1.5e-4, Q_reach=Q, **solver_kwargs):
    rn = build_network(
        [[]], [[]], x=[X.copy()], z=[S_init * (X_BL - X)],
        Q=[np.full(X.size, Q_reach)], B=[np.asarray(B, float) + np.zeros(X.size)],
        S0=S_init, x_bl=X_BL, z_bl=0.0, Q_s_0=Q_s_0)
    return rn, FiniteVolumeSolver(rn, closure, **solver_kwargs)


def _cell_lengths():
    """Storage length of each node of the single reach, from the grid alone: half
    the spacing to each neighbor, a full first spacing at the head (the ghost
    half-cell), and half the base-level distance at the outlet."""
    L = np.empty(X.size)
    L[1:-1] = 0.5 * (X[2:] - X[:-2])
    L[0] = X[1] - X[0]
    L[-1] = 0.5 * (X[-1] - X[-2]) + 0.5 * (X_BL - X[-1])
    return L


def _to_steady(solver, dt=3e11):
    for _ in range(40):
        solver.evolve(nt=10, dt=dt)


# --------------------------------------------------------------------------- #
# Conservation
# --------------------------------------------------------------------------- #

def test_first_step_conserves_sediment_across_a_regime_switch():
    B = np.where(X < 100e3, 1500.0, 20000.0)
    Q_s_0 = 3.0 * SAND.sediment_discharge_fixed_width(Q, 1.5e-4, 1500.0)
    rn, solver = _reach(SAND, B, Q_s_0)
    z0 = rn.get_segment_field(0, "z").copy()
    dt = 3e9
    solver.evolve(nt=1, dt=dt, tol=1e-9)                # first step: backward Euler
    z1 = rn.get_segment_field(0, "z")
    st = solver.face_state()
    assert st["wall_bound"].any() and not st["wall_bound"].all()   # both regimes
    dV = np.sum((1.0 - SAND.lambda_p) * B * _cell_lengths() * (z1 - z0))
    assert dV == pytest.approx(dt * (Q_s_0 - st["Q_s"][-1]), rel=1e-9)


def test_bdf2_step_conserves_sediment():
    """Second step, uniform dt: (3/2) V2 - 2 V1 + (1/2) V0 = dt (in - out)."""
    B = np.where(X < 100e3, 1500.0, 20000.0)
    Q_s_0 = 3.0 * SAND.sediment_discharge_fixed_width(Q, 1.5e-4, 1500.0)
    rn, solver = _reach(SAND, B, Q_s_0)
    dt = 3e9
    z = [rn.get_segment_field(0, "z").copy()]
    for _ in range(2):
        solver.evolve(nt=1, dt=dt, tol=1e-9)
        z.append(rn.get_segment_field(0, "z").copy())
    store = (1.0 - SAND.lambda_p) * B * _cell_lengths()
    lhs = np.sum(store * (1.5 * z[2] - 2.0 * z[1] + 0.5 * z[0]))
    assert lhs == pytest.approx(dt * (Q_s_0 - solver.face_state()["Q_s"][-1]),
                                rel=1e-9)


QT, QM, BT, BM = 6000.0, 12000.0, 1500.0, 3000.0
XT = np.arange(0.0, 60e3 + 1.0, 2e3)        # tributaries: last node at 60 km
XM = np.arange(61e3, 200e3 + 1.0, 2e3)      # trunk from 61 km (1 km junction gap)
XM_BL = XM[-1] + 2e3


def _confluence(z_scale=1.0):
    S_eq = 1.5e-4
    zm = S_eq * (XM_BL - XM) * z_scale
    zt = zm[0] + S_eq * (XM[0] - XT) * z_scale
    Q_s_head = float(SAND.sediment_discharge(QT, S_eq))
    rn = build_network(
        [[], [], [0, 1]], [[2], [2], []], x=[XT.copy(), XT.copy(), XM.copy()],
        z=[zt.copy(), zt.copy(), zm.copy()],
        Q=[np.full(XT.size, QT)] * 2 + [np.full(XM.size, QM)],
        B=[np.full(XT.size, BT)] * 2 + [np.full(XM.size, BM)],
        S0=S_eq, x_bl=XM_BL, z_bl=0.0, Q_s_0=Q_s_head)
    return rn, FiniteVolumeSolver(rn, SAND), Q_s_head


def _confluence_storage_areas():
    """Storage area (width x length) per node in solver order (tributary 0,
    tributary 1, trunk), from the grid alone; the node below the confluence carries
    GRLP's junction land area."""
    gap = XM[0] - XT[-1]
    at = np.empty(XT.size)
    at[1:-1] = BT * 0.5 * (XT[2:] - XT[:-2])
    at[0] = BT * (XT[1] - XT[0])
    at[-1] = BT * 0.5 * ((XT[-1] - XT[-2]) + gap)
    am = np.empty(XM.size)
    am[1:-1] = BM * 0.5 * (XM[2:] - XM[:-2])
    am[0] = 2 * (0.5 * gap * BT) + 0.5 * (XM[1] - XM[0]) * BM
    am[-1] = BM * (0.5 * (XM[-1] - XM[-2]) + 0.5 * (XM_BL - XM[-1]))
    return np.r_[at, at, am]


def test_first_step_conserves_sediment_through_a_confluence():
    rn, solver, Q_s_head = _confluence(z_scale=0.6)     # under-steep: it aggrades
    z0 = np.concatenate([rn.get_segment_field(s, "z") for s in (0, 1, 2)])
    dt = 3e9
    solver.evolve(nt=1, dt=dt, tol=1e-9)
    z1 = np.concatenate([rn.get_segment_field(s, "z") for s in (0, 1, 2)])
    dV = np.sum((1.0 - SAND.lambda_p) * _confluence_storage_areas() * (z1 - z0))
    Qs_out = solver.face_state()["Q_s"][-1]
    assert abs(dV) > 1e3                                 # a real step
    assert dV == pytest.approx(dt * (2 * Q_s_head - Qs_out), rel=1e-9)


def test_steady_fluxes_sum_at_the_confluence():
    rn, solver, Q_s_head = _confluence()
    _to_steady(solver)
    st = solver.face_state()
    trunk = st["Q"] == QM
    assert np.allclose(st["Q_s"][~trunk], Q_s_head, rtol=1e-6)
    assert np.allclose(st["Q_s"][trunk], 2 * Q_s_head, rtol=1e-6)


def _switched_off_tributary():
    """Tributary 1 is "off": Q = 0 and no supply at its head (S0 = 0). The active
    branch starts under-steep, so the step does real work. The off branch stands
    10 m above the junction, so its junction face stays downhill even as the
    junction aggrades: any water wrongly given to that face would move sediment."""
    S_eq = 1.5e-4
    zm = 0.6 * S_eq * (XM_BL - XM)
    zt = zm[0] + 0.6 * S_eq * (XM[0] - XT)
    return build_network(
        [[], [], [0, 1]], [[2], [2], []], x=[XT.copy(), XT.copy(), XM.copy()],
        z=[zt.copy(), zt + 10.0, zm.copy()],
        Q=[np.full(XT.size, QT), np.zeros(XT.size), np.full(XM.size, QT)],
        B=[np.full(XT.size, BT)] * 2 + [np.full(XM.size, BM)],
        S0=[S_eq, 0.0], x_bl=XM_BL, z_bl=0.0)


def test_switched_off_tributary_carries_nothing_and_stays_put():
    rn = _switched_off_tributary()
    with pytest.warns(UserWarning, match="carries no water"):
        solver = FiniteVolumeSolver(rn, SAND)
    z_off = rn.get_segment_field(1, "z").copy()
    z0 = np.concatenate([rn.get_segment_field(s, "z").copy() for s in (0, 1, 2)])
    dt = 3e10
    solver.evolve(nt=1, dt=dt, tol=1e-9)
    z1 = np.concatenate([rn.get_segment_field(s, "z") for s in (0, 1, 2)])
    assert np.allclose(rn.get_segment_field(1, "z"), z_off, rtol=0, atol=1e-9)
    st = solver.face_state()
    off = (st["upstream_node"] >= XT.size) & (st["upstream_node"] < 2 * XT.size)
    assert off.sum() == XT.size and np.all(st["Q_s"][off] == 0.0)
    supply = float(SAND.sediment_discharge_fixed_width(
        QT, 1.5e-4, min(BT, SAND.channel_width(QT, 1.5e-4))))
    dV = np.sum((1.0 - SAND.lambda_p) * _confluence_storage_areas() * (z1 - z0))
    assert abs(dV) > 1e3
    assert dV == pytest.approx(dt * (supply - st["Q_s"][-1]), rel=1e-8)


def test_no_warning_when_every_branch_carries_water():
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        _confluence()


# --------------------------------------------------------------------------- #
# Steady states: each face inverts its own law at its own width
# --------------------------------------------------------------------------- #

def test_wall_bound_sand_steady_state_inverts_the_fixed_width_law():
    S_target, B = 1.5e-4, 1500.0
    assert SAND.channel_width(Q, S_target) > B           # really wall-bound
    Q_s_0 = SAND.sediment_discharge_fixed_width(Q, S_target, B)
    rn, solver = _reach(SAND, B, Q_s_0, S_init=1.0e-4)
    _to_steady(solver)
    st = solver.face_state()
    assert st["wall_bound"].all()
    assert np.allclose(st["b"], B)
    assert np.allclose(st["Q_s"], Q_s_0, rtol=1e-6)
    assert np.allclose(st["S"], S_target, rtol=1e-5)


def test_confined_on_a_wide_valley_is_the_self_formed_channel():
    S_target = 1.5e-4
    Q_s_0 = SAND.sediment_discharge(Q, S_target)
    rn, solver = _reach(SAND, 1.0e6, Q_s_0, S_init=1.0e-4)
    _to_steady(solver)
    st = solver.face_state()
    assert not st["wall_bound"].any()
    assert np.allclose(st["b"], SAND.channel_width(Q, S_target), rtol=1e-5)
    assert np.allclose(st["Q_s"], Q_s_0, rtol=1e-6)
    assert np.allclose(st["S"], S_target, rtol=1e-5)


def test_regime_switches_along_the_valley_and_is_written_to_the_network():
    # Narrow valley upstream (wall-bound), wide downstream (self-formed): one
    # supply, two slopes, each the inverse of its own reach's law.
    B = np.where(X < 100e3, 1500.0, 1.0e6)
    S_wall = 1.5e-4
    Q_s_0 = SAND.sediment_discharge_fixed_width(Q, S_wall, 1500.0)
    S_free = (Q_s_0 / (SAND.k_Qs * Q)) ** (1 / SAND.p)
    assert SAND.channel_width(Q, S_wall) > 1500.0
    assert SAND.channel_width(Q, S_free) < 1.0e6
    rn, solver = _reach(SAND, B, Q_s_0)
    _to_steady(solver)
    st = solver.face_state()
    assert np.allclose(st["Q_s"], Q_s_0, rtol=1e-6)
    narrow, wide = st["B_valley"] == 1500.0, st["B_valley"] == 1.0e6
    assert st["wall_bound"][narrow].all() and not st["wall_bound"][wide].any()
    assert np.allclose(st["S"][narrow], S_wall, rtol=1e-5)
    assert np.allclose(st["S"][wide], S_free, rtol=1e-5)
    assert S_wall < S_free     # the confined flow carries the load on a lower slope
    # the network fields: each node carries its downstream face
    b, wall_bound = rn.get_segment_field(0, "b"), rn.get_segment_field(0, "wall_bound")
    assert np.array_equal(b, st["b"]) and np.array_equal(wall_bound, st["wall_bound"])
    assert np.all(b <= st["B_valley"])                   # never wider than the valley


def test_wall_bound_gravel_steady_state_inverts_the_fixed_width_law():
    gravel = GravelClosure(D=0.02)
    Qg, S_target, B = 100.0, 0.005, 60.0
    assert gravel.channel_width(Qg, S_target) > B        # really wall-bound
    Q_s_0 = gravel.sediment_discharge_fixed_width(Qg, S_target, B)
    rn, solver = _reach(gravel, B, Q_s_0, S_init=0.004, Q_reach=Qg)
    _to_steady(solver, dt=3e9)
    st = solver.face_state()
    assert st["wall_bound"].all()
    assert np.allclose(st["Q_s"], Q_s_0, rtol=1e-6)
    assert np.allclose(st["S"], S_target, rtol=1e-5)


def test_engineered_gravel_channel_with_no_supply_stops_at_the_threshold_slope():
    """A gravel bed in a channel of engineered width that receives nothing lowers
    its slope until the bed stops moving: the threshold slope of Wickert and
    Schildgen (2019), Eq. 42. (A self-formed channel would instead narrow and keep
    moving gravel, so the width must be engineered for the threshold to hold.)"""
    gravel = GravelClosure(D=0.02)
    Qg, B = 100.0, 60.0
    S_c = (gravel.tau_star_c * gravel.R * gravel.g ** 0.3 * gravel.D ** 0.9
           * B ** 0.6 / (0.17 ** 0.6 * Qg ** 0.6)) ** (10 / 7.0)
    assert gravel.shields_stress_fixed_width(Qg, S_c, B) == pytest.approx(
        gravel.tau_star_c)
    rn = build_network(
        [[]], [[]], x=[X.copy()], z=[2.0 * S_c * (X_BL - X)],
        Q=[np.full(X.size, Qg)], B=[np.full(X.size, B)], S0=2.0 * S_c, x_bl=X_BL,
        z_bl=0.0, Q_s_0=0.0)
    rn.set_segment_field(0, "b_engineered", np.full(X.size, B))
    solver = FiniteVolumeSolver(rn, gravel)
    for _ in range(60):
        solver.evolve(nt=10, dt=3e10)
    st = solver.face_state()
    assert np.all(st["S"] >= S_c * (1 - 1e-9))           # it never undershoots
    assert np.all(st["S"] <= S_c * (1 + 1e-3))           # and has arrived from above
    assert np.all(st["Q_s"] <= 1e-6 * gravel.sediment_discharge_fixed_width(
        Qg, 2.0 * S_c, B))


# --------------------------------------------------------------------------- #
# The switch, the imposed width, adverse slopes
# --------------------------------------------------------------------------- #

def test_unconfined_ignores_the_valley_walls():
    S_target, B = 1.5e-4, 1500.0
    Q_s_0 = SAND.sediment_discharge(Q, S_target)
    rn, solver = _reach(SAND, B, Q_s_0, S_init=1.0e-4, valley_confined=False)
    _to_steady(solver)
    st = solver.face_state()
    assert not st["wall_bound"].any()
    assert np.all(st["b"] > B)                           # wider than its valley
    assert np.allclose(st["S"], S_target, rtol=1e-5)     # the self-formed slope


def test_engineered_channel_width_sets_the_transport_width():
    S_target, B, b_engineered = 1.5e-4, 1500.0, 900.0
    Q_s_0 = SAND.sediment_discharge_fixed_width(Q, S_target, b_engineered)
    rn = build_network(
        [[]], [[]], x=[X.copy()], z=[1.0e-4 * (X_BL - X)], Q=[np.full(X.size, Q)],
        B=[np.full(X.size, B)], S0=1.0e-4, x_bl=X_BL, z_bl=0.0, Q_s_0=Q_s_0)
    rn.set_segment_field(0, "b_engineered", np.full(X.size, b_engineered))
    solver = FiniteVolumeSolver(rn, SAND)
    _to_steady(solver)
    st = solver.face_state()
    assert np.allclose(st["b"], b_engineered) and not st["wall_bound"].any()
    assert np.allclose(st["S"], S_target, rtol=1e-5)


def test_no_sediment_moves_up_an_adverse_slope():
    # a sill: the bed rises downstream over one cell
    Q_s_0 = SAND.sediment_discharge(Q, 1.5e-4)
    rn, solver = _reach(SAND, 1.0e6, Q_s_0)
    z = rn.get_segment_field(0, "z").copy()
    z[50:] += 5.0
    rn.set_segment_field(0, "z", z)
    dt = 3e8
    solver.evolve(nt=1, dt=dt, tol=1e-9)                # first step: backward Euler
    z1 = rn.get_segment_field(0, "z")
    st = solver.face_state()
    sill = st["S"] < 0
    assert sill.sum() == 1 and st["upstream_node"][sill][0] == 49   # still a sill
    assert st["Q_s"][sill][0] == 0.0
    # the cell behind the sill keeps everything that enters it, and the cell on the
    # sill gives nothing back upstream: each cell's storage change, from the grid,
    # against the fluxes through its other face
    store = (1.0 - SAND.lambda_p) * 1.0e6 * _cell_lengths()
    into_pool = st["Q_s"][st["upstream_node"] == 48][0]
    off_sill = st["Q_s"][st["upstream_node"] == 50][0]
    assert into_pool > 0 and off_sill > 0
    assert store[49] * (z1[49] - z[49]) == pytest.approx(dt * into_pool, rel=1e-9)
    assert store[50] * (z1[50] - z[50]) == pytest.approx(-dt * off_sill, rel=1e-9)


# --------------------------------------------------------------------------- #
# The solve itself
# --------------------------------------------------------------------------- #

def test_newton_converges_in_a_few_iterations_when_wall_bound():
    """The tangent of the flux, not the line through the origin: a long step on a
    wall-bound sand river (slope exponent 1.65) converges in a handful of
    iterations."""
    Q_s_0 = 2.0 * SAND.sediment_discharge_fixed_width(Q, 1.5e-4, 1200.0)
    rn, solver = _reach(SAND, 1200.0, Q_s_0)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        for _ in range(5):
            solver.evolve(nt=1, dt=500 * YR)
            assert solver.last_iterations <= 5


def test_agrees_with_the_diffusion_solver_away_from_the_head():
    """Both solvers on the same self-formed river. They discretize the same
    equation, so the beds agree; the head supply is applied differently (a flux
    into the first cell here, a ghost-node slope there), which shows over the first
    few cells while the profile is adjusting."""
    Q_s_0 = 2.0 * float(SAND.sediment_discharge(Q, 1.5e-4))

    def bed(solver_class, **kwargs):
        rn = build_network(
            [[]], [[]], x=[X.copy()], z=[1.5e-4 * (X_BL - X)],
            Q=[np.full(X.size, Q)], B=[np.full(X.size, 1.0e6)], S0=1.5e-4,
            x_bl=X_BL, z_bl=0.0, Q_s_0=Q_s_0)
        solver = solver_class(rn, SAND, **kwargs)
        solver.evolve(nt=10, dt=5 * YR, tol=1e-10)
        return rn.get_segment_field(0, "z")

    z_fv = bed(FiniteVolumeSolver, valley_confined=False)
    z_fd = bed(DiffusionSolver)
    assert np.max(np.abs(z_fv - z_fd)[30:]) < 1e-8
    assert np.max(np.abs(z_fv - z_fd)) > 1e-3            # and the head does differ
