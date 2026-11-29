"""
The evolving-channel solver: thalweg and floodplain as two stores of bed material,
with an exchange by lateral migration, and the channel width as a state that widens
and narrows (docs/DESIGN-evolving-channel.md; docs/PLAN-dynamic-width-build.md,
stage 1).

What each test reads is what the mechanism sets: the thalweg and floodplain
elevations and the channel width that the solver holds, the bed material stored in
the valley against what crossed its boundaries, and, at full exchange with fast
widening, the bed of the existing self-formed solver on the same river.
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


def _net(supply_factor=1.0, valley=B, x=X):
    return build_network(
        [[]], [[]], x=[x.copy()], z=[S0 * (X_BL - x)], Q=[np.full(x.size, Q)],
        B=[np.full(x.size, valley)], S0=S0, x_bl=X_BL, z_bl=0.0,
        Q_s_0=supply_factor * QS_EQ)


K_W_FAST = 4.880e-4          # m/(Pa s): noncohesive widening at k_E = 1 for this gravel


def test_equilibrium_river_stays_put_and_bankfull():
    """Widening alone (k_n = 0): the width law's equilibrium is the closure's width,
    and the river that starts there does not move."""
    rn = _net()
    solver = EvolvingChannelSolver(rn, GRAVEL, Xi=1.0, k_w=K_W_FAST, k_n=0.0)
    z_f, z_t, b = solver.z_f.copy(), solver.z_t.copy(), solver.b.copy()
    assert np.allclose(b, GRAVEL.channel_width(Q, S0))
    assert np.allclose(z_f - z_t, GRAVEL.channel_depth(S0))     # bankfull at the start
    solver.evolve(nt=3, dt=100 * YR)
    assert np.allclose(solver.z_f, z_f, atol=1e-8) and np.allclose(solver.z_t, z_t, atol=1e-8)
    assert np.allclose(solver.b, b, atol=1e-8)
    assert np.allclose(rn.get_segment_field(0, "thalweg"), z_t, atol=1e-8)
    assert np.allclose(rn.get_segment_field(0, "bank_height"), solver.h, atol=1e-8)


def test_river_at_the_width_laws_own_equilibrium_stays_put():
    """With narrowing (k_n = 8 Xi) the equilibrium of W = N is narrower than the
    closure's width and carries more than the closure's equilibrium load. A river
    that starts there, supplied with what that channel carries, does not move."""
    kw = dict(Xi=0.0545, k_w=K_W_FAST)
    carried = EvolvingChannelSolver(_net(), GRAVEL, **kw).boundary_fluxes()[1]
    solver = EvolvingChannelSolver(_net(carried / QS_EQ), GRAVEL, **kw)
    z_f, z_t, b = solver.z_f.copy(), solver.z_t.copy(), solver.b.copy()
    assert 0.99 < b[0] / GRAVEL.channel_width(Q, S0) < 0.9999    # narrower, slightly
    assert carried > QS_EQ
    solver.evolve(nt=3, dt=100 * YR)
    assert np.allclose(solver.z_f, z_f, atol=1e-8) and np.allclose(solver.z_t, z_t, atol=1e-8)
    assert np.allclose(solver.b, b, atol=1e-8)


@pytest.mark.parametrize("factor", [2.0, 0.5])
@pytest.mark.parametrize("Xi, k_w", [(1.0, 1e-2), (0.1, 1e-4)])
def test_each_step_conserves_bed_material(factor, Xi, k_w):
    """Backward Euler: the change of bed material stored in the valley over a step
    is the step times what entered at the head less what left at the outlet in the
    new state. The channel width changes during these steps, and the strip that
    changes hands is part of the store. (A step that the solver took in two halves
    has two new states, and is passed over: at most the first.)"""
    rn = _net(factor)
    solver = EvolvingChannelSolver(rn, GRAVEL, Xi=Xi, k_w=k_w)
    dt = 250 * YR
    b_start = solver.b.copy()
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        for k in range(4):
            before = solver.stored_volume()
            solver.evolve(nt=1, dt=dt)
            if solver.last_substeps > 1:
                assert k == 0
                continue
            supplied, leaving = solver.boundary_fluxes()
            change = solver.stored_volume() - before
            assert abs(change) > 1e4
            assert change == pytest.approx(dt * (supplied - leaving), rel=1e-9)
    assert np.max(np.abs(solver.b / b_start - 1)) > 0.2            # the width did change


@pytest.mark.parametrize("factor", [2.0, 0.5])
def test_full_exchange_and_fast_widening_follow_the_self_formed_solver(factor):
    """With Xi = 1 the channel hands its gains and losses to the floodplain as they
    arise, and with fast widening its width stays at the width law's equilibrium,
    which is then the closure's: it stays bankfull, its width is the self-formed
    solver's to within 2.5 %, and the valley floor follows that solver (both on
    backward Euler here, the self-formed solver taking in halves any step that
    this one did) to within 0.15 m on 1-km cells, while the bed changes by tens
    of meters. That difference is one of the grid: on cells half as long it is
    less than 0.6 of that. The closure's equilibrium width is never asked for
    during the run (test_dynamic_guard.py)."""
    gap = {}
    for m in (1, 2):
        x = np.arange(0.0, X_BL - 0.5 * (X[1] - X[0]) / m, (X[1] - X[0]) / m)
        rn, rn1 = _net(factor, x=x), _net(factor, x=x)
        solver = EvolvingChannelSolver(rn, GRAVEL, Xi=1.0, k_w=1.0)
        case1 = FiniteVolumeSolver(rn1, GRAVEL)
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            for _ in range(8):
                solver.evolve(nt=1, dt=250 * YR)
                assert solver.last_iterations <= 15
                for _ in range(solver.last_substeps):             # 1, or 2 halves
                    case1._zold2 = None                           # backward Euler
                    case1.evolve(nt=1, dt=250 * YR / solver.last_substeps,
                                 step_control=False)
                assert solver.last_substeps <= 2
        z1 = rn1.get_segment_field(0, "z")
        gap[m] = np.max(np.abs(solver.z_f - z1))
        if m == 1:
            assert abs(z1[0] - S0 * X_BL) > 30.0                  # a large change
            assert gap[1] < 0.15
            assert np.allclose(solver.b, rn1.get_segment_field(0, "b"), rtol=0.025)
        H = solver.z_f - solver.z_t
        assert np.allclose(H, solver.h, rtol=5e-3)                # bankfull, unasked
        assert np.all(H > 0)
    assert gap[2] < 0.6 * gap[1]


def test_width_relaxes_at_the_widening_time():
    """A channel made too narrow by a 2 % rise of discharge widens to its new
    equilibrium at the rate of the linearized law, T_w = b H / (1.2 h k_w tau_c)
    (bank stress falling as b**(-3/5); banks standing 1.2 flow depths, so that the
    flow stays within them and the factor h / H of the law is in play). Backward
    Euler then closes the fraction 1 / (1 + dt / T_w) of the gap in each step."""
    k_w, dt = 1.142e-7, 0.1 * YR
    rn = _net()
    rn.set_segment_field(0, "thalweg", rn.get_segment_field(0, "z")
                         - 1.2 * GRAVEL.channel_depth(S0))
    solver = EvolvingChannelSolver(rn, GRAVEL, Xi=0.0, k_w=k_w)
    solver._Qn = 1.02 * solver._Qn
    mid = X.size // 2
    b = [solver.b[mid]]
    for _ in range(120):                                          # ten widening times
        solver.evolve(nt=1, dt=dt)
        b.append(solver.b[mid])
    b = np.array(b)
    assert b[-1] / b[0] == pytest.approx(1.02, abs=1e-4)          # b ~ Q at one slope
    H, h = (solver.z_f - solver.z_t)[mid], solver.h[mid]
    T_w = b[-1] * H / (1.2 * h * k_w * GRAVEL.critical_bank_stress())
    gap = b[-1] - b
    assert gap[5] / gap[4] == pytest.approx(1.0 / (1.0 + dt / T_w), rel=2e-3)


def test_width_holds_where_the_stress_is_below_both_thresholds():
    """At half the discharge the bed of this river is below the threshold of motion
    everywhere: the banks do not retreat and nothing is delivered to them, so the
    width does not change, although the flow has."""
    solver = EvolvingChannelSolver(_net(0.0), GRAVEL, Xi=0.3, k_w=1e-2)
    b, h = solver.b.copy(), solver.h.copy()
    solver._Qn = 0.5 * solver._Qn
    solver.evolve(nt=3, dt=YR)
    section = solver._section(solver.h, solver.z_f - solver.z_t, solver.b)
    shields = solver.h * section["S"] / (GRAVEL.R * GRAVEL.D)
    assert np.all(shields < GRAVEL.tau_star_c)
    assert np.all(solver.h < 0.9 * h)                             # the flow did change
    assert np.array_equal(solver.b, b)


def test_coefficients_are_required_and_a_valley_filling_channel_is_refused():
    with pytest.raises(TypeError):
        EvolvingChannelSolver(_net(), GRAVEL)                     # no default for Xi
    with pytest.raises(TypeError):
        EvolvingChannelSolver(_net(), GRAVEL, Xi=1.0)             # nor for k_w
    with pytest.raises(ValueError, match="Xi must be zero or positive"):
        EvolvingChannelSolver(_net(), GRAVEL, Xi=-0.1, k_w=1.0)
    with pytest.raises(ValueError, match="k_w must be zero or positive"):
        EvolvingChannelSolver(_net(), GRAVEL, Xi=1.0, k_w=-1.0)
    with pytest.raises(ValueError, match="k_n must be zero or positive"):
        EvolvingChannelSolver(_net(), GRAVEL, Xi=1.0, k_w=1.0, k_n=-1.0)
    with pytest.raises(NotImplementedError, match="as wide as its valley"):
        EvolvingChannelSolver(_net(valley=60.0), GRAVEL, Xi=1.0, k_w=1.0)


def test_narrowing_coefficient_defaults_to_eight_xi():
    assert EvolvingChannelSolver(_net(), GRAVEL, Xi=0.05, k_w=1.0).k_n == pytest.approx(0.4)
    assert EvolvingChannelSolver(_net(), GRAVEL, Xi=0.05, k_w=1.0, k_n=0.01).k_n == 0.01


def test_a_start_with_no_equilibrium_width_is_refused_and_the_limit_is_stated():
    """Banks that build (k_n) faster than they can retreat (k_w) narrow the channel
    past twice its depth. The solver refuses, and the limits that it states are the
    real ones: just above its k_w the solver starts, at a channel just wider than
    2:1, and just below it does not; and the ratios it gives for 90 % and 99 % of
    the self-formed width produce those widths."""
    import re
    Xi = 0.0344
    with pytest.raises(ValueError, match="no equilibrium") as refusal:
        EvolvingChannelSolver(_net(), GRAVEL, Xi=Xi, k_w=1.142e-7)
    text = str(refusal.value)
    k_w_min = float(re.search(r"give k_w above ([0-9.e+-]+)", text).group(1))
    k_n_max = float(re.search(r"or k_n below ([0-9.e+-]+)", text).group(1))
    r90, r99 = (float(v) for v in re.search(
        r"needs k_w / k_n of ([0-9.e+-]+) m/\(Pa s\), and one at 99 %, ([0-9.e+-]+)",
        text).groups())
    with pytest.raises(ValueError, match="no equilibrium"):
        EvolvingChannelSolver(_net(), GRAVEL, Xi=Xi, k_w=0.98 * k_w_min)
    started = EvolvingChannelSolver(_net(), GRAVEL, Xi=Xi, k_w=1.02 * k_w_min)
    assert 2.0 < started.b[0] / started.h[0] < 2.5
    with pytest.raises(ValueError, match="no equilibrium"):
        EvolvingChannelSolver(_net(), GRAVEL, Xi=Xi, k_w=1.142e-7, k_n=1.02 * k_n_max)
    EvolvingChannelSolver(_net(), GRAVEL, Xi=Xi, k_w=1.142e-7, k_n=0.98 * k_n_max)
    b_self = GRAVEL.channel_width(Q, S0)
    for ratio, share in ((r90, 0.90), (r99, 0.99)):
        solver = EvolvingChannelSolver(_net(), GRAVEL, Xi=Xi, k_w=ratio * 8 * Xi)
        assert solver.b[0] / b_self == pytest.approx(share, abs=2e-3)


def test_a_filling_channel_ends_as_the_seed_and_the_run_goes_on():
    """No exchange and a doubled supply: the channel at the head fills. Its bank
    height comes down to the seed's and stays there, exactly; it is never lower.
    The step in which it arrives is taken in parts, one of them ending at the time
    forecast for the closing (AW, 2026-11-29); the steps before it are taken in
    one, and within ten steps after it the run is back to one part a step.
    The seed (AW, 2026-11-28) is as deep as the roughness height that the
    floodplain's flow resistance implies, k_s = (8.1 g**0.5 n)**6, and 20 times as
    wide; no channel is narrower.
    What the channel can no longer hold is spread over the valley by the whole-cell
    balance, so every step still conserves bed material, and no step is shortened
    on the way into the closed state or after it."""
    solver = EvolvingChannelSolver(_net(2.0), GRAVEL, Xi=0.0, k_w=0.1)
    n_fp = 0.17 * GRAVEL.D ** (1 / 6.0) / GRAVEL.g ** 0.5    # the gravel's own resistance
    D = (8.1 * solver.g ** 0.5 * n_fp) ** 6
    assert solver._seed_height == pytest.approx(D, rel=1e-12)
    assert 6.0 * GRAVEL.D < D < 7.0 * GRAVEL.D
    dt = 0.02 * YR
    head, split, events = [], [], []
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        for _ in range(30):
            before = solver.stored_volume()
            solver.evolve(nt=1, dt=dt)
            split.append(solver.last_substeps > 1)
            events.append(solver.last_events)
            assert sum(solver.last_substep_lengths) == pytest.approx(dt, rel=1e-12)
            supplied, leaving = solver.boundary_fluxes()
            # one backward-Euler step meets its budget; a step in parts nearly so
            # (its budget is the sum over its parts, each at its own outflow)
            assert solver.stored_volume() - before == pytest.approx(
                dt * (supplied - leaving),
                rel=1e-7 if solver.last_substeps == 1 else 5e-6)
            H = solver.z_f - solver.z_t
            assert np.all(H >= D * (1 - 1e-9))
            assert np.all(solver.b >= 20.0 * D * (1 - 1e-12))
            head.append(H[0])
    assert head[0] > 2 * D                                      # it began open
    assert head[-1] == pytest.approx(D, rel=1e-9)               # and ended as the seed
    closing = int(np.flatnonzero(events)[0])                    # the step it closed in
    assert np.count_nonzero(events) == 1 and split[closing]
    assert not any(split[:closing]) and not any(split[closing + 10:])
    assert np.sum(np.isclose(head, D, rtol=1e-9)) >= 10         # where it stayed
