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
        B=[np.full(x.size, valley)], x_bl=X_BL, z_bl=0.0, water_surface_bl="normal",
        Q_s_0=supply_factor * QS_EQ)


K_W_FAST = 4.880e-4          # m/(Pa s): noncohesive widening at k_E = 1 for this gravel


def test_equilibrium_river_stays_put_and_bankfull():
    """Widening alone (k_n = 0): the width law's equilibrium is the closure's width,
    and the river that starts there does not move."""
    rn = _net()
    solver = EvolvingChannelSolver(rn, GRAVEL, floodplain_relief=0.0, Xi=1.0, k_w=K_W_FAST, k_n=0.0)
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
    carried = EvolvingChannelSolver(_net(), GRAVEL, floodplain_relief=0.0, **kw).boundary_fluxes()[1]
    solver = EvolvingChannelSolver(_net(carried / QS_EQ), GRAVEL, floodplain_relief=0.0, **kw)
    z_f, z_t, b = solver.z_f.copy(), solver.z_t.copy(), solver.b.copy()
    assert 0.99 < b[0] / GRAVEL.channel_width(Q, S0) < 0.9999    # narrower, slightly
    assert carried > QS_EQ
    solver.evolve(nt=3, dt=100 * YR)
    assert np.allclose(solver.z_f, z_f, atol=1e-8) and np.allclose(solver.z_t, z_t, atol=1e-8)
    assert np.allclose(solver.b, b, atol=1e-8)


@pytest.mark.parametrize("factor", [2.0, 0.5])
@pytest.mark.parametrize("Xi, k_w", [(1.0, 1e-2), (0.1, 1e-4)])
def test_a_step_in_parts_conserves_bed_material(factor, Xi, k_w):
    """Unit-like form of the next test (whose incising cases, supply x 0.5, are in
    the long tier): one step of 50 yr on a reach of 21 nodes, which the incising
    river takes in parts and the filling one in one. Expected, as there: the
    change of bed material stored is the sum over the parts of each part's length
    times what entered less what left at its end, to the solver's tolerance and to
    1e-6 of itself; and the width did change (by more than 15 %; 20 % over the
    four steps of 250 yr there)."""
    x = np.linspace(0.0, 100e3, 21)
    solver = EvolvingChannelSolver(_net(factor, x=x), GRAVEL, Xi=Xi, k_w=k_w)
    b_start = solver.b.copy()
    budget = [0.0]
    finish = solver._finish_step

    def finished():
        finish()
        supplied, leaving = solver.boundary_fluxes()
        budget[0] += solver.last_substep_lengths[-1] * (supplied - leaving)
    solver._finish_step = finished
    before = solver.stored_volume()
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        warnings.filterwarnings("ignore", message="the flow is supercritical")
        solver.evolve(nt=1, dt=50 * YR)
    change = solver.stored_volume() - before
    assert abs(change) > 1e4
    assert solver.last_substeps > 1 if factor == 0.5 else solver.last_substeps == 1
    assert abs(change - budget[0]) <= solver.last_substeps * 1e-6 * (
        1 - solver.lambda_p) * np.sum(solver._Bn * solver._Lcell)
    assert change == pytest.approx(budget[0], rel=1e-6)
    assert np.max(np.abs(solver.b / b_start - 1)) > 0.15


@pytest.mark.parametrize("factor", [2.0, pytest.param(0.5, marks=pytest.mark.long)])
@pytest.mark.parametrize("Xi, k_w", [(1.0, 1e-2), (0.1, 1e-4)])
def test_each_step_conserves_bed_material(factor, Xi, k_w):
    """Backward Euler: the change of bed material stored in the valley over a part
    of a step is its length times what entered at the head less what left at the
    outlet in the state at its end. Summed over the parts in which the solver took
    each step (one, where it could), that is the step's budget. The channel width
    changes during these steps, and the strip that changes hands is part of the
    store."""
    rn = _net(factor)
    solver = EvolvingChannelSolver(rn, GRAVEL, Xi=Xi, k_w=k_w)
    dt = 250 * YR
    b_start = solver.b.copy()
    budget = [0.0]
    finish = solver._finish_step

    def finished():
        finish()
        supplied, leaving = solver.boundary_fluxes()
        budget[0] += solver.last_substep_lengths[-1] * (supplied - leaving)
    solver._finish_step = finished
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        # a filling channel passes through supercritical flow in a few cells,
        # which the solver says; every solve must still converge
        warnings.filterwarnings("ignore", message="the flow is supercritical")
        for k in range(4):
            before, budget[0] = solver.stored_volume(), 0.0
            solver.evolve(nt=1, dt=dt)
            change = solver.stored_volume() - before
            assert abs(change) > 1e4
            # each part converged to 1e-6 m of residual in every cell
            assert abs(change - budget[0]) <= solver.last_substeps * 1e-6 * (
                1 - solver.lambda_p) * np.sum(solver._Bn * solver._Lcell)
            assert change == pytest.approx(budget[0], rel=1e-6)
    assert np.max(np.abs(solver.b / b_start - 1)) > 0.2            # the width did change


@pytest.mark.parametrize("factor", [2.0, pytest.param(0.5, marks=pytest.mark.long)])
def test_full_exchange_and_fast_widening_follow_the_self_formed_solver(factor):
    """With Xi = 1 the channel hands its gains and losses to the floodplain as they
    arise, and with fast widening its width stays at the width law's equilibrium,
    which is then the closure's: it stays bankfull, its width is the self-formed
    solver's to within 2.5 %, and the valley floor follows that solver (both on
    backward Euler here, the self-formed solver taking each step in the parts
    that this one did) to within 0.05 m on 1-km cells, while the bed changes by tens
    of meters, and nearer on cells half as long.

    As measured on 2026-12-03 (standard step, law face): 0.0326 m and 0.0259 m on
    1-km cells (supply x 0.5 and x 2), 0.0268 m and 0.0149 m on 500-m cells; at
    supply x 0.5, 0.0253 m on 250-m cells, the same with steps a quarter as
    long. The part that the grid makes falls by four for cells half as long, and
    about 0.025 m is left that neither the grid nor the step makes: a difference
    between the two models. (Until that day, with the centered energy slope and
    face sections: within 0.15 m on 1-km cells and less than 0.6 of that on
    cells half as long.) The closure's equilibrium width is never asked for
    during the run (test_dynamic_guard.py)."""
    gap = {}
    for m in (1, 2):
        x = np.arange(0.0, X_BL - 0.5 * (X[1] - X[0]) / m, (X[1] - X[0]) / m)
        rn, rn1 = _net(factor, x=x), _net(factor, x=x)
        solver = EvolvingChannelSolver(rn, GRAVEL, floodplain_relief=0.0, Xi=1.0, k_w=1.0)
        case1 = FiniteVolumeSolver(rn1, GRAVEL)
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            for _ in range(8):
                solver.evolve(nt=1, dt=250 * YR)
                assert solver.last_iterations <= 15
                for part in solver.last_substep_lengths:          # the same parts
                    case1._zold2 = None                           # backward Euler
                    case1.evolve(nt=1, dt=part, step_control=False)
        z1 = rn1.get_segment_field(0, "z")
        gap[m] = np.max(np.abs(solver.z_f - z1))
        if m == 1:
            assert abs(z1[0] - S0 * X_BL) > 30.0                  # a large change
            assert gap[1] < 0.05
            assert np.allclose(solver.b, rn1.get_segment_field(0, "b"), rtol=0.025)
        H = solver.z_f - solver.z_t
        assert np.allclose(H, solver.h, rtol=5e-3)                # bankfull, unasked
        assert np.all(H > 0)
    assert gap[2] < 0.85 * gap[1]


def test_width_relaxes_at_the_widening_time():
    """A channel made too narrow by a 2 % rise of discharge widens to its new
    equilibrium at the rate of the linearized law, T_w = b H / (1.2 h k_w tau_c)
    (bank stress falling as b**(-3/5); banks standing 1.2 flow depths, so that the
    flow stays within them and the factor h / H of the law is in play). With the
    width on its backward-Euler root (``_width_relaxed = False``), each step
    closes the fraction 1 / (1 + dt / T_w) of the gap."""
    k_w, dt = 1.142e-7, 0.1 * YR
    rn = _net()
    rn.set_segment_field(0, "thalweg", rn.get_segment_field(0, "z")
                         - 1.2 * GRAVEL.channel_depth(S0))
    solver = EvolvingChannelSolver(rn, GRAVEL, Xi=0.0, k_w=k_w)
    solver._width_relaxed = False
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


def test_the_relaxed_width_approaches_the_laws_rate_as_the_step_shrinks_unit():
    """Unit-like form of the next test, which is in the long tier: the same rate,
    read from steps to 0.5 yr (there: to 0.6 yr) and against the final width
    reached by 15 steps of 1 yr (there: 150 of 0.1 yr). The rates differ from
    the long test's by 3e-6 (1.1084578 and 1.0254785, against 1.1084544 and
    1.0254764); the same tolerances."""
    k_w = 1.142e-7
    rate = {}
    for dt_yr in (0.1, 0.02):
        rn = _net()
        rn.set_segment_field(0, "thalweg", rn.get_segment_field(0, "z")
                             - 1.2 * GRAVEL.channel_depth(S0))
        solver = EvolvingChannelSolver(rn, GRAVEL, Xi=0.0, k_w=k_w)
        assert solver._width_relaxed
        solver._Qn = 1.02 * solver._Qn
        mid = X.size // 2
        b = [solver.b[mid]]
        for _ in range(int(round(0.5 / dt_yr))):
            solver.evolve(nt=1, dt=dt_yr * YR)
            b.append(solver.b[mid])
        for _ in range(15):                                       # to the final width
            solver.evolve(nt=1, dt=YR)
        H, h = (solver.z_f - solver.z_t)[mid], solver.h[mid]
        T_w = solver.b[mid] * H / (1.2 * h * k_w * GRAVEL.critical_bank_stress())
        gap = solver.b[mid] - np.array(b)
        i, j = int(round(0.4 / dt_yr)), int(round(0.5 / dt_yr))
        rate[dt_yr] = -np.log(gap[j] / gap[i]) / (0.1 * YR) * T_w
    assert abs(rate[0.02] - 1) < 0.04
    assert abs(rate[0.02] - 1) < 0.5 * abs(rate[0.1] - 1)


@pytest.mark.long
def test_the_relaxed_width_approaches_the_laws_rate_as_the_step_shrinks():
    """The same channel with the width as a relaxation (the default). Read: the
    rate at which the gap to the final width closes between 0.4 and 0.5 yr, times
    T_w. Expected: 1 as the step goes to zero (the relaxation is taken at the
    depth of the end of each step, so it is of first order in the step): within
    4 % at a step of T_w / 60, and nearer than at T_w / 12."""
    k_w = 1.142e-7
    rate = {}
    for dt_yr in (0.1, 0.02):
        rn = _net()
        rn.set_segment_field(0, "thalweg", rn.get_segment_field(0, "z")
                             - 1.2 * GRAVEL.channel_depth(S0))
        solver = EvolvingChannelSolver(rn, GRAVEL, Xi=0.0, k_w=k_w)
        assert solver._width_relaxed
        solver._Qn = 1.02 * solver._Qn
        mid = X.size // 2
        b = [solver.b[mid]]
        for _ in range(int(round(0.6 / dt_yr))):
            solver.evolve(nt=1, dt=dt_yr * YR)
            b.append(solver.b[mid])
        for _ in range(150):                                      # to the final width
            solver.evolve(nt=1, dt=0.1 * YR)
        H, h = (solver.z_f - solver.z_t)[mid], solver.h[mid]
        T_w = solver.b[mid] * H / (1.2 * h * k_w * GRAVEL.critical_bank_stress())
        gap = solver.b[mid] - np.array(b)
        i, j = int(round(0.4 / dt_yr)), int(round(0.5 / dt_yr))
        rate[dt_yr] = -np.log(gap[j] / gap[i]) / (0.1 * YR) * T_w
    assert abs(rate[0.02] - 1) < 0.04
    assert abs(rate[0.02] - 1) < 0.5 * abs(rate[0.1] - 1)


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
        EvolvingChannelSolver(_net(), GRAVEL, floodplain_relief=0.0, Xi=Xi, k_w=1.142e-7)
    text = str(refusal.value)
    k_w_min = float(re.search(r"give k_w above ([0-9.e+-]+)", text).group(1))
    k_n_max = float(re.search(r"or k_n below ([0-9.e+-]+)", text).group(1))
    r90, r99 = (float(v) for v in re.search(
        r"needs k_w / k_n of ([0-9.e+-]+) m/\(Pa s\), and one at 99 %, ([0-9.e+-]+)",
        text).groups())
    with pytest.raises(ValueError, match="no equilibrium"):
        EvolvingChannelSolver(_net(), GRAVEL, floodplain_relief=0.0, Xi=Xi, k_w=0.98 * k_w_min)
    started = EvolvingChannelSolver(_net(), GRAVEL, floodplain_relief=0.0, Xi=Xi, k_w=1.02 * k_w_min)
    assert 2.0 < started.b[0] / started.h[0] < 2.5
    with pytest.raises(ValueError, match="no equilibrium"):
        EvolvingChannelSolver(_net(), GRAVEL, floodplain_relief=0.0, Xi=Xi, k_w=1.142e-7, k_n=1.02 * k_n_max)
    EvolvingChannelSolver(_net(), GRAVEL, floodplain_relief=0.0, Xi=Xi, k_w=1.142e-7, k_n=0.98 * k_n_max)
    b_self = GRAVEL.channel_width(Q, S0)
    for ratio, share in ((r90, 0.90), (r99, 0.99)):
        solver = EvolvingChannelSolver(_net(), GRAVEL, floodplain_relief=0.0, Xi=Xi, k_w=ratio * 8 * Xi)
        assert solver.b[0] / b_self == pytest.approx(share, abs=2e-3)


@pytest.mark.long
def test_a_filling_channel_is_erased_and_the_run_goes_on():
    """No exchange and a doubled supply: the channel at the head fills. There is
    no seed channel (AW, 2026-11-29): when the bank has come down, the channel is
    erased, and its cell is one surface, with bank height exactly zero; no bank is
    ever below zero. What the cell cannot pass on is spread over the valley by the
    whole-cell balance, so every step conserves bed material, the step in which
    the channel is erased included (thalweg and floodplain are put at their mean
    over the valley). Every step sums to the length asked for, and no solve is
    left unconverged."""
    solver = EvolvingChannelSolver(_net(2.0), GRAVEL, floodplain_relief=0.0, Xi=0.0, k_w=0.1)
    dt = 0.02 * YR
    head, erased = [], []
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        # a filling channel passes through supercritical flow in a few cells,
        # which the solver says; every solve must still converge
        warnings.filterwarnings("ignore", message="the flow is supercritical")
        for _ in range(30):
            before = solver.stored_volume()
            solver.evolve(nt=1, dt=dt)
            erased.append(solver.last_erased)
            assert sum(solver.last_substep_lengths) == pytest.approx(dt, rel=1e-12)
            supplied, leaving = solver.boundary_fluxes()
            # one backward-Euler step meets its budget to within the solver's
            # tolerance (1e-6 m of residual in every cell); a step in parts nearly
            # so (its budget is the sum over its parts, each at its own outflow)
            change = solver.stored_volume() - before
            budget = dt * (supplied - leaving)
            if solver.last_substeps == 1:
                assert abs(change - budget) <= 1e-6 * (1 - solver.lambda_p) * np.sum(
                    solver._Bn * solver._Lcell)
            else:
                assert change == pytest.approx(budget, rel=5e-6)
            H = solver.z_f - solver.z_t
            assert np.all(H >= 0)
            assert np.all(solver.b > 0) and np.all(solver.b < solver._Bn)
            head.append(H[0])
    assert head[0] > 0.1                                        # it began open
    assert sum(erased) >= 1                                     # a channel was erased
    assert head[-1] == 0.0 and solver._closed[0]                # the head has none
    assert np.sum(np.array(head) == 0.0) >= 10                  # and stayed so


def test_the_channel_that_forms_is_the_smallest_that_does_not_heal():
    """A cell with no channel, on a floor steeper than the initial one. The channel
    that forms there (AW, 2026-11-29) has, with its own share of the water,
    banks that retreat and widening no less than narrowing; it is no narrower
    than twice its bank height and narrower than its valley; and with a bank four
    fifths as high, no width has both: a smaller channel does not hold. On a flat
    floodplain: channels form only without the relief floor (the default floor
    forms none), and with the ground above the bank top the relief alone puts
    the nucleus at the scan's lowest bank (docs/analysis-relief-floor/NOTES.md,
    P9)."""
    solver = EvolvingChannelSolver(_net(1.0), GRAVEL, Xi=0.01, k_w=0.1, floodplain_relief=0.0)
    j, S = 3, 0.011
    h = solver.h.copy()
    h[j] = 0.18                                            # the sheet of water there
    solver.h = h
    H, b, h = solver._nucleus(j, S)
    Q, B = solver._Qn[j:j + 1], solver._Bn[j:j + 1]
    one = np.ones(1)
    sec = solver._section(h * one, H * one, b * one, Q=Q, B=B, only_width=True)
    assert sec["dbdt"][0] >= 0 and sec["widening"][0] > 0
    assert 2.0 * H <= b < 0.99 * B[0]
    low = 0.8 * H
    bs = np.exp(np.linspace(np.log(2 * low), np.log(0.99 * B[0]), 400))
    o = np.ones_like(bs)
    hs = solver._face_depth(low * o, bs, B * o, Q * o, S * o, (0.18 + low) * o)
    sec = solver._section(hs, low * o, bs, Q=Q * o, B=B * o, only_width=True)
    assert not np.any((sec["dbdt"] >= 0) & (sec["widening"] > 0))


def test_forming_and_erasing_a_channel_conserve_bed_material():
    """A channel is cut into a cell that has none, and the floor raised by what is
    cut; a channel as wide as its valley is erased, thalweg and floodplain put at
    their mean. Expected: each step's change of the stored bed material is its
    budget, supply less outflow, as for any other step."""
    solver = EvolvingChannelSolver(_net(1.0), GRAVEL, floodplain_relief=0.0, Xi=0.01, k_w=1e-6)
    dt = 1e-3 * YR
    solver.evolve(nt=1, dt=dt)
    n = solver._n
    # cell 3: no channel, and told that it is cutting down; cell 6: valley-wide
    mean = (solver.b * solver.z_t + (solver._Bn - solver.b) * solver.z_f) / solver._Bn
    zt, zf, h, closed = (a.copy() for a in (solver.z_t, solver.z_f, solver.h, solver._closed))
    surface = zt[3] + h[3]
    zt[3] = zf[3] = mean[3]
    h[3] = surface - mean[3]
    closed[3] = True
    solver.z_t, solver.z_f, solver.h, solver._closed = zt, zf, h, closed
    solver._F_ok = np.where(np.arange(n) == 3, -1.0, 1.0)
    solver._net_accepted = np.where(np.arange(n) == 3, 1.0, -1.0)
    solver._cut = np.where(np.arange(n) == 3, 1e9, 0.0)    # and that it has cut far enough
    b = solver.b.copy()
    zt6 = solver.z_f[6] - (solver.z_f[6] - solver.z_t[6]) * b[6] / (0.995 * solver._Bn[6])
    zt = solver.z_t.copy()
    zt[6], b[6] = zt6, 0.995 * solver._Bn[6]               # same volume, valley-wide
    solver.z_t, solver.b = zt, b
    # the state on the network is now this test's, and so is what the solver
    # remembers of its last step (set above): it is told to keep it
    solver._seen = solver._state_bytes()
    before = solver.stored_volume()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        solver.evolve(nt=1, dt=dt)
    assert solver.last_births == 1 and solver.last_erased >= 1
    assert solver._closed[6] and solver.z_t[6] == solver.z_f[6]
    supplied, leaving = solver.boundary_fluxes()
    change = solver.stored_volume() - before
    scale = (1 - solver.lambda_p) * solver._Lcell[3] * solver._Bn[3] * 1e-3   # 1 mm on a cell
    assert abs(change - dt * (supplied - leaving)) < 1e-3 * scale
