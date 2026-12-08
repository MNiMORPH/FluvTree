"""
The dynamic model against the base models (docs/PLAN-dynamic-width-build.md,
stage 2): in steady normal flow the evolving-channel solver, which never asks the
closure for its equilibrium width during a run, must arrive at the steady state of
the GRLP and SRLP style models as its banks respond faster.

What each test reads is what the solver holds at its steady state: the slope of the
thalweg, the channel width and the bank height. They are compared with two things
computed apart from the solver: the base model's steady state (the closure's
self-formed channel carrying the supply), and the dynamic model's own steady state
(bankfull, the width law in balance, the channel carrying the supply).

The rivers and the two calculations are also used by the benchmark scripts of
docs/analysis-stage2-benchmark/.
"""

import warnings

import numpy as np
import pytest
from scipy.optimize import brentq
from scipy.sparse.linalg import spsolve

from fluvtree.processes import build_network
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
from fluvtree.closures.gravel import GravelClosure
from fluvtree.closures.sand import SandClosure

# Gravel: the river of test_evolving_channel.py. Sand: that of
# test_finite_volume_solver.py, in a valley of 20 km.
YR = 3.15e7
RIVERS = {
    "gravel": dict(c=GravelClosure(D=0.03), Q=100.0, B=500.0, S0=0.005,
                   X=np.linspace(0.0, 100e3, 101)),
    "sand": dict(c=SandClosure(D=0.5e-3, n=0.035, tau_crit_bank=6.0), Q=12000.0,
                 B=20000.0, S0=1.5e-4, X=np.arange(0.0, 200e3 + 1.0, 2e3)),
}


def x_bl(r):
    return r["X"][-1] + (r["X"][1] - r["X"][0])


def load(r, factor=1.0):
    """Bed-material supply: ``factor`` times the closure's load at the initial slope."""
    return factor * float(r["c"].sediment_discharge(r["Q"], r["S0"]))


def net(r, factor=1.0):
    X = r["X"]
    return build_network(
        [[]], [[]], x=[X.copy()], z=[r["S0"] * (x_bl(r) - X)], Q=[np.full(X.size, r["Q"])],
        B=[np.full(X.size, r["B"])], x_bl=x_bl(r), z_bl=0.0, water_surface_bl="normal",
        Q_s_0=load(r, factor))


def k_w_for_widening_time(r, years):
    """k_w at which the self-formed channel of the initial slope has the widening
    time T_w = b / (1.2 k_w tau_c)."""
    c = r["c"]
    return float(c.channel_width(r["Q"], r["S0"])) / (1.2 * c.critical_bank_stress() * years * YR)


def base_steady(r, Qs):
    """Steady state of the base model: slope at which the closure's self-formed
    channel carries Qs, and its width and depth."""
    c, Q = r["c"], r["Q"]
    S = brentq(lambda S: float(c.sediment_discharge(Q, S)) - Qs, 1e-8, 1.0, xtol=1e-16)
    return S, float(c.channel_width(Q, S)), float(c.channel_depth(S))


def dynamic_steady(r, Qs, ratio):
    """Steady state of the dynamic model in normal flow, computed apart from the
    solver: bankfull (H = h), the width law in balance (k_w W = k_n N, with
    ``ratio`` = k_w / k_n; ``np.inf`` for no narrowing), and the channel carrying
    Qs. Wide-channel resistance, the closure's coefficient. Returns S, b, h."""
    c, Q = r["c"], r["Q"]
    K, tau_c, lam, eps = (c._resistance_coefficient(), c.critical_bank_stress(),
                          c.lambda_p, c.epsilon)

    def depth(b, S):
        return (Q / (K * b * S ** 0.5)) ** 0.6

    def law(b, S):                     # k_w W - k_n N, per unit k_n
        h = depth(b, S)
        widening = 2.0 * max(c.rho * c.g * h * S / (1 + eps) - tau_c, 0.0)
        narrowing = float(c._unit_sediment_discharge(h, S)
                          - c._unit_sediment_discharge(h / (1 + eps), S)) / (4 * (1 - lam) * h)
        return ratio * widening - narrowing if np.isfinite(ratio) else widening

    def width(S):
        b_self = float(c.channel_width(Q, S))
        if not np.isfinite(ratio):
            return b_self
        lo = b_self
        while law(lo, S) <= 0:         # walk down to where the banks retreat
            lo *= 0.99
        return brentq(lambda b: law(b, S), lo, lo / 0.99, xtol=1e-13)

    def excess(S):
        b = width(S)
        return b * float(c._unit_sediment_discharge(depth(b, S), S)) - Qs

    S = brentq(excess, 0.05 * r["S0"], 20 * r["S0"], xtol=1e-16)
    b = width(S)
    return S, b, depth(b, S)


def _to_steady(solver, dt=2e4 * YR, max_steps=400):
    """Step until the valley floor no longer changes; returns the last change."""
    last = np.inf
    for _ in range(max_steps):
        z = solver.z_f.copy()
        solver.evolve(1, dt)
        last = np.max(np.abs(solver.z_f - z))
        if last < 1e-7:
            break
    return last


def _steady_state(name, factor, years):
    r = RIVERS[name]
    solver = EvolvingChannelSolver(net(r, factor), r["c"], Xi=1.0,
                                   k_w=k_w_for_widening_time(r, years),
                                   floodplain_relief=0.0)     # the base models' flat floodplain
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        assert _to_steady(solver) < 1e-7
    dx = r["X"][1] - r["X"][0]
    S = (solver.z_t[:-1] - solver.z_t[1:]) / dx
    return r, solver, S


def _started_at_steady(name, factor, years):
    """The solver of ``_steady_state`` put at the steady state computed apart from
    it (floodplain on the steady slope to base level, banks h_p high, width b_p),
    after one step as long as those of the spin-up (2e4 yr)."""
    r = RIVERS[name]
    solver = EvolvingChannelSolver(net(r, factor), r["c"], Xi=1.0,
                                   k_w=k_w_for_widening_time(r, years),
                                   floodplain_relief=0.0)     # the base models' flat floodplain
    steady = dynamic_steady(r, load(r, factor), solver.k_w / solver.k_n)
    S_p, b_p, h_p = steady
    X = r["X"]
    z_f = S_p * (x_bl(r) - X)
    solver.z_f, solver.z_t = z_f, z_f - h_p
    solver.b, solver.h = np.full(X.size, b_p), np.full(X.size, h_p)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        solver.evolve(1, 2e4 * YR)
    assert solver.last_substeps == 1
    S = (solver.z_t[:-1] - solver.z_t[1:]) / (X[1] - X[0])
    return r, solver, S, steady


@pytest.mark.parametrize("name, factor, years", [
    ("gravel", 2.0, 1e-4), ("gravel", 0.5, 1e-3), ("sand", 2.0, 1e-2), ("sand", 0.5, 1e-3)])
def test_the_steady_state_computed_apart_is_where_a_step_leaves_the_river(name, factor, years):
    """Unit-like form of the next test (the long tier holds the spin-up): started
    at the steady state computed from the width law and the transport law alone,
    a step of the solver leaves the slope, width and bank height there, to the
    same tolerances, everywhere along the reach, and the depth that the step
    solves for is the bank height (bankfull, unasked)."""
    r, solver, S, (S_p, b_p, h_p) = _started_at_steady(name, factor, years)
    H = solver.z_f - solver.z_t
    assert np.allclose(S, S_p, rtol=1e-6)
    assert np.allclose(solver.b, b_p, rtol=1e-6)
    assert np.allclose(H, h_p, rtol=1e-6)
    assert np.allclose(H, solver.h, rtol=1e-6)                    # bankfull, unasked
    assert abs(S_p / r["S0"] - 1) > 0.1                           # a regraded river


@pytest.mark.parametrize("name, factor", [("gravel", 2.0), ("sand", 0.5)])
def test_the_steady_states_a_step_holds_approach_the_base_models_as_the_banks_respond_faster(
        name, factor):
    """Unit-like form of the long test below: the same errors, read at the steady
    state that a step of the solver holds (started there) in place of the one a
    spin-up reaches."""
    errors = []
    for years in (1e-3, 1e-4, 1e-6):
        r, solver, S, _ = _started_at_steady(name, factor, years)
        S_b, b_b, h_b = base_steady(r, load(r, factor))
        m = S.size // 2
        errors.append(max(abs(S[m] / S_b - 1), abs(solver.b[m] / b_b - 1),
                          abs((solver.z_f - solver.z_t)[m] / h_b - 1)))
    assert errors[0] > errors[1] > errors[2]
    assert errors[2] < 2e-3


@pytest.mark.parametrize("name, factor, years", [
    pytest.param("gravel", 2.0, 1e-4, marks=pytest.mark.long),
    pytest.param("gravel", 0.5, 1e-3, marks=pytest.mark.long),
    ("sand", 2.0, 1e-2), ("sand", 0.5, 1e-3)])
def test_steady_state_is_the_one_computed_apart_from_the_solver(name, factor, years):
    """After a change of supply the solver settles, everywhere along the reach, at
    the slope, width and bank height of the steady state computed from the width
    law and the transport law alone, and it is bankfull there."""
    r, solver, S = _steady_state(name, factor, years)
    S_p, b_p, h_p = dynamic_steady(r, load(r, factor), solver.k_w / solver.k_n)
    H = solver.z_f - solver.z_t
    assert np.allclose(S, S_p, rtol=1e-6)
    assert np.allclose(solver.b, b_p, rtol=1e-6)
    assert np.allclose(H, h_p, rtol=1e-6)
    assert np.allclose(H, solver.h, rtol=1e-6)                    # bankfull, unasked
    assert abs(S_p / r["S0"] - 1) > 0.1                           # the river did regrade


@pytest.mark.parametrize("name, factor", [
    pytest.param("gravel", 2.0, marks=pytest.mark.long), ("sand", 0.5)])
def test_steady_state_approaches_the_base_models_as_the_banks_respond_faster(name, factor):
    """The closure's equilibrium width is the limit of the width law for fast
    widening: the steady slope, width and depth close on the base model's as k_w
    grows, and reach it within 0.2 % at the fastest."""
    errors = []
    for years in (1e-3, 1e-4, 1e-6):
        r, solver, S = _steady_state(name, factor, years)
        S_b, b_b, h_b = base_steady(r, load(r, factor))
        m = S.size // 2
        errors.append(max(abs(S[m] / S_b - 1), abs(solver.b[m] / b_b - 1),
                          abs((solver.z_f - solver.z_t)[m] / h_b - 1)))
    assert errors[0] > errors[1] > errors[2]
    assert errors[2] < 2e-3


@pytest.mark.parametrize("name, factor, dt_yr, steps", [
    ("sand", 2.0, 250.0, 8), ("sand", 0.5, 25.0, 20), ("gravel", 2.0, 25.0, 20),
    ("sand", 2.0, 25.0, 20), ("sand", 2.0, 1.0, 10)])
def test_fast_banks_do_not_shorten_the_step(name, factor, dt_yr, steps):
    """Banks that respond in a millionth of a year make the width equation nearly a
    constraint (bank stress at its threshold). The solver holds every trial state on
    that constraint by solving each cell's width equation exactly, so a transient
    after a change of supply is taken at the step asked for: no step is halved, and
    each converges in a few iterations. (A Newton step in all four unknowns leaves
    the constraint, and on the sand river could then finish only by halving its
    step many times over, or not at all.)

    The last two cases, a doubled sand supply at steps of 25 yr and of 1 yr, also
    need the arriving sediment placed as in tests/test_arrival_rule.py: with the
    whole supply kept in a channel that most of the water had left, and a sheet's
    load kept out of the channel below it, the head channel filled and no step of
    1 to 25 yr could be taken."""
    r = RIVERS[name]
    solver = EvolvingChannelSolver(net(r, factor), r["c"], Xi=1.0,
                                   k_w=k_w_for_widening_time(r, 1e-6),
                                   floodplain_relief=0.0)     # the base models' flat floodplain
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        for _ in range(steps):
            solver.evolve(1, dt_yr * YR)
            assert solver.last_substeps == 1
            assert solver.last_iterations <= 12


def test_jacobian_matches_differences_of_the_residual_with_fast_banks():
    """With banks that respond in a millionth of a year the bank stress of a cell
    sits within a part in a million, or in ten billion, of its threshold. The
    Jacobian must still be that of the residual: here it is compared, for the
    columns of the first five cells, with differences of the residual itself, at an
    iterate of a step in which the head channel of the sand river is filling and its
    neighbors are narrowing. (A Jacobian built from differences of the widening rate steps
    across the threshold, and was 44 % off at the second cell.)"""
    r = RIVERS["sand"]
    s = EvolvingChannelSolver(net(r, 2.0), r["c"], Xi=1.0, k_w=k_w_for_widening_time(r, 1e-6))
    n, dt = s._n, 0.1 * YR
    s.evolve(13, dt)
    old = (s.z_t, s.z_f, s.b)
    x = np.concatenate([s.z_t, s.z_f, s.h])
    res, b, J = s._reduced(x[:n], x[n:2 * n], x[2 * n:], s.b.copy(), old, dt, True)
    for _ in range(2):                    # two Newton steps into the next time step
        x = x + spsolve(J, -res)
        res, b, J = s._reduced(x[:n], x[n:2 * n], x[2 * n:], b, old, dt, True)
    J = J.toarray()
    for block in range(3):
        for node in range(5):
            k = block * n + node
            e = 1e-7 * (1.0 if block < 2 else x[k])
            y = x.copy(); y[k] += e
            column = (s._reduced(y[:n], y[n:2 * n], y[2 * n:], b, old, dt, False)[0] - res) / e
            assert np.max(np.abs(J[:, k] - column)) < 1e-3 * np.max(np.abs(column))
