"""
Discharge, valley width and the boundary of each channel head are the network's,
read by every solver before every step (docs/PROPOSAL-discharge-each-step.md).

What each test reads is what the change acts on:
- the discharge that a solver's faces carry, and the bed, after the field ``Q``
  is changed on the network between two steps;
- the evolving channel after such a change, against a second solver that takes
  up the same state with the new discharge already in place (an identity);
- the sediment entering at a head that holds a supply, and at one that holds a
  slope, when the discharge doubles;
- the warnings, where a head is given both, and where a junction does not
  conserve water.
"""

import warnings

import numpy as np
import pytest

import fluvtree as ft
from fluvtree.processes import build_network
from fluvtree.solvers import FiniteVolumeSolver
from fluvtree.solvers.base import OverconstrainedHeadWarning, DischargeContinuityWarning
from fluvtree.solvers.diffusion import DiffusionSolver
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
from fluvtree.closures.gravel import GravelClosure
from test_evolving_channel import GRAVEL, K_W_FAST, YR, _net as _valley

GRAVEL_W = GravelClosure(D=0.03)          # the closure of the long-profile solvers
X = np.linspace(0.0, 9000.0, 10)
X_BL = 10000.0
Q0, S_HEAD = 50.0, 0.001


def _reach(**head):
    """One reach, 10 km, with the head boundary ``head`` (S0= or Q_s_0=)."""
    return build_network([[]], [[]], x=[X.copy()], z=[S_HEAD * (X_BL - X)],
                         Q=[np.full(X.size, Q0)], B=[np.full(X.size, 200.0)],
                         x_bl=X_BL, z_bl=0.0, **head)


SOLVERS = {
    "finite-volume": lambda net: FiniteVolumeSolver(net, GRAVEL_W),
    "diffusion": lambda net: DiffusionSolver(net, GRAVEL_W),
}


def _quiet(f, *a, **k):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return f(*a, **k)


def _run(make, change, steps=3, dt=200 * YR, **head):
    """The bed after ``steps`` steps, ``change(net)`` applied after the first."""
    net = _reach(**(head or dict(S0=S_HEAD)))
    s = _quiet(make, net)
    _quiet(s.evolve, 1, dt)
    change(net)
    for _ in range(steps - 1):
        _quiet(s.evolve, 1, dt)
    return np.asarray(net.get_segment_field(0, "z")).copy(), s


def _double(net):
    net.set_segment_field(0, "Q", 2.0 * np.asarray(net.get_segment_field(0, "Q")))


def _inflow(net):
    """The discharge of the lower half doubled, as by a tributary's water."""
    Q = np.asarray(net.get_segment_field(0, "Q")).copy()
    Q[X.size // 2:] *= 2.0
    net.set_segment_field(0, "Q", Q)


# --- discharge read before every step ----------------------------------------

@pytest.mark.parametrize("solver", list(SOLVERS))
def test_a_doubled_discharge_reaches_the_faces_and_the_bed(solver):
    still, _ = _run(SOLVERS[solver], lambda net: None)
    doubled, s = _run(SOLVERS[solver], _inflow)
    lower = np.arange(X.size) >= X.size // 2
    assert np.array_equal(s.Q[0], np.where(lower, 2.0 * Q0, Q0))
    if solver == "finite-volume":                     # each face: the mean of its nodes
        inner = s._inner & (s._fd >= 0)
        assert np.array_equal(s._fQ[inner], 0.5 * (s.Q[0][s._fu[inner]] + s.Q[0][s._fd[inner]]))
    # the lower half, with twice the water and the load of the upper, cuts down
    assert np.all(still - doubled >= -1e-12) and np.max(still - doubled) > 0.1


def _channel(net, **kw):
    return _quiet(EvolvingChannelSolver, net, GRAVEL, Xi=0.1, k_w=K_W_FAST, **kw)


def test_the_evolving_channel_takes_a_doubled_discharge_as_a_solver_set_up_with_it():
    # one solver, the discharge doubled on the network after three steps; against
    # a second solver that takes up the same state with the doubled discharge
    # already in place
    dt = 50 * YR
    net = _valley(2.0)
    s = _channel(net)
    _quiet(s.evolve, 3, dt)
    twin = _valley(2.0)
    for name in ("z", "thalweg", "b", "h"):
        twin.set_segment_field(0, name, np.asarray(net.get_segment_field(0, name)).copy())
    _double(net)
    _double(twin)
    t = _channel(twin, resume=True)
    before = s.z_t.copy()
    _quiet(s.evolve, 2, dt)
    _quiet(t.evolve, 2, dt)
    assert np.array_equal(s._Qn, t._Qn) and s._Qn[0] == 200.0
    moved = np.max(np.abs(s.z_t - before))
    assert moved > 0.01
    assert np.max(np.abs(s.z_t - t.z_t)) < 1e-6 * moved
    assert np.max(np.abs(s.b - t.b)) < 1e-6 * np.max(s.b)


def test_a_wider_valley_reaches_the_storage():
    net = _reach(S0=S_HEAD)
    s = _quiet(FiniteVolumeSolver, net, GRAVEL_W)
    stored = s.stored_volume()
    net.set_segment_field(0, "B", np.full(X.size, 400.0))
    _quiet(s.evolve, 1, 1e-6 * YR)                    # too short a step to move the bed
    assert s.stored_volume() == pytest.approx(2.0 * stored, rel=1e-6)


# --- the head: a supply or a slope --------------------------------------------

def test_held_supply_against_held_slope_when_the_discharge_doubles():
    probe = _quiet(FiniteVolumeSolver, _reach(S0=S_HEAD), GRAVEL_W)
    supply = probe.boundary_fluxes()[0]               # the load of the head slope at Q0
    sup, s_sup = _run(SOLVERS["finite-volume"], _double, Q_s_0=supply)
    slo, s_slo = _run(SOLVERS["finite-volume"], _double, S0=S_HEAD)
    # a held supply enters as it is; a held slope passes the load of the new discharge
    assert s_sup.boundary_fluxes()[0] == supply
    assert s_slo.boundary_fluxes()[0] > 1.5 * supply
    assert np.max(np.abs(sup - slo)) > 0.1
    # in the diffusion solver (GRLP's form) a supply is the head slope that
    # passes it, at each step at that step's discharge
    _, d_sup = _run(SOLVERS["diffusion"], _double, Q_s_0=supply)
    _, d_slo = _run(SOLVERS["diffusion"], _double, S0=S_HEAD)
    assert d_slo._S0[0] == S_HEAD
    assert d_sup._S0[0] == d_sup._S0_from_Qs0(supply, 2.0 * Q0)
    assert d_sup._S0[0] < S_HEAD


def test_a_supply_set_on_the_network_between_steps_enters_at_the_next():
    net = _reach(S0=S_HEAD)
    s = _quiet(FiniteVolumeSolver, net, GRAVEL_W)
    _quiet(s.evolve, 1, YR)
    net.set_Q_s_0(0.25, head=0)
    assert "S0" not in net.graph.nodes[net.head_node(0)]
    _quiet(s.evolve, 1, YR)
    assert s.boundary_fluxes()[0] == 0.25


def test_a_head_given_both_warns_and_the_supply_is_used():
    with pytest.warns(OverconstrainedHeadWarning, match=r"\('source', 0\)"):
        s = FiniteVolumeSolver(_reach(S0=S_HEAD, Q_s_0=0.25), GRAVEL_W)
    assert s.boundary_fluxes()[0] == 0.25
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        FiniteVolumeSolver(_reach(Q_s_0=0.25), GRAVEL_W)
        FiniteVolumeSolver(_reach(S0=S_HEAD), GRAVEL_W)


# --- continuity at a junction -------------------------------------------------

def _y(Q_trunk):
    xt, xm = np.linspace(0.0, 4000.0, 5), np.linspace(5000.0, 9000.0, 5)
    return build_network([[], [], [0, 1]], [[2], [2], []], x=[xt, xt.copy(), xm],
                         z=[S_HEAD * (X_BL - xt)] * 2 + [S_HEAD * (X_BL - xm)],
                         Q=[np.full(5, 20.0), np.full(5, 30.0), np.full(5, Q_trunk)],
                         B=[np.full(5, 200.0)] * 3, S0=S_HEAD, x_bl=X_BL, z_bl=0.0)


def test_a_junction_that_does_not_conserve_water_is_named():
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        s = FiniteVolumeSolver(_y(50.0), GRAVEL_W)    # 20 + 30 = 50: silent
    s.network.set_segment_field(2, "Q", np.full(5, 50.0 * (1.0 + 1e-9)))
    with pytest.warns(DischargeContinuityWarning, match=r"\('jcn', 2\)"):
        s.evolve(1, YR)


# --- a slope converted to a supply once, at input -------------------------------

def test_set_supply_from_slope_is_the_transport_law_at_the_head():
    # GRLP's form: the power law, k_Qs I Q S**p
    p = _quiet(ft.GravelBed, _reach(S0=S_HEAD), D=0.03, valley_confined=False)
    by_hand = GRAVEL_W.k_Qs * Q0 * S_HEAD ** (7.0 / 6.0)
    assert p.set_supply_from_slope(S_HEAD)[0] == pytest.approx(by_hand, rel=1e-12)
    # confined: the channel of the self-formed width, or the valley's, in normal
    # flow at the hydraulic radius, by the closure's unit transport law
    p = ft.GravelBed(_reach(S0=S_HEAD), D=0.03)
    c = p.closure
    b = min(float(c.channel_width(Q0, S_HEAD)), 200.0)
    h = float(c.flow_depth_fixed_width(Q0, S_HEAD, b))
    by_hand = b * float(c._unit_sediment_discharge(b * h / (b + 2.0 * h), S_HEAD))
    got = p.set_supply_from_slope(S_HEAD)[0]
    assert got == pytest.approx(by_hand, rel=1e-9)
    head = p.network.graph.nodes[p.network.head_node(0)]
    assert head["Q_s_0"] == got and "S0" not in head  # a supply now, and not a slope
    _double(p.network)                                # held as the discharge changes
    p.step(YR)
    assert p.solver.boundary_fluxes()[0] == got
    # the evolving channel takes the same conversion
    e = _quiet(ft.EvolvingChannel, _valley(1.0), GRAVEL, Xi=0.1, k_w=K_W_FAST)
    got = e.set_supply_from_slope(0.005)[0]
    assert got == pytest.approx(float(GRAVEL.sediment_discharge(100.0, 0.005)), rel=1e-9)
    _quiet(e.step, 1e-3 * YR)
    assert e.solver.boundary_fluxes()[0] == got       # read at the next step
