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
from fluvtree.closures.sand import SandClosure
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


@pytest.mark.parametrize("after", [
    pytest.param(0.1, id="after_0.1yr"), pytest.param(50.0, id="after_50yr", marks=pytest.mark.long)])
def test_the_evolving_channel_takes_a_doubled_discharge_as_a_solver_set_up_with_it(after):
    # one solver, the discharge doubled on the network after three steps; against
    # a second solver that takes up the same state with the doubled discharge
    # already in place. The two steps after the doubling are of 50 yr in the long
    # tier (the first is taken in 10 parts) and of 0.1 yr in the default (one
    # part each; the bed moves 0.21 m)
    dt = 50 * YR
    net = _valley(2.0)
    s = _channel(net)
    _quiet(s.evolve, 3, dt)
    twin = _valley(2.0)
    for name in ("z", "thalweg", "b", "h", "Q_of_h"):
        twin.set_segment_field(0, name, np.asarray(net.get_segment_field(0, name)).copy())
    _double(net)
    _double(twin)
    t = _channel(twin, resume=True)
    before = s.z_t.copy()
    _quiet(s.evolve, 2, after * YR)
    _quiet(t.evolve, 2, after * YR)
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


# --- no flow, no change: an outcome of the equations at zero discharge -------

XT, XM = np.linspace(0.0, 9e3, 10), np.linspace(10e3, 19e3, 10)


def _confluence(Q1=20.0, Q0=100.0, S=0.005, B=500.0, S_head=None):
    """Two tributaries, 10 km, joining a trunk 10 km long, on a slope ``S``,
    the heads at ``S_head`` (default ``S``)."""
    zm = S * (20e3 - XM)
    zt = zm[0] + S * (XM[0] - XT)
    return build_network([[], [], [0, 1]], [[2], [2], []], x=[XT.copy(), XT.copy(), XM.copy()],
                         z=[zt.copy(), zt.copy(), zm.copy()],
                         Q=[np.full(10, Q0), np.full(10, Q1), np.full(10, Q0 + Q1)],
                         B=[np.full(10, B)] * 3, S0=S if S_head is None else S_head,
                         x_bl=20e3, z_bl=0.0,
                         water_surface_bl="normal")


def _tributary_at(net, f, Q1=20.0, Q0=100.0):
    net.set_segment_field(1, "Q", np.full(10, f * Q1))
    net.set_segment_field(2, "Q", np.full(10, Q0 + f * Q1))


def _switched_off(f, dt=20 * YR):
    """The evolving channel: two steps on, three with tributary 1 at f times
    its discharge. Returns the solver, and the tributary's state before the
    first step off and after each of the steps off."""
    net = _confluence()
    s = _channel(net)
    _quiet(s.evolve, 2, dt)
    trib = slice(s._starts[1], s._starts[1] + s._lengths[1])
    _tributary_at(net, f)
    states = [(s.z_t[trib].copy(), s.z_f[trib].copy(), s.b[trib].copy())]
    for _ in range(3):
        _quiet(s.evolve, 1, dt)
        states.append((s.z_t[trib].copy(), s.z_f[trib].copy(), s.b[trib].copy()))
    return s, trib, states


@pytest.fixture(scope="module", params=[
    pytest.param(0.1, id="steps_0.1yr"),
    pytest.param(20.0, id="steps_20yr", marks=pytest.mark.long)])
def off_runs(request):
    """Steps of 20 yr (the long tier: the first step off is taken in 8 parts,
    and the fixture took 78 s under load), and of 0.1 yr (each in one part,
    1 s), the unit-like form of the three tests that read it."""
    return {0.0: _switched_off(0.0, dt=request.param * YR)}


def test_a_tributary_with_no_discharge_does_not_change_and_the_trunk_carries_on(off_runs):
    s, trib, states = off_runs[0.0]
    for later in states[1:]:                          # bed, floodplain and width held
        for a, b in zip(states[0], later):
            assert np.array_equal(a, b)
    assert np.all(s.h[trib] == 0.0)                   # depth zero, water surface at the bed
    assert np.array_equal(np.asarray(s.network.get_segment_field(1, "water_surface")), s.z_t[trib])
    sec = s._section(s.h, s.z_f - s.z_t, s.b)
    for k in ("S", "Qc", "Qf", "X", "dbdt"):          # the limits at no discharge
        assert np.all(sec[k][trib] == 0.0)
    trunk = slice(s._starts[2], s._starts[2] + s._lengths[2])
    assert np.all(s.h[trunk] > 0) and np.all(sec["Qc"][trunk] > 0)   # the trunk runs on


def _taken_up(s, f):
    """A second solver on the state of solver ``s``, tributary 1 at ``f``."""
    net = _confluence()
    for seg in range(3):
        for name in ("z", "thalweg", "b", "h", "Q_of_h", "no_channel", "cut_without_channel"):
            try:
                value = s.network.get_segment_field(seg, name)
            except KeyError:
                continue
            net.set_segment_field(seg, name, np.array(value).copy())
    _tributary_at(net, f)
    return _channel(net, resume=True)


def test_the_result_at_a_very_small_discharge_is_the_result_at_none(off_runs):
    # from one state, a tributary with no discharge, and one with 1e-9 of its
    # own (2e-8 m3/s): the same step gives the same beds. (Switched off from
    # the full discharge, a run at 1e-9 takes its first step in other parts
    # than one at none, while its depth falls by five orders of magnitude, and
    # the two then differ by the error of the time step.)
    s = off_runs[0.0][0]
    none, small = _taken_up(s, 0.0), _taken_up(s, 1e-9)
    _quiet(none.evolve, 1, 20 * YR)
    _quiet(small.evolve, 1, 20 * YR)
    assert none.last_substeps == small.last_substeps == 1
    trib = slice(s._starts[1], s._starts[1] + s._lengths[1])
    moved = np.max(np.abs(none.z_t - s.z_t))
    assert moved > 0.01                               # the trunk and tributary 0 move
    for a, b in ((none.z_t, small.z_t), (none.z_f, small.z_f), (none.b, small.b)):
        assert np.max(np.abs(a - b)) < 1e-6           # the tolerance of the step [m]
    assert 0.0 < np.max(small.h[trib]) < 1e-4         # a film of water, against none


def test_sediment_is_conserved_with_a_tributary_switched_off(off_runs):
    s = off_runs[0.0][0]
    stored = s.stored_volume()
    dt = 1e-3 * YR                                    # one part: backward Euler's budget
    # solved to 1e-9 m so that the budget closes to rounding (at the default
    # 1e-6 m the solve leaves 4e-5 of the step's supply unbalanced), and the
    # miss measured against the step's own supply, not the whole stored volume
    # (1e-9 of which, 0.6 m3, hid an error of 1e-5 in every face's flux)
    _quiet(s.evolve, 1, dt, tol=1e-9)
    assert s.last_substeps == 1
    supplied, leaving = s.boundary_fluxes()
    miss = s.stored_volume() - stored - (supplied - leaving) * dt
    assert abs(miss) < 1e-7 * abs(supplied * dt)


def test_water_into_a_reach_with_none_below_it_is_an_error():
    net = _confluence()
    s = _channel(net)
    net.set_segment_field(2, "Q", np.zeros(10))       # the trunk dry below wet tributaries
    with pytest.raises(ValueError, match="not a state of steady flow"):
        _quiet(s.evolve, 1, YR)


def _switched_off_runs(solver, f):
    """The sand confluence, two steps, then tributary 1 at ``f`` times its
    discharge for three steps. Returns the beds and the tributary's moves."""
    sand = SandClosure(D=0.5e-3, n=0.035, tau_crit_bank=6.0)
    make = {"finite-volume": FiniteVolumeSolver, "diffusion": DiffusionSolver}[solver]
    net = _confluence(Q1=300.0, Q0=500.0, S=2e-4, B=1500.0, S_head=3e-4)
    s = _quiet(make, net, sand)
    _quiet(s.evolve, 2, 50 * YR)
    _tributary_at(net, f, Q1=300.0, Q0=500.0)
    moves = []
    for _ in range(3):
        z = np.asarray(net.get_segment_field(1, "z")).copy()
        _quiet(s.evolve, 1, 50 * YR)
        moves.append(np.asarray(net.get_segment_field(1, "z")) - z)
    return np.concatenate([net.get_segment_field(k, "z") for k in range(3)]), moves


@pytest.mark.parametrize("solver", list(SOLVERS))
def test_finite_volume_and_diffusion_with_a_tributary_switched_off(solver):
    # the bed of a tributary with no water does not move: a branch switched off
    # restarts BDF2 (the step after it is the self-starting first-order step,
    # and BDF2 resumes from a history taken with the discharge as it now is)
    _, moves = _switched_off_runs(solver, 0.0)
    for move in moves:                                # it was moving 0.18 m a step
        assert np.max(np.abs(move)) < 1e-12           # (by the history alone) before


@pytest.mark.xfail(strict=True, reason=(
    "a discharge cut to 1e-9 of itself is a change of forcing, not a branch "
    "switched off: the history is kept, and BDF2 moves the tributary by it "
    "(0.26 m from the run at none). A jump in a forcing is taken as if smooth "
    "(docs/analysis-forcing-history/NOTES.md)."))
@pytest.mark.parametrize("solver", list(SOLVERS))
def test_finite_volume_and_diffusion_at_a_very_small_discharge_and_at_none(solver):
    z0, _ = _switched_off_runs(solver, 0.0)
    z9, _ = _switched_off_runs(solver, 1e-9)
    assert np.max(np.abs(z0 - z9)) < 1e-6


def _restarted(make, change):
    """A run of two steps, ``change`` applied to its network, and one step
    more; and a second solver set up on the network as it stands after the
    change, one step (the head at twice the bed's slope: the bed
    aggrades). Returns the two beds."""
    net = _reach(S0=2.0 * S_HEAD)
    s = _quiet(make, net)
    _quiet(s.evolve, 2, 200 * YR)
    change(net)
    twin = _reach(S0=2.0 * S_HEAD)
    for name in ("z", "Q"):
        twin.set_segment_field(0, name, np.array(net.get_segment_field(0, name)).copy())
    for name in ("z_bl", "x_bl"):
        twin.set_node_field(twin.outlet_node(), name,
                            float(net.get_node_field(net.outlet_node(), name)))
    t = _quiet(make, twin)
    _quiet(s.evolve, 1, 200 * YR)
    _quiet(t.evolve, 1, 200 * YR)
    return (np.asarray(net.get_segment_field(0, "z")),
            np.asarray(twin.get_segment_field(0, "z")))


def _bed_lowered(net):
    """Another process lowers the bed by 0.1 m."""
    net.set_segment_field(0, "z", np.asarray(net.get_segment_field(0, "z")) - 0.1)


def _base_level_moved(net):
    """Base level 500 m farther down the valley: the outlet cell is longer."""
    net.set_x_bl(float(net.get_node_field(net.outlet_node(), "x_bl")) + 500.0)


def _dried(net):
    """The reach switched off: no water anywhere."""
    net.set_segment_field(0, "Q", np.zeros(X.size))


def _base_level_lowered(net):
    net.set_z_bl(float(net.get_node_field(net.outlet_node(), "z_bl")) - 0.5)


def _source_added(net):
    net.set_source(1e-3 / YR)


@pytest.mark.parametrize("solver", list(SOLVERS))
@pytest.mark.parametrize("change", [_bed_lowered, _base_level_moved, _dried])
def test_after_a_change_the_older_solvers_step_as_at_the_start_of_a_run(solver, change):
    # an identity: the step after a change of the problem that the time
    # integrator did not make (the bed, the grid, the reach switched off) is
    # the first step of a solver set up on the state as it stands
    a, b = _restarted(SOLVERS[solver], change)
    assert np.array_equal(a, b)
    # and where nothing changed, the run keeps its history (BDF2)
    a, b = _restarted(SOLVERS[solver], lambda net: None)
    assert np.max(np.abs(a - b)) > 1e-6


@pytest.mark.parametrize("solver", list(SOLVERS))
@pytest.mark.parametrize("change", [_inflow, _base_level_lowered, _source_added])
def test_after_a_change_of_forcing_the_older_solvers_keep_their_history(solver, change):
    # a change of forcing (discharge, base level in z, a source) is the forcing
    # at the end of the next step, and BDF2 goes on through it: that step is
    # not the first step of a solver set up on the state as it stands
    # (tests/test_forcing_order.py: the order this keeps)
    a, b = _restarted(SOLVERS[solver], change)
    assert np.max(np.abs(a - b)) > 1e-6


def test_water_comes_back_to_a_tributary_that_had_none(off_runs):
    s, trib, states = off_runs[0.0]
    t = _taken_up(s, 1.0)                             # the tributary at its discharge again
    _quiet(t.evolve, 1, 20 * YR)
    assert np.all(t.h[trib] > 0.1)                    # it flows, at a depth of its own
    assert np.max(np.abs(t.z_t[trib] - states[-1][0])) > 1e-3   # and its bed moves again
