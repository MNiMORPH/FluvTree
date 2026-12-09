"""
The evolving-channel solver holds no state of its own: thalweg, floodplain,
width, depth, and which cells have no channel are segment fields of the
network, read before every step and written after it.

What each test reads is the field on the network, or the solver's name for it,
which is the same object:
- a field changed on the network between two steps is the state of the next;
- with a held width, the field of the imposed width as it stands at the step;
- a second solver built on the network with ``resume=True`` carries a run on,
  against one solver that ran through;
- the solver's state arrays cannot be changed in place.
"""

import warnings

import numpy as np
import pytest

from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
from test_evolving_channel import GRAVEL, K_W_FAST, YR, _net

STATE = ("z", "thalweg", "b", "h")


def _field(net, name):
    return np.asarray(net.get_segment_field(0, name))


def _run(solver, nt, dt):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for _ in range(nt):
            solver.evolve(nt=1, dt=dt)


def test_the_state_is_on_the_network_from_the_start():
    net = _net(2.0)
    s = EvolvingChannelSolver(net, GRAVEL, Xi=0.1, k_w=1e-4)
    for name, mine in zip(STATE, (s.z_f, s.z_t, s.b, s.h)):
        assert np.array_equal(_field(net, name), mine)
    with pytest.raises(ValueError):
        s.h[3] = 1.0                                   # not in place: through the network


def test_a_change_on_the_network_between_steps_is_the_state_of_the_next():
    net = _net(2.0)
    s = EvolvingChannelSolver(net, GRAVEL, Xi=0.1, k_w=1e-4)
    _run(s, 1, 10 * YR)
    j, dug = 40, 0.2
    zt = _field(net, "thalweg").copy()
    zt[j] -= dug                                       # another process digs a pit
    net.set_segment_field(0, "thalweg", zt)
    assert s.z_t[j] == zt[j]
    stored = s.stored_volume()
    _run(s, 1, 1e-4 * YR)                              # a step too short to fill it
    assert abs(s.z_t[j] - zt[j]) < 0.01 * dug          # the pit is there, not written over
    supplied, leaving = s.boundary_fluxes()
    budget = (supplied - leaving) * 1e-4 * YR
    assert abs(s.stored_volume() - stored - budget) < 1e-6 * abs(stored)


def test_a_held_width_is_the_field_as_it_stands_at_the_step():
    net = _net(1.0)
    b0 = float(GRAVEL.channel_width(100.0, 0.005))
    net.set_segment_field(0, "b_engineered", np.full(101, b0))
    s = EvolvingChannelSolver(net, GRAVEL, Xi=0.1, width="fixed", floodplain_relief=0.0)
    _run(s, 1, YR)
    net.set_segment_field(0, "b_engineered", np.full(101, 0.8 * b0))
    _run(s, 1, YR)
    assert np.array_equal(s.b, np.full(101, 0.8 * b0))
    assert np.array_equal(_field(net, "b"), s.b)


def test_a_second_solver_takes_up_the_run_from_the_network():
    dt, kw = 50 * YR, dict(Xi=0.1, k_w=K_W_FAST)
    one = EvolvingChannelSolver(_net(2.0), GRAVEL, **kw)
    _run(one, 6, dt)
    net = _net(2.0)
    first = EvolvingChannelSolver(net, GRAVEL, **kw)
    _run(first, 3, dt)
    del first
    second = EvolvingChannelSolver(net, GRAVEL, resume=True, **kw)
    _run(second, 3, dt)
    moved = np.max(np.abs(one.z_t - _net(2.0).get_segment_field(0, "z")))
    for a, c in ((one.z_t, second.z_t), (one.z_f, second.z_f), (one.b, second.b), (one.h, second.h)):
        assert np.max(np.abs(a - c)) < 1e-6 * max(moved, 1.0)
    # the test bites: set up anew on that network, a solver does not carry the
    # run on (it sets up a channel on the valley floor, or finds that it cannot)
    width = second.b.copy()
    try:
        carried = np.max(np.abs(EvolvingChannelSolver(net, GRAVEL, **kw).b - width)) < 1e-3
    except ValueError:
        carried = False
    assert not carried
    with pytest.raises(ValueError):
        EvolvingChannelSolver(_net(2.0), GRAVEL, resume=True, **kw)


def test_the_process_runs_the_solver_through_the_model():
    import fluvtree as ft
    dt = 50 * YR
    direct = EvolvingChannelSolver(_net(2.0), GRAVEL, Xi=0.1, k_w=K_W_FAST)
    _run(direct, 3, dt)
    net = _net(2.0)
    model = ft.FluvTree(net)
    model.add(ft.EvolvingChannel(closure=GRAVEL, Xi=0.1, k_w=K_W_FAST))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        model.run(dt, nt=3)
    assert model.t == 3 * dt
    for name, mine in zip(STATE, (direct.z_f, direct.z_t, direct.b, direct.h)):
        assert np.array_equal(_field(net, name), mine)


def test_another_process_acts_on_the_bed_between_the_steps():
    # a rule lowers the valley floor and the thalweg of one cell at a steady
    # rate; the evolving channel sees it at every step. Bed material is
    # conserved but for what the rule takes.
    import fluvtree as ft
    dt, rate, j = 1e-3 * YR, 1e-7, 40                  # m/s: 3 mm per step
    net = _net(1.0)
    model = ft.FluvTree(net)
    channel = ft.EvolvingChannel(closure=GRAVEL, Xi=0.1, k_w=K_W_FAST)
    model.add(channel)
    dig = lambda network, dt: {0: np.where(np.arange(101) == j, -rate, 0.0)}
    model.add(ft.Rule(rate=dig, field="z"))
    model.add(ft.Rule(rate=dig, field="thalweg"))
    s = channel.solver
    stored, floor = s.stored_volume(), s.z_f[j]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        model.run(dt, nt=5)
    taken = 5 * rate * dt * (1.0 - s.lambda_p) * s._Bn[j] * s._Lcell[j]
    supplied, leaving = s.boundary_fluxes()
    budget = (supplied - leaving) * 5 * dt
    assert s.z_f[j] < floor - 4 * rate * dt            # the pit is in the state
    assert abs(s.stored_volume() - stored + taken - budget) < 0.02 * taken


def test_the_flow_options_are_arguments_of_the_solver():
    import mixed_regime_cases as C
    from fluvtree.closures.gravel import GravelClosure
    case = C.CASES["U_Fr1.3"]
    s, x = C.solver(case, 10.0)
    s._energy_floor, s._friction_fit = 0.1, 10.0 / 3.0
    h, ok = s._flow_only(tol=1e-9, max_iter=200)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        t = EvolvingChannelSolver(s.network, GravelClosure(D=C.D), Xi=0.1, width="fixed", floodplain_relief=0.0, g=C.G,
                                  stability_floor=0.1, friction_fit=10.0 / 3.0)
    h2, ok2 = t._flow_only(tol=1e-9, max_iter=200)
    assert ok and ok2 and np.array_equal(h, h2)


def test_a_step_writes_the_bed_in_place():
    """A solver's write of z goes into the array the network already holds, so a
    reference taken before the step (as a coupled model or a BMI pointer keeps)
    sees the new bed."""
    from fluvtree.processes import SandBed, build_network
    rn = build_network([[]], [[]], x=[1e3 * np.arange(11.0)],
                       z=[2e-4 * (11e3 - 1e3 * np.arange(11.0))],
                       Q=[np.full(11, 300.0)], B=[np.full(11, 400.0)],
                       x_bl=11e3, z_bl=0.0, Q_s_0=1e-2)
    held = rn.get_segment_field(rn.segment_ids[0], "z")
    before = held.copy()
    SandBed(rn, D=0.5e-3, n=0.035, tau_crit_bank=6.0).step(1e3 * 3.15576e7)
    after = rn.get_segment_field(rn.segment_ids[0], "z")
    assert after is held and not np.array_equal(held, before)


def test_a_field_made_from_another_is_its_own_array():
    """A rock surface set from the bed array (the natural bare-rock start) is a
    copy: writing the bed in place does not write the rock."""
    from fluvtree.processes import build_network
    rn = build_network([[]], [[]], x=[1e3 * np.arange(5.0)], z=[np.arange(5.0)[::-1]],
                       Q=[np.full(5, 300.0)], B=[np.full(5, 400.0)],
                       x_bl=5e3, z_bl=-1.0, Q_s_0=0.0)
    s = rn.segment_ids[0]
    rn.set_segment_field(s, "z_floor", rn.get_segment_field(s, "z"))
    rn.set_segment_field(s, "z", np.arange(5.0)[::-1] + 1.0)
    assert np.array_equal(rn.get_segment_field(s, "z_floor"), np.arange(5.0)[::-1])
