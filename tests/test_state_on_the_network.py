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
    _run(s, 1, 1e-3 * YR)                              # a step too short to fill it
    assert abs(s.z_t[j] - zt[j]) < 0.01 * dug          # the pit is there, not written over
    supplied, leaving = s.boundary_fluxes()
    budget = (supplied - leaving) * 1e-3 * YR
    assert abs(s.stored_volume() - stored - budget) < 1e-6 * abs(stored)


def test_a_held_width_is_the_field_as_it_stands_at_the_step():
    net = _net(1.0)
    b0 = float(GRAVEL.channel_width(100.0, 0.005))
    net.set_segment_field(0, "b_engineered", np.full(101, b0))
    s = EvolvingChannelSolver(net, GRAVEL, Xi=0.1, width="fixed")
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
