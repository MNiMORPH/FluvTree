"""
Base level is the network's: its position, its bed elevation and the water
surface there are fields of the outlet node, set by the network's own methods.
Each test reads the field that the method writes.
"""

import numpy as np
import pytest

from fluvtree.processes import build_network


def _net():
    x = np.linspace(0.0, 9000.0, 10)
    return build_network([[]], [[]], x=[x], z=[0.001 * (10000.0 - x)], Q=[np.full(10, 50.0)],
                         B=[np.full(10, 200.0)], S0=0.001, x_bl=10000.0, z_bl=0.0)


def test_base_level_moves_in_x_and_in_z():
    net = _net()
    out = net.outlet_node()
    assert (net.get_node_field(out, "x_bl"), net.get_node_field(out, "z_bl")) == (10000.0, 0.0)
    net.set_x_bl(10500.0)
    net.set_z_bl(-2.0)
    assert (net.get_node_field(out, "x_bl"), net.get_node_field(out, "z_bl")) == (10500.0, -2.0)


def test_the_water_surface_at_base_level_is_an_elevation_or_normal_flow():
    net = _net()
    out = net.outlet_node()
    with pytest.raises(KeyError):                      # not given until it is set
        net.get_node_field(out, "water_surface_bl")
    net.set_water_surface_bl(3.5)
    assert net.get_node_field(out, "water_surface_bl") == 3.5
    net.set_normal_flow_bl()
    assert net.get_node_field(out, "water_surface_bl") == "normal"


# --- the solvers read base level from the network before every step ---------

import warnings

import fluvtree as ft
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
from test_evolving_channel import GRAVEL, K_W_FAST, YR, _net as _valley


def _bed_after(process, change, steps=3, dt=200 * YR):
    """The bed after ``steps`` steps, ``change(net)`` applied after the first."""
    net = _net()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        p = process(net)
        p.step(dt)
        change(net)
        for _ in range(steps - 1):
            p.step(dt)
    return np.asarray(net.get_segment_field(0, "z")).copy(), p


@pytest.mark.parametrize("process", [
    lambda net: ft.GravelBed(net, D=0.03),                          # finite volume
    lambda net: ft.GravelBed(net, D=0.03, valley_confined=False),   # diffusion
], ids=["finite-volume", "diffusion"])
def test_a_fall_and_a_retreat_of_base_level_reach_the_bed(process):
    still, _ = _bed_after(process, lambda net: None)
    fallen, p = _bed_after(process, lambda net: net.set_z_bl(-5.0))
    assert p.solver.z_bl == -5.0
    assert still[-1] - fallen[-1] > 0.5                # the last node follows it down
    nearer, p = _bed_after(process, lambda net: net.set_x_bl(9500.0))
    assert p.solver.x_bl == 9500.0
    assert still[-1] - nearer[-1] > 0.1                # a shorter last reach: steeper, lower


def _channel(net, **kw):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return EvolvingChannelSolver(net, GRAVEL, Xi=0.1, k_w=K_W_FAST, **kw)


def test_the_evolving_channel_follows_base_level_as_a_solver_set_up_there_would():
    # one solver, base level moved on the network after three steps; against a
    # second solver that takes up the same state with base level already there
    dt = 50 * YR
    for move in (lambda net: net.set_z_bl(-3.0), lambda net: net.set_x_bl(100500.0)):
        net = _valley(2.0)
        s = _channel(net)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            s.evolve(3, dt)
            twin = _valley(2.0)
            for name in ("z", "thalweg", "b", "h"):
                twin.set_segment_field(0, name, np.asarray(net.get_segment_field(0, name)).copy())
            move(net)
            move(twin)
            t = _channel(twin, resume=True)
            s.evolve(2, dt)
            t.evolve(2, dt)
        assert s._Ldown[s._out] == t._Ldown[t._out] and s.z_bl == t.z_bl
        moved = np.max(np.abs(s.z_t - np.asarray(_valley(2.0).get_segment_field(0, "z"))))
        assert np.max(np.abs(s.z_t - t.z_t)) < 1e-6 * moved
        assert np.max(np.abs(s.b - t.b)) < 1e-6 * np.max(s.b)


def test_the_flow_needs_the_water_surface_at_base_level_and_follows_it():
    net = _net()
    net.set_segment_field(0, "b_engineered", np.full(10, 40.0))
    with pytest.raises(ValueError, match="set_normal_flow_bl"):
        EvolvingChannelSolver(net, GRAVEL, Xi=0.1, width="fixed")       # no silent default
    net.set_normal_flow_bl()
    s = EvolvingChannelSolver(net, GRAVEL, Xi=0.1, width="fixed")
    normal = s.solve_flow()["water_surface"][-1]
    net.set_water_surface_bl(normal + 1.0)             # a lake rises at base level
    ponded = s.solve_flow()["water_surface"]
    assert ponded[-1] > normal + 0.5 and ponded[-1] < normal + 1.5
    net.set_normal_flow_bl()
    assert abs(s.solve_flow()["water_surface"][-1] - normal) < 1e-9
    given = EvolvingChannelSolver(_net(), GRAVEL, Xi=0.1, k_w=K_W_FAST, water_level="normal")
    assert given.network.get_node_field(given.network.outlet_node(), "water_surface_bl") == "normal"
