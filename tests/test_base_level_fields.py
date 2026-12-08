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
    with pytest.raises(ValueError) as told:
        EvolvingChannelSolver(net, GRAVEL, Xi=0.1, width="fixed", floodplain_relief=0.0)       # no silent default
    for way in ("set_normal_flow_bl()", "set_z_bl(", "set_water_surface_bl("):
        assert way in str(told.value)                  # the error says how to fix it
    net.set_normal_flow_bl()
    s = EvolvingChannelSolver(net, GRAVEL, Xi=0.1, width="fixed", floodplain_relief=0.0)
    normal = s.solve_flow()["water_surface"][-1]
    net.set_water_surface_bl(normal + 1.0)             # a lake rises at base level
    ponded = s.solve_flow()["water_surface"]
    assert ponded[-1] > normal + 0.5 and ponded[-1] < normal + 1.5
    net.set_normal_flow_bl()
    assert abs(s.solve_flow()["water_surface"][-1] - normal) < 1e-9
    given = EvolvingChannelSolver(_net(), GRAVEL, Xi=0.1, k_w=K_W_FAST, water_level="normal")
    assert given.network.get_node_field(given.network.outlet_node(), "water_surface_bl") == "normal"


# --- the Jacobian at a water level given at base level ----------------------

def _jacobian_miss(s, J_from=None):
    """Largest difference between the Jacobian of the coupled system and
    central differences of its residuals, relative to the largest entry: over
    all rows, and in the outlet cell's two sediment balances."""
    n = s._n
    rng = np.random.default_rng(0)
    zt = s.z_t + 1e-4 * rng.standard_normal(n)
    zf = s.z_f + 1e-4 * rng.standard_normal(n)
    h = s.h * (1.0 + 1e-4 * rng.standard_normal(n))
    b, dt = s.b.copy(), 0.1 * YR

    def residual(x):
        a, c, hh = x[:n], x[n:2 * n], x[2 * n:]
        return s._system(a, c, hh, s._width(hh, c - a, b, b, dt), zt, zf, b, dt, False)[0]

    q = J_from or s
    J = q._system(zt, zf, h, q._width(h, zf - zt, b, b, dt), zt, zf, b, dt, True)[2].toarray()
    x = np.concatenate([zt, zf, h])
    miss = out = 0.0
    for k in range(3 * n):
        dx = 1e-6 * h[k % n]
        xp, xm = x.copy(), x.copy()
        xp[k] += dx
        xm[k] -= dx
        D = np.abs((residual(xp) - residual(xm)) / (2.0 * dx) - J[:, k])
        miss, out = max(miss, D.max()), max(out, D[[s._out, n + s._out]].max())
    return miss / np.max(np.abs(J)), out / np.max(np.abs(J))


def _sand_backwater(outlet_fit):
    from test_dynamic_against_base import RIVERS, x_bl
    r = RIVERS["sand"]
    X = r["X"][::4]
    net = build_network([[]], [[]], x=[X.copy()], z=[r["S0"] * (x_bl(r) - X)],
                        Q=[np.full(X.size, r["Q"])], B=[np.full(X.size, r["B"])],
                        x_bl=x_bl(r), z_bl=0.0, Q_s_0=0.58, water_surface_bl=3.0)
    net.set_segment_field(0, "b_engineered", np.full(X.size, 2400.0))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = EvolvingChannelSolver(net, r["c"], Xi=0.1, width="fixed", floodplain_relief=0.0, friction_fit=10.0 / 3.0)
        s._outlet_fit = outlet_fit
        s.h = s._flow_only(tol=1e-9, max_iter=200)[0]
    return s


@pytest.mark.parametrize("outlet_fit", [False, True])
def test_jacobian_with_a_water_level_at_base_level(outlet_fit):
    # the level and the section at base level follow the outlet node's bank
    # height: without those entries the miss is 2e-5 (False) and 8e-4 (True)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = _sand_backwater(outlet_fit)
        miss, at_outlet = _jacobian_miss(s)
        assert miss < 8e-6
        if outlet_fit:
            # base level as the cell below the outlet node: its face's entries
            assert at_outlet < 1e-8
            own = _sand_backwater(True)
            own._base_level_section = lambda H, b: None
            assert _jacobian_miss(s, own)[1] > 1e-6          # the test bites
