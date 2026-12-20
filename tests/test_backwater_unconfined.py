"""
Backwater on the unconfined self-formed channel (``valley_confined=False``, the
GRLP gravel and SRLP sand rivers): every section takes the width its own law
gives at its friction slope, with no valley to limit it, and the bed and the
depths are solved together (FiniteVolumeSolver with ``hydraulics``).

What each test reads is the quantity the mechanism sets:
- the uniform reach: the width, depth, friction slope and capacity of every
  section, against the closure's normal-flow values at the bed slope, and the bed
  after steps against the FiniteVolumeSolver's unconfined normal flow;
- the raised water level: the stored sediment against the fluxes through the
  boundaries over a backward-Euler step, the sign and place of the bed change,
  and every section's width against the self-formed law at its friction slope;
- the Y network: the same budget and widths over three segments;
- rock buried deep: the bed and depths against the run without rock.

The valley width ``B`` (the storage width) is set below the self-formed width of
the river at its bed slope, so that a width limited by the valley would show.
"""

import warnings

import numpy as np
import pytest

from fluvtree.processes import SandBed, GravelBed, build_network
from fluvtree.solvers import FiniteVolumeSolver
from fluvtree.hydraulics import GraduallyVariedFlow
from fluvtree.closures.gravel import GravelClosure
from fluvtree.closures.sand import SandClosure

YR = 3.15e7
GRAVEL = GravelClosure(D=0.03)
SAND = SandClosure(D=0.5e-3, n=0.035, tau_crit_bank=6.0)
# closure, discharge, bed slope, node spacing, valley (storage) width
RIVERS = {
    "gravel": (GRAVEL, 100.0, 0.005, 500.0, 60.0),       # self-formed 103.7 m
    "sand": (SAND, 12000.0, 1.5e-4, 2e3, 1500.0),        # self-formed 2430 m
}


def _process(river, water_level, nx=40, Q_s_0=None, rock_below=None, **kw):
    closure, Q, S, dx, B = RIVERS[river]
    x = dx * np.arange(nx)
    x_bl = x[-1] + dx
    if Q_s_0 is None:
        Q_s_0 = float(closure.sediment_discharge(Q, S))
    rn = build_network([[]], [[]], [x], [S * (x_bl - x)], [np.full(nx, Q)],
                       [np.full(nx, B)], x_bl=x_bl, z_bl=0.0, Q_s_0=Q_s_0)
    if rock_below is not None:                           # rock under the alluvium
        rn.set_segment_field(0, "z_floor", S * (x_bl - x) - rock_below)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")                  # the unconfined warning
        if river == "gravel":
            p = GravelBed(rn, D=closure.D, valley_confined=False, backwater=True,
                          water_level=water_level, **kw)
        else:
            p = SandBed(rn, D=closure.D, n=closure.n,
                        tau_crit_bank=closure.tau_crit_bank, valley_confined=False,
                        backwater=True, water_level=water_level, **kw)
    return rn, p


def _self_formed_widths(closure, Q, h):
    """The self-formed width at the friction slope that holds the banks of a
    section of depth ``h`` at threshold."""
    return closure.channel_width(Q, closure.friction_slope_self_formed(h))


@pytest.mark.parametrize("river", ["gravel", "sand"])
def test_uniform_reach_with_a_normal_outlet_is_unconfined_normal_flow(river):
    closure, Q, S, dx, B = RIVERS[river]
    rn, p = _process(river, "normal")
    s = p.solver
    z = np.concatenate(s._pull_z())
    h, eq = s.hydraulics.solve(z, s._valley_width(z))
    b = float(closure.channel_width(Q, S))
    assert b > 1.5 * B                                   # a cap would show
    assert np.allclose(h, closure.channel_depth(S), rtol=1e-12, atol=0)
    assert np.allclose(eq["S_f"], S, rtol=1e-12, atol=0)
    assert np.allclose(eq["b"], b, rtol=1e-12, atol=0)
    assert np.allclose(eq["Q_s"], closure.sediment_discharge(Q, S), rtol=1e-12,
                       atol=0)
    # and the bed after three steps is that of unconfined normal flow, solved
    # the same way (the FiniteVolumeSolver, not the DiffusionSolver)
    rn_n, _ = _process(river, "normal")
    normal = FiniteVolumeSolver(rn_n, closure, valley_confined=False)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        p.step(10 * YR, nt=3)
        normal.evolve(nt=3, dt=10 * YR)
    assert np.max(np.abs(rn.get_segment_field(0, "z")
                         - rn_n.get_segment_field(0, "z"))) < 1e-12
    assert np.allclose(rn.get_segment_field(0, "h"), closure.channel_depth(S),
                       rtol=1e-12, atol=0)


@pytest.mark.parametrize("river, level, dt, nx", [("gravel", 10.0, 0.05 * YR, 40),
                                                  ("sand", 12.0, 1 * YR, 80)])
def test_a_raised_water_level_ponds_the_river_and_traps_its_sediment(river, level,
                                                                    dt, nx):
    closure, Q, S, dx, B = RIVERS[river]
    rn, p = _process(river, level, nx=nx)
    s = p.solver
    z0 = rn.get_segment_field(0, "z").copy()
    V0 = s.stored_volume()
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        # one step, the first: backward Euler, so the fluxes at its end close it
        s.evolve(nt=1, dt=dt, tol=1e-9, step_control=False)
    supply, out = s.boundary_fluxes()
    assert (s.stored_volume() - V0) == pytest.approx(dt * (supply - out),
                                                     rel=1e-10)
    h = rn.get_segment_field(0, "h")
    dz = rn.get_segment_field(0, "z") - z0
    h_n = float(closure.channel_depth(S))
    assert h[-1] > 2 * h_n and h[0] == pytest.approx(h_n, rel=0.05)  # a backwater
    assert out < 0.5 * supply                            # it holds sediment back
    assert dz.min() > -1e-12 and dz.max() > 0.01         # and nothing erodes
    # every section has the self-formed width at its own friction slope, wider
    # than the valley upstream and narrowing as the water deepens
    b = s.hydraulics.b
    assert np.allclose(b, _self_formed_widths(closure, Q, h), rtol=1e-12, atol=0)
    assert b[0] > 1.5 * B and b[-1] < 0.5 * b[0]


def test_a_y_network_runs_and_conserves_sediment():
    closure, S = GRAVEL, 0.005
    QT, QM, BT, BM, dx = 50.0, 100.0, 30.0, 60.0, 500.0
    xt = dx * np.arange(20)
    xm = xt[-1] + dx + dx * np.arange(20)
    x_bl = xm[-1] + dx
    zm = S * (x_bl - xm)
    zt = zm[0] + S * (xm[0] - xt)
    rn = build_network(
        [[], [], [0, 1]], [[2], [2], []], x=[xt.copy(), xt.copy(), xm.copy()],
        z=[zt.copy(), zt.copy(), zm.copy()],
        Q=[np.full(xt.size, QT)] * 2 + [np.full(xm.size, QM)],
        B=[np.full(xt.size, BT)] * 2 + [np.full(xm.size, BM)],
        x_bl=x_bl, z_bl=0.0, Q_s_0=float(closure.sediment_discharge(QT, S)))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")                  # the unconfined warning
        p = GravelBed(rn, D=closure.D, valley_confined=False, backwater=True,
                      water_level=10.0)
    s = p.solver
    V0 = s.stored_volume()
    dt = 0.05 * YR
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        s.evolve(nt=1, dt=dt, tol=1e-9, step_control=False)
        supply, out = s.boundary_fluxes()
        assert (s.stored_volume() - V0) == pytest.approx(dt * (supply - out),
                                                         rel=1e-10)
        p.step(dt, nt=4)                             # and on, under BDF2
    h = np.concatenate([rn.get_segment_field(k, "h") for k in rn.segment_ids])
    Qn = np.concatenate([np.asarray(rn.get_segment_field(k, "Q"), float)
                         for k in rn.segment_ids])
    assert np.all(np.isfinite(h)) and h.max() > 3 * closure.channel_depth(S)
    assert np.allclose(s.hydraulics.b, _self_formed_widths(closure, Qn, h),
                       rtol=1e-12, atol=0)
    assert s.hydraulics.b[0] > 1.5 * BT                  # not held by the valley


def test_deep_rock_is_the_unconfined_backwater_run_without_rock():
    rn_a, a = _process("sand", 15.0, nx=20)
    rn_b, b = _process("sand", 15.0, nx=20, rock_below=200.0, rock_K=1e-8,
                       floor_scale=0.5)
    z0 = rn_a.get_segment_field(0, "z").copy()
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        a.step(1 * YR, nt=3)
        b.step(1 * YR, nt=3)
    assert np.max(np.abs(rn_a.get_segment_field(0, "z") - z0)) > 0.1
    for f in ("z", "h"):
        assert np.max(np.abs(rn_a.get_segment_field(0, f)
                             - rn_b.get_segment_field(0, f))) < 1e-9
