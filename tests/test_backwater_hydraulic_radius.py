"""
Backwater on the hydraulic radius without a floodplain: the single self-formed
section, its slope and width found together at each depth
(``TransportClosure.self_formed_at_depth``), limited by the valley width.

What each test reads is the quantity the mechanism sets:
- the section: the slope and width at a depth against the closure's own
  normal-flow channel at that slope (an identity: the one inverts the other);
- wide and shallow: the difference from the backwater on the depth, which must
  fall in proportion to ``h / b`` (the one quantity that separates ``R_h`` from
  ``h``);
- normal depth: the profile's depth, friction slope and transport capacity
  against the normal-flow channel on the hydraulic radius, from a start away
  from it;
- the coupled system: its Jacobian against central differences of its residual;
- a raised outlet: the sediment stored against the fluxes through the
  boundaries, over one step of the process, with sections deeper than the
  deepest self-formed channel.
See docs/analysis-backwater-hydraulic-radius/NOTES.md.
"""

import warnings

import numpy as np
import pytest

from fluvtree.processes import GravelBed, build_network
from fluvtree.solvers import FiniteVolumeSolver
from fluvtree.hydraulics import GraduallyVariedFlow
from fluvtree.closures.gravel import GravelClosure
from fluvtree.closures.sand import SandClosure

YR = 3.15e7


def _sand(rh):
    return SandClosure(D=5e-4, n=0.03, tau_crit_bank=5.0, hydraulic_radius=rh)


def _gravel(rh):
    return GravelClosure(D=0.03, hydraulic_radius=rh)


def _network(closure, Q, S, B, n=40, dx=500.0):
    x = dx * np.arange(n)
    x_bl = x[-1] + dx
    Q_s_0 = float(closure.sediment_discharge_fixed_width(
        Q, S, min(B, float(closure.channel_width(Q, S)))))
    return build_network([[]], [[]], x=[x], z=[S * (x_bl - x)],
                         Q=[np.full(n, Q)], B=[np.full(n, B)], x_bl=x_bl,
                         z_bl=0.0, Q_s_0=Q_s_0)


def _solver(closure, Q, S, B, water_level="normal", **kw):
    rn = _network(closure, Q, S, B, **kw)
    hyd = GraduallyVariedFlow(water_level)
    return rn, FiniteVolumeSolver(rn, closure, hydraulics=hyd), hyd


def _h_max(c, Q):
    K, c1 = c._resistance_coefficient(), c.channel_depth(1.0)
    return (2.0 ** (-5 / 6.0) * Q / (K * c1 ** 0.5)) ** (6 / 13.0)


@pytest.mark.parametrize("closure", [_sand(True), _gravel(True)])
def test_the_section_at_a_depth_inverts_the_normal_flow_channel(closure):
    """At the depth of the normal-flow channel of slope S, the section returns
    that slope and that width. Deeper than the floor channel, it keeps the floor
    channel's width, continuously in value."""
    Q = 100.0
    S = np.array([0.05, 0.02, 0.005, 0.002, 0.0013]) * (
        0.15 if isinstance(closure, SandClosure) else 1.0)
    b = closure.channel_width(Q, S)
    h = closure.flow_depth_fixed_width(Q, S, b)
    S2, b2 = closure.self_formed_at_depth(Q, h)
    assert np.allclose(S2, S, rtol=1e-13) and np.allclose(b2, b, rtol=1e-13)
    h_max = _h_max(closure, Q)
    S3, b3 = closure.self_formed_at_depth(Q, h_max * np.array([1 - 1e-9, 1 + 1e-9, 2.0]))
    assert np.allclose(b3, 2.0 * h_max, rtol=1e-6)
    assert S3[0] == pytest.approx(S3[1], rel=1e-6)
    assert S3[2] == pytest.approx(float(closure.friction_slope_fixed_width(
        Q, 2.0 * h_max, 2.0 * h_max)), rel=1e-13)


def _difference_from_the_depth(Q):
    """Largest relative difference in depth between the backwater profiles on the
    hydraulic radius and on the depth (same bed, outlet 0.5 m above the normal
    water surface), and the largest h / b."""
    h = {}
    for rh in (False, True):
        c = _sand(rh)
        rn, s, hyd = _solver(c, Q, 0.005, 1e7)
        hyd.water_level = s.z_bl + float(c.channel_depth(0.005)) + 0.5
        z = np.concatenate(s._pull_z())
        h[rh], eq = hyd.solve(z, s._valley_width(z))
    return np.max(np.abs(h[True] / h[False] - 1)), np.max(h[True] / eq["b"])


def test_a_wide_shallow_backwater_approaches_the_one_on_the_depth():
    """The difference falls in proportion to h / b: four times the discharge at
    the same slope gives a channel four times as wide at the same depth, and a
    quarter of the difference."""
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        d1, r1 = _difference_from_the_depth(100.0)
        d4, r4 = _difference_from_the_depth(400.0)
    assert r1 / r4 == pytest.approx(4.0, rel=1e-2)
    assert d1 / d4 == pytest.approx(4.0, rel=2e-2)
    assert d4 < 25.0 * r4 < 2e-3                    # and it is small


@pytest.mark.parametrize("closure, S", [(_sand(True), 0.002), (_gravel(True), 0.005)])
def test_normal_outlet_on_a_uniform_reach_is_normal_flow_on_the_hydraulic_radius(
        closure, S):
    """Self-formed sections, started 30 % too deep: the profile settles on the
    normal-flow channel of the hydraulic radius, and each section carries the
    normal-flow solver's flux."""
    Q, B = 100.0, 1e7
    rn, s, hyd = _solver(closure, Q, S, B)
    z = np.concatenate(s._pull_z())
    b = float(closure.channel_width(Q, S))
    h_n = float(closure.flow_depth_fixed_width(Q, S, b))
    h, eq = hyd.solve(z, s._valley_width(z), h0=np.full(z.size, 1.3 * h_n))
    assert np.allclose(h, h_n, rtol=1e-9)
    assert np.allclose(eq["S_f"], S, rtol=1e-9)
    assert np.allclose(eq["b"], b, rtol=1e-9)
    F = closure.width_and_flux_in_valley(Q, S, B)[2]
    assert np.allclose(eq["Q_s"], F, rtol=1e-9)


@pytest.mark.parametrize("closure, water_level", [(_sand(True), 6.0),
                                                  (_gravel(True), 12.0)])
def test_jacobian_of_the_coupled_system_matches_central_differences(closure,
                                                                    water_level):
    """Bed and depths perturbed about a backwater profile in a wide valley (no
    wall-bound sections, so the spread of the transition, held over a solve,
    does not enter); the gravel pool reaches deeper than the floor channel."""
    Q = 100.0
    rn, s, hyd = _solver(closure, Q, 0.002 if isinstance(closure, SandClosure)
                         else 0.005, 1e7, water_level=water_level, n=12, dx=1e3)
    z = np.concatenate(s._pull_z())
    h, _ = hyd.solve(z, s._valley_width(z))
    n = s._n
    rng = np.random.default_rng(1)
    y = np.concatenate([z + 0.02 * rng.standard_normal(n),
                        h * (1 + 0.05 * rng.standard_normal(n))])
    if isinstance(closure, GravelClosure):
        assert np.any(y[n:] > 1.1 * _h_max(closure, Q))
    a, dt = 1.5, 3e8
    Vhist = 0.9 * s._stored_volume(y[:n])

    def res(v, jac=False):
        return s._coupled_system(v[:n], v[n:], a, Vhist, dt,
                                 lambda _: np.zeros(n), jac)

    J = res(y, True)[2].toarray()
    Jfd = np.zeros_like(J)
    for k in range(2 * n):
        d = 1e-6 * max(abs(y[k]), 1.0) if k < n else 1e-6 * y[k]
        yp, ym = y.copy(), y.copy()
        yp[k] += d
        ym[k] -= d
        Jfd[:, k] = (res(yp)[0] - res(ym)[0]) / (2 * d)
    row = np.maximum(np.abs(Jfd).max(axis=1, keepdims=True), 1e-300)
    assert np.max(np.abs(J - Jfd) / row) < 1e-5


def test_a_raised_outlet_conserves_sediment_on_the_hydraulic_radius():
    """One step of GravelBed(backwater=True, hydraulic_radius=True) behind a
    water level that ponds the lower reach deeper than any self-formed channel:
    the change in stored sediment equals the supply less the outflow."""
    Q, S = 100.0, 0.005
    rn = _network(_gravel(True), Q, S, 1e7)
    x = rn.get_segment_field(0, "x")
    x_bl = x[-1] + (x[1] - x[0])
    z0 = rn.get_segment_field(0, "z").copy()
    proc = GravelBed(rn, D=0.03, backwater=True, hydraulic_radius=True,
                     water_level=10.0, step_control=False, tol=1e-9)
    assert proc.closure.hydraulic_radius
    dt = 5.0 * YR
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        proc.step(dt)                             # one step: backward Euler
    z1 = rn.get_segment_field(0, "z")
    assert np.nanmax(rn.get_segment_field(0, "h")) > _h_max(proc.closure, Q)
    L = np.empty(x.size)
    L[1:-1] = 0.5 * (x[2:] - x[:-2])
    L[0] = x[1] - x[0]
    L[-1] = 0.5 * (x[-1] - x[-2]) + 0.5 * (x_bl - x[-1])
    supply, out = proc.solver.boundary_fluxes()
    assert out < 0.5 * supply                     # the pool holds it back
    dV = np.sum((1.0 - proc.closure.lambda_p) * 1e7 * L * (z1 - z0))
    assert dV == pytest.approx(dt * (supply - out), rel=1e-8)
