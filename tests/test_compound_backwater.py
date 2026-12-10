"""
Backwater on a channel with a flat floodplain beside it (the divided-channel method).

What each test reads is what the compound section sets: the friction slope, the
channel's share of the discharge and the sediment the channel moves, against a
divided-channel calculation written out here by hand and against the closure's own
laws at bankfull.
"""

import warnings

import numpy as np
import pytest

from fluvtree.processes import SandBed, build_network
from fluvtree.solvers import FiniteVolumeSolver
from fluvtree.hydraulics import CompoundChannelFlow, GraduallyVariedFlow
from fluvtree.closures.sand import SandClosure

YR = 3.15e7
G = 9.805
Q, S0, B, N = 12000.0, 1.5e-4, 20000.0, 0.035
KW = dict(D=0.5e-3, n=N, tau_crit_bank=6.0)
X = np.arange(0.0, 400e3 + 1.0, 2e3)
X_BL = X[-1] + 2e3


def _setup(hydraulic_radius=False, water_level="normal", flow=CompoundChannelFlow,
           **flow_kwargs):
    c = SandClosure(hydraulic_radius=hydraulic_radius, **KW)
    supply = float(c.sediment_discharge(Q, S0))
    rn = build_network([[]], [[]], x=[X.copy()], z=[S0 * (X_BL - X)],
                       Q=[np.full(X.size, Q)], B=[np.full(X.size, B)],
                       x_bl=X_BL, z_bl=0.0, Q_s_0=supply)
    hyd = flow(water_level, **flow_kwargs)
    return rn, FiniteVolumeSolver(rn, c, hydraulics=hyd), hyd, c, supply


def _profile(solver, hyd):
    z = np.concatenate(solver._pull_z())
    h, eq = hyd.solve(z, solver._valley_width(z))
    hyd.store(h, eq)
    return z, h, eq


@pytest.mark.parametrize("hydraulic_radius", [False, True])
def test_bankfull_uniform_flow_is_the_self_formed_channel(hydraulic_radius):
    rn, solver, hyd, c, supply = _setup(hydraulic_radius)
    z, h, eq = _profile(solver, hyd)
    b = c.channel_width(Q, S0)
    assert np.allclose(hyd.channel_width, b) and b < B          # a floodplain exists
    assert np.allclose(hyd.bank_height, c.flow_depth_fixed_width(Q, S0, b))
    assert np.allclose(h, hyd.bank_height, rtol=1e-12)          # bankfull
    assert np.allclose(eq["S_f"], S0, rtol=1e-10)
    assert np.allclose(eq["Q_s"], supply, rtol=1e-10)
    f = hyd.fields(z)
    assert np.allclose(f["thalweg"], z - hyd.bank_height)
    assert np.allclose(f["water_surface"], z, atol=1e-9)        # at the bank tops
    assert np.allclose(f["Q_channel"], Q)


@pytest.mark.parametrize("hydraulic_radius", [False, True])
def test_overbank_section_follows_the_divided_channel_method(hydraulic_radius):
    rn, solver, hyd, c, _ = _setup(hydraulic_radius)
    b, H = hyd.channel_width[0], hyd.bank_height[0]
    h = 2.5 * H                                    # 1.5 bank heights over the floodplain
    y, W = h - H, B - b
    # by hand, with Manning: K = (1/n) A R**(2/3)
    A_c, A_f = b * h, W * y
    R_c = A_c / (b + 2 * H) if hydraulic_radius else h
    R_f = A_f / (W + 2 * y) if hydraulic_radius else y
    K_c, K_f = A_c * R_c ** (2 / 3.0) / N, A_f * R_f ** (2 / 3.0) / N
    K, A = K_c + K_f, A_c + A_f
    alpha = (K_c ** 3 / A_c ** 2 + K_f ** 3 / A_f ** 2) / (K ** 3 / A ** 2)
    cs = hyd.compound_section(np.array([h]), Q, np.array([B]), slice(0, 1))
    assert cs["S_f"][0] == pytest.approx((Q / K) ** 2, rel=1e-12)
    assert cs["Q_channel"][0] == pytest.approx(Q * K_c / K, rel=1e-12)
    assert cs["E"][0] == pytest.approx(h + alpha * (Q / A) ** 2 / (2 * G), rel=1e-12)
    assert cs["y_floodplain"][0] == pytest.approx(y)
    assert 0.1 < cs["Q_channel"][0] / Q < 0.9      # both parts carry real flow


def test_rougher_floodplain_sends_more_of_the_flow_down_the_channel():
    share = []
    for n_fp in (None, 0.1):
        rn, solver, hyd, c, _ = _setup(floodplain_manning_n=n_fp)
        cs = hyd.compound_section(np.array([2.5 * hyd.bank_height[0]]), Q,
                                  np.array([B]), slice(0, 1))
        share.append(cs["Q_channel"][0] / Q)
    assert share[1] > share[0] + 0.1


@pytest.mark.parametrize("hydraulic_radius", [False, True])
def test_section_is_smooth_at_bankfull(hydraulic_radius):
    """Floodplain conveyance grows from zero as the 5/3 power of the depth over the
    floodplain, so the friction slope is continuous as the water reaches the bank
    tops, and so is its first derivative. (With the hydraulic radius the channel's
    wetted perimeter stops growing at the bank tops, which leaves a small step in
    the derivative: under half a percent here.)"""
    rn, solver, hyd, c, _ = _setup(hydraulic_radius)
    H = hyd.bank_height[0]

    def S_f(h):
        return hyd.compound_section(np.array([h]), Q, np.array([B]),
                                    slice(0, 1))["S_f"][0]

    assert S_f(H + 1e-12 * H) == pytest.approx(S_f(H - 1e-12 * H), rel=1e-9)
    d = 1e-8 * H            # close in: the floodplain's share grows as d**(2/3)
    below = (S_f(H) - S_f(H - d)) / d
    above = (S_f(H + d) - S_f(H)) / d
    assert above == pytest.approx(below, rel=5e-3 if hydraulic_radius else 1e-4)


def test_a_lake_over_the_floodplain_holds_the_bed_material():
    """Water standing two bank heights over the floodplain at base level. With a
    channel and a floodplain, the reach is overbank, most of the water crosses the
    floodplain, and almost no bed material passes. The single self-formed channel of
    GraduallyVariedFlow, given the same water level, narrows and passes a large
    share of the supply."""
    rn, solver, hyd, c, supply = _setup()
    level = 2 * hyd.bank_height[-1]                # above the valley floor (z_bl = 0)
    rn, solver, hyd, c, supply = _setup(water_level=level)
    z, h, eq = _profile(solver, hyd)
    f = hyd.fields(z)
    assert f["overbank"][-1] and f["water_surface"][-1] > z[-1] + 0.9 * level
    assert f["Q_channel"][-1] < 0.5 * Q
    assert solver.boundary_fluxes()[1] < 1e-3 * supply
    # the same water surface over a single self-formed channel
    rn1, solver1, hyd1, c1, supply1 = _setup(
        water_level=level + 0.0, flow=GraduallyVariedFlow)
    assert solver1.boundary_fluxes()[1] > 0.1 * supply1


def test_first_step_conserves_sediment_and_converges_quickly():
    rn, solver, hyd, c, supply = _setup()
    level = 2 * hyd.bank_height[-1]
    rn, solver, hyd, c, supply = _setup(water_level=level)
    z0 = rn.get_segment_field(0, "z").copy()
    dt = 5 * YR
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        solver.evolve(nt=1, dt=dt, tol=1e-9, step_control=False)
        assert solver.last_iterations <= 8
    z1 = rn.get_segment_field(0, "z")
    L = np.empty(X.size)
    L[1:-1] = 0.5 * (X[2:] - X[:-2])
    L[0] = X[1] - X[0]
    L[-1] = 0.5 * (X[-1] - X[-2]) + 0.5 * (X_BL - X[-1])
    dV = np.sum((1.0 - c.lambda_p) * B * L * (z1 - z0))     # stored over the valley
    fin, fout = solver.boundary_fluxes()
    assert dV > 0 and dV == pytest.approx(dt * (fin - fout), rel=1e-8)
    # the fields: the thalweg lies one bank height below the valley floor
    assert np.allclose(rn.get_segment_field(0, "thalweg"),
                       z1 - rn.get_segment_field(0, "bank_height"))
    assert np.all(rn.get_segment_field(0, "Q_channel") <= Q * (1 + 1e-12))


def test_process_option_and_the_hydraulic_radius_under_backwater():
    def net():
        return build_network([[]], [[]], [X.copy()], [S0 * (X_BL - X)],
                             [Q * np.ones(X.size)], [B * np.ones(X.size)],
                             S0=S0, x_bl=X_BL, z_bl=0.0)
    rn = net()
    proc = SandBed(rn, backwater=True, floodplain=True, water_level=10.0, **KW)
    assert isinstance(proc.solver.hydraulics, CompoundChannelFlow)
    assert proc.closure.hydraulic_radius           # available with a given channel
    proc.step(5 * YR, nt=2)
    assert rn.get_segment_field(0, "overbank")[-1]
    with pytest.raises(ValueError, match="floodplain=True needs backwater=True"):
        SandBed(net(), floodplain=True, **KW)
    # without a floodplain: the single self-formed section on the hydraulic radius
    single = SandBed(net(), backwater=True, water_level=10.0, hydraulic_radius=True,
                     **KW)
    assert type(single.solver.hydraulics) is GraduallyVariedFlow
    assert single.closure.hydraulic_radius
