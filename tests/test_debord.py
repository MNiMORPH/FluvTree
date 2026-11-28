"""
The Debord formula for the drag of the floodplain flow on the channel flow, as an
option of the two compound sections (``floodplain_interaction="debord"``; AW,
2026-11-28: the same flow hydraulics as MASCARET first, transport next).

The check against MASCARET itself is docs/analysis-mascaret-check (MASCARET is not
a dependency of the tests). Here the conveyances are read where the option acts.
"""

import numpy as np
import pytest

from fluvtree.hydraulics import debord_conveyances
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

from test_dynamic_against_base import RIVERS, net, k_w_for_widening_time


def _sand_solver(**kw):
    r = RIVERS["sand"]
    return EvolvingChannelSolver(net(r, 2.0), r["c"], Xi=1.0,
                                 k_w=k_w_for_widening_time(r, 1e-6), **kw)


def test_debord_conveyances_as_mascaret_writes_them():
    """Read: the two conveyances returned. Expected, from MASCARET's own lines
    (Sarap/repar.f90): the channel's times A, and the floodplain's as
    K_r sqrt(A_f**2 + A_c A_f (1 - A**2)) R_f**(2/3); A = 0.9 (K_r,f / K_r,c)**(1/6)
    where R_f / R_c >= 0.3, 1 at bankfull, and continuous between."""
    kc, kf = 1 / 0.03, 1 / 0.05
    A_c, R_c = 300.0, 2.8
    A_f = np.array([0.0, 90.0, 400.0, 756.0, 756.0 * (1 + 1e-9), 1800.0])
    R_f = A_f / 900.0                                   # r = 0 ... 0.3 ... 0.71
    K_c = kc * A_c * R_c ** (2 / 3.0) * np.ones(6)
    K_f = kf * A_f * R_f ** (2 / 3.0)
    Kc2, Kf2 = debord_conveyances(K_c, K_f, A_c, A_f, R_c, R_f, kc, kf)
    A = Kc2 / K_c
    A0 = 0.9 * (kf / kc) ** (1 / 6.0)
    assert A[0] == 1.0 and Kf2[0] == 0.0                 # bankfull: no drag
    np.testing.assert_allclose(A[3:], A0, rtol=1e-8)     # r = 0.3 (both sides), above
    r = R_f[1:3] / R_c
    np.testing.assert_allclose(
        A[1:3], 0.5 * (1 - A0) * np.cos(np.pi * r / 0.3) + 0.5 * (1 + A0), rtol=1e-14)
    assert np.all(np.diff(A[:4]) < 0)
    np.testing.assert_allclose(
        Kf2, kf * np.sqrt(A_f ** 2 + A_c * A_f * (1 - A ** 2)) * R_f ** (2 / 3.0),
        rtol=1e-13)


def test_the_option_acts_overbank_only_and_is_off_by_default():
    """Read: the conveyances of the solver's section (``_flow``) and its friction
    slope. Expected: with the option, those of ``debord_conveyances`` applied to
    the section without it; the same section where the water is within the banks."""
    plain, deb = _sand_solver(), _sand_solver(floodplain_interaction="debord")
    assert plain.floodplain_interaction is None
    H, b, Q, B = plain.z_f - plain.z_t, plain.b, plain._Qn, plain._Bn
    k = np.arange(plain._n)
    h = H * (0.8 + 0.6 * (k % 5) / 4.0)                 # 0.8 to 1.4 of the bank height
    over = h > H
    assert over.any() and (~over).any()
    f0, f1 = plain._flow(h, H, b, Q, B), deb._flow(h, H, b, Q, B)
    W, y, A_c, R_c, K_c, A_f, R_f, K_f = f0
    Kc2, Kf2 = debord_conveyances(K_c, K_f, A_c, A_f, R_c, R_f, plain._K, plain._Kfp)
    np.testing.assert_allclose(f1[4], Kc2, rtol=1e-14)
    np.testing.assert_allclose(f1[7], Kf2, rtol=1e-14)
    assert np.all(f1[4][over] < K_c[over]) and np.all(f1[7][over] > K_f[over])
    s0, s1 = plain._section(h, H, b), deb._section(h, H, b)
    np.testing.assert_array_equal(s1["S"][~over], s0["S"][~over])
    assert np.all(s1["S"][over] > s0["S"][over])         # the section conveys less
    assert np.all(s1["phi"][over] > s0["phi"][over])     # more of it over the floodplain


def test_an_unknown_interaction_is_refused():
    with pytest.raises(ValueError):
        _sand_solver(floodplain_interaction="Debord")


def test_the_given_channel_with_a_floodplain_takes_the_same_option():
    """Read: the friction slope and the channel's discharge of
    ``CompoundChannelFlow.compound_section``. Expected: from ``debord_conveyances``
    applied to the conveyances of the section without the option."""
    from test_compound_backwater import _setup, Q, B
    _, _, plain, _, _ = _setup(hydraulic_radius=True)
    _, _, deb, _, _ = _setup(hydraulic_radius=True, floodplain_interaction="debord")
    b, H = plain.channel_width, plain.bank_height
    h = H * 1.3
    c0, c1 = plain.compound_section(h, Q, B), deb.compound_section(h, Q, B)
    A_c, R_c = b * h, c0["R_channel"]
    y, W = c0["y_floodplain"], B - b
    A_f, R_f = W * y, W * y / (W + 2 * y)
    K_c = plain._K_r * A_c * R_c ** (2 / 3.0)
    K_f = plain._K_fp * A_f * R_f ** (2 / 3.0)
    np.testing.assert_allclose(c0["S_f"], (Q / (K_c + K_f)) ** 2, rtol=1e-13)
    Kc2, Kf2 = debord_conveyances(K_c, K_f, A_c, A_f, R_c, R_f,
                                  plain._K_r, plain._K_fp)
    np.testing.assert_allclose(c1["S_f"], (Q / (Kc2 + Kf2)) ** 2, rtol=1e-13)
    np.testing.assert_allclose(c1["Q_channel"], Q * Kc2 / (Kc2 + Kf2), rtol=1e-13)


def test_under_debord_each_part_is_stressed_by_its_own_velocity():
    """AW, 2026-11-28: with Debord the bed stress is ``rho C_f u**2``, with the
    friction factor that makes it the depth-slope product where there is no drag.
    Read: the slopes that the section puts into the stress of the channel and of
    the floodplain, and the channel's load. Expected: ``rho g R S`` with them is
    ``rho C_f u**2`` of the part's own mean velocity, ``C_f = g / (K_r**2
    R**(1/3))``; the channel's load is the closure's at that slope; and without
    the option both slopes are the section's friction slope itself."""
    plain, deb = _sand_solver(), _sand_solver(floodplain_interaction="debord")
    c = deb.closure
    H, b, Q, B = deb.z_f - deb.z_t, deb.b, deb._Qn, deb._Bn
    h = H * (0.8 + 0.6 * (np.arange(deb._n) % 5) / 4.0)
    over = h > H
    s = deb._section(h, H, b)
    W, y, A_c, R_c, K_c, A_f, R_f, K_f = deb._flow(h, H, b, Q, B)
    u_c = Q * K_c / (K_c + K_f) / A_c
    C_f = c.g / (deb._K ** 2 * R_c ** (1 / 3.0))
    np.testing.assert_allclose(c.rho * c.g * R_c * s["S_channel"],
                               c.rho * C_f * u_c ** 2, rtol=1e-13)
    u_f = Q[over] * (K_f / (K_c + K_f))[over] / A_f[over]
    C_ff = c.g / (deb._Kfp ** 2 * R_f[over] ** (1 / 3.0))
    np.testing.assert_allclose(c.rho * c.g * R_f[over] * s["S_floodplain"][over],
                               c.rho * C_ff * u_f ** 2, rtol=1e-13)
    assert np.all(s["S_channel"][over] < s["S"][over])       # slowed by the floodplain
    assert np.all(s["S_floodplain"][over] > s["S"][over])    # pulled along by the channel
    np.testing.assert_allclose(s["S_channel"][~over], s["S"][~over], rtol=1e-13)
    np.testing.assert_allclose(
        s["Qc"], deb.intermittency * b * c._unit_sediment_discharge(R_c, s["S_channel"]),
        rtol=1e-14)
    s0 = plain._section(h, H, b)
    assert s0["S_channel"] is s0["S"] and s0["S_floodplain"] is s0["S"]


def test_the_given_channel_moves_its_load_at_its_own_velocity_under_debord():
    """Read: the sediment discharge of ``CompoundChannelFlow._evaluate``.
    Expected: the closure's at the slope of the channel's own mean velocity."""
    from test_compound_backwater import _setup, Q, B
    _, solver, deb, c, _ = _setup(hydraulic_radius=True,
                                  floodplain_interaction="debord")
    h = deb.bank_height * 1.3
    cs = deb.compound_section(h, Q, B)
    u_c = cs["Q_channel"] / (deb.channel_width * h)
    S_c = (u_c / (deb._K_r * cs["R_channel"] ** (2 / 3.0))) ** 2
    np.testing.assert_allclose(cs["S_channel"], S_c, rtol=1e-13)
    assert np.all(cs["S_channel"] < cs["S_f"])
    F = deb._evaluate(h, Q, B, None)[4]
    np.testing.assert_allclose(
        F, solver.intermittency * deb.channel_width
        * c._unit_sediment_discharge(cs["R_channel"], S_c), rtol=1e-13)
