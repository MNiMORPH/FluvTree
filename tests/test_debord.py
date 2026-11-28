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
