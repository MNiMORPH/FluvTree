"""
The transport laws of the gravel closure (``GravelClosure(transport_law=...)``; AW,
2026-11-28): Wong and Parker (2006) as in GRLP; Wong and Parker with a power-law
taper below a join; Parker (1990); Wilcock and Crowe (2003). The constants of the
last two were read in the papers.
"""

import numpy as np
import pytest

from fluvtree.closures.gravel import GravelClosure

D = 0.03


def _c(**kw):
    return GravelClosure(D=D, **kw)


def _W(c, t):
    return c.dimensionless_transport(t) / np.asarray(t, float) ** 1.5


def test_the_default_is_wong_and_parker_with_nothing_below_the_threshold():
    c = _c()
    t = np.array([0.0, 0.02, 0.0495, 0.06, 0.2])
    np.testing.assert_array_equal(c.dimensionless_transport(t),
                                  3.97 * np.maximum(t - 0.0495, 0.0) ** 1.5)
    R_h, S = np.array([0.2, 0.6, 1.5]), 0.005
    np.testing.assert_array_equal(
        c._unit_sediment_discharge(R_h, S),
        3.97 * (c.R * c.g) ** 0.5 * D ** 1.5
        * np.maximum(R_h * S / (c.R * D) - 0.0495, 0.0) ** 1.5)


@pytest.mark.parametrize("m", [7.5, 14.2, 3.0])
def test_the_taper_joins_wong_and_parker_in_value_and_slope(m):
    """Read: q* of the tapered law. Expected: Wong and Parker at and above the
    join tau*_c (m + 1.5) / m; below it W* = q* / tau***1.5 goes as tau***m; and
    the slope d ln W* / d ln tau* is m on both sides of the join."""
    c, wp = _c(transport_law="wong_parker_tapered", taper_exponent=m), _c()
    tj = 0.0495 * (m + 1.5) / m
    above = tj * np.array([1.0, 1.0001, 1.3, 3.0])
    np.testing.assert_allclose(c.dimensionless_transport(above),
                               wp.dimensionless_transport(above), rtol=1e-14)
    below = tj * np.array([0.01, 0.3, 0.467 / 1.2, 0.9, 0.999999])
    np.testing.assert_allclose(_W(c, below), _W(wp, tj) * (below / tj) ** m, rtol=1e-12)
    assert np.all(c.dimensionless_transport(below) > 0)
    e = 1e-6
    for side in (-1.0, 1.0):
        t0, t1 = tj * (1 + side * e), tj * (1 + 2 * side * e)
        slope = np.log(_W(c, t1) / _W(c, t0)) / np.log(t1 / t0)
        np.testing.assert_allclose(slope, m, rtol=2e-4)


def test_the_default_taper_joins_at_the_stress_of_the_self_formed_channel():
    """With Wilcock and Crowe's exponent, 7.5, the join is at 1.2 tau*_c, which is
    (1 + epsilon) tau*_c: the self-formed channel and its load are GRLP's."""
    c, wp = _c(transport_law="wong_parker_tapered"), _c()
    assert c.taper_exponent == 7.5
    np.testing.assert_allclose(0.0495 * (7.5 + 1.5) / 7.5,
                               (1 + c.epsilon) * c.tau_star_c, rtol=1e-15)
    np.testing.assert_allclose(c.k_Qs, wp.k_Qs, rtol=1e-13)
    Q, S = 100.0, 0.005
    np.testing.assert_allclose(c.sediment_discharge(Q, S), wp.sediment_discharge(Q, S),
                               rtol=1e-13)


def test_parker_1990_as_printed():
    """W* = 0.00218 at phi = 1 (tau* = 0.0386); the branches meet at 1 and at
    1.59 in value and in slope (Parker, 1990, p. 420); the load goes as the stress
    to the 15.7 at low rates (his eq. 6)."""
    c = _c(transport_law="parker_1990")
    np.testing.assert_allclose(_W(c, 0.0386), 0.00218, rtol=1e-14)
    for p, tol in ((1.0, 1e-7), (1.59, 2e-3)):
        t = 0.0386 * p
        lo, hi = _W(c, t * (1 - 1e-9)), _W(c, t * (1 + 1e-9))
        np.testing.assert_allclose(lo, hi, rtol=tol)
        s_lo = np.log(_W(c, t * (1 - 1e-6)) / _W(c, t * (1 - 2e-6))) / np.log((1 - 1e-6) / (1 - 2e-6))
        s_hi = np.log(_W(c, t * (1 + 2e-6)) / _W(c, t * (1 + 1e-6))) / np.log((1 + 2e-6) / (1 + 1e-6))
        np.testing.assert_allclose(s_lo, s_hi, rtol=2e-2)
    q = c.dimensionless_transport(np.array([0.01, 0.02]))
    np.testing.assert_allclose(np.log(q[1] / q[0]) / np.log(2.0), 15.7, rtol=1e-12)
    np.testing.assert_allclose(_W(c, 0.0386 * 3.0), 0.00218 * 5474 * (1 - 0.853 / 3) ** 4.5,
                               rtol=1e-14)


def test_wilcock_and_crowe_as_printed():
    """W* = 0.002 at phi = 1 (tau* = 0.036 with no sand); 0.002 phi**7.5 below
    1.35 and 14 (1 - 0.894 / phi**0.5)**4.5 above, which meet there."""
    c = _c(transport_law="wilcock_crowe")
    np.testing.assert_allclose(_W(c, 0.036), 0.002, rtol=1e-14)
    np.testing.assert_allclose(_W(c, 0.036 * 0.6), 0.002 * 0.6 ** 7.5, rtol=1e-14)
    np.testing.assert_allclose(_W(c, 0.036 * 2.0), 14 * (1 - 0.894 / 2 ** 0.5) ** 4.5,
                               rtol=1e-14)
    t = 0.036 * 1.35
    np.testing.assert_allclose(_W(c, t * (1 - 1e-9)), _W(c, t * (1 + 1e-9)), rtol=5e-3)
    c2 = _c(transport_law="wilcock_crowe", tau_star_r=0.021)      # a sandy bed
    np.testing.assert_allclose(_W(c2, 0.021), 0.002, rtol=1e-14)


@pytest.mark.parametrize("law", GravelClosure.TRANSPORT_LAWS)
def test_the_self_formed_channel_carries_the_law_at_its_own_stress(law):
    """Read: the closure's load of the self-formed channel (``sediment_discharge``,
    through ``k_Qs``) and the fixed-width law at that channel's width. Expected:
    width times the law at (1 + epsilon) tau*_c."""
    c = _c(transport_law=law)
    Q, S = 100.0, 0.005
    b = c.channel_width(Q, S)
    q = (c.R * c.g) ** 0.5 * D ** 1.5 * c.dimensionless_transport(
        (1 + c.epsilon) * c.tau_star_c)
    np.testing.assert_allclose(c.sediment_discharge(Q, S), b * q, rtol=1e-12)
    np.testing.assert_allclose(c.sediment_discharge_fixed_width(Q, S, b), b * q,
                               rtol=1e-12)
    h = c.channel_depth(S)
    np.testing.assert_allclose(c._unit_sediment_discharge(h, S), q, rtol=1e-12)


def test_an_unknown_law_is_refused():
    with pytest.raises(ValueError):
        _c(transport_law="meyer_peter_mueller")


def test_the_bank_taper_joins_the_excess_stress_in_value_and_slope():
    """Read: the excess bank stress to which widening is proportional
    (``EvolvingChannelSolver._bank_excess``). Expected: by default
    max(tau - tau_c, 0); with the exponent p, tau - tau_c at and above the join
    tau_c p / (p - 1), (tau_j - tau_c) (tau / tau_j)**p below it, and the same
    logarithmic slope p on both sides of the join. p = 6 joins at 1.2 tau_c."""
    from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
    from test_dynamic_against_base import RIVERS, net, k_w_for_widening_time
    r = RIVERS["gravel"]
    kw = dict(Xi=0.01, k_w=k_w_for_widening_time(r, 0.3))   # banks above every join
    plain = EvolvingChannelSolver(net(r, 1.0), r["c"], **kw)
    tc = plain._tau_c
    t = tc * np.array([0.0, 0.5, 1.0, 1.1, 1.2, 2.0])
    np.testing.assert_array_equal(plain._bank_excess(t), np.maximum(t - tc, 0.0))
    for p in (6.0, 3.0):
        s = EvolvingChannelSolver(net(r, 1.0), r["c"], bank_taper_exponent=p, **kw)
        tj = tc * p / (p - 1)
        up = tj * np.array([1.0, 1.01, 2.0])
        np.testing.assert_allclose(s._bank_excess(up), up - tc, rtol=1e-14)
        dn = tj * np.array([0.1, 0.5, 0.999999])
        np.testing.assert_allclose(s._bank_excess(dn), (tj - tc) * (dn / tj) ** p,
                                   rtol=1e-13)
        for side in (-1.0, 1.0):
            a, b = tj * (1 + side * 1e-6), tj * (1 + side * 2e-6)
            slope = np.log(s._bank_excess(b) / s._bank_excess(a)) / np.log(b / a)
            np.testing.assert_allclose(slope, p, rtol=1e-4)
    np.testing.assert_allclose(tc * 6.0 / 5.0, 1.2 * tc, rtol=1e-15)
    with pytest.raises(ValueError):
        EvolvingChannelSolver(net(r, 1.0), r["c"], bank_taper_exponent=1.0, **kw)


def test_fast_banks_with_a_gentle_taper_widen_to_the_valley():
    """Below the bank threshold the narrowing of the tapered transport law goes as
    the stress to the 9. A widening taper of exponent 6 falls more slowly, so with
    fast banks widening exceeds narrowing at every width in the valley, and the
    solver refuses the valley-wide channel; a taper of 20 holds a channel, wider
    than the near-threshold one."""
    from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
    from test_dynamic_against_base import RIVERS, net, k_w_for_widening_time
    r = RIVERS["gravel"]
    c = GravelClosure(D=D, transport_law="wong_parker_tapered")
    kw = dict(Xi=0.01, k_w=k_w_for_widening_time(r, 0.01))
    with pytest.raises(NotImplementedError):
        EvolvingChannelSolver(net(r, 1.0), c, bank_taper_exponent=6.0, **kw)
    s = EvolvingChannelSolver(net(r, 1.0), c, bank_taper_exponent=20.0, **kw)
    sharp = EvolvingChannelSolver(net(r, 1.0), c, **kw)
    assert np.all(s.b > sharp.b) and np.all(s.b < 0.5 * s._Bn)
    sec = s._section(s.h, s.z_f - s.z_t, s.b)
    np.testing.assert_allclose(sec["dbdt"], 0.0, atol=1e-12 * s.k_w * s._tau_c)
