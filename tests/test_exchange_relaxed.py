"""
The exchange between channel and floodplain over a step (AW, 2026-11-29).

Lateral migration at the rate set by ``Xi`` closes the gap between the bank top
and the water surface. Its rate at the end of a step, times the step, has no bound:
at ``Xi = 1`` and a trial state with high banks it is tens of times the channel's
load. Taken as the relaxation it is, with ``E = exp(-rho dt)``, the floodplain's
row is

    F0 E + (b / B) (H - h) (1 - E),

``F0`` the floodplain's balance without the exchange: no exchange at ``E = 1``,
channel and floodplain moving as one (GRLP) at ``E = 0``, and the balance with the
exchange as a rate to first order in ``rho dt``.
"""

import numpy as np

from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

from test_evolving_channel import GRAVEL, YR, _net


def _state(Xi, relaxed):
    """A solver and a state off equilibrium, set by hand (every cell held open)."""
    s = EvolvingChannelSolver(_net(1.0), GRAVEL, Xi=Xi, k_w=1.0)
    s._exchange_relaxed = relaxed
    s._closed_fixed = np.zeros(s._n, bool)
    k = np.arange(s._n)
    zt = s.z_t - 0.3 - 0.1 * np.sin(k)                # banks higher than the flow
    zf = s.z_f + 0.05 * np.cos(0.7 * k)
    h = s.h * (1.0 + 0.1 * np.sin(1.3 * k))
    return s, zt, zf, h


def _floodplain_rows(s, zt, zf, h, dt):
    n = s._n
    return s._system(zt, zf, h, s.b, s.z_t, s.z_f, s.b, dt, False)[0][n:2 * n]


def test_no_exchange_and_full_exchange_are_its_two_ends():
    """Read: the floodplain's rows. Expected: with Xi = 0 the rows of the balance
    alone, whichever way the exchange is taken; with Xi = 1 over a very long step,
    (b / B)(H - h): the bank top at the water surface."""
    s, zt, zf, h = _state(0.0, True)
    s0, _, _, _ = _state(0.0, False)
    np.testing.assert_array_equal(_floodplain_rows(s, zt, zf, h, 3 * YR),
                                  _floodplain_rows(s0, zt, zf, h, 3 * YR))
    s, zt, zf, h = _state(1.0, True)
    rows = _floodplain_rows(s, zt, zf, h, 1e5 * YR)
    moving = s._section(h, zf - zt, s.b)["Qc"] > 0     # no load, no migration
    assert moving.sum() > 50
    np.testing.assert_allclose(rows[moving],
                               (s.b / s._Bn * ((zf - zt) - h))[moving], rtol=1e-9)


def test_it_is_the_rate_form_to_first_order_in_the_step():
    """Read: the floodplain's rows at one state, by the relaxation and by the rate
    at the end of the step, over a step in which the exchange closes 1e-3 of the
    gap. The row of the relaxation, divided by E, is the same equation as the rate
    form's with rho dt replaced by exp(rho dt) - 1. Expected: the two differ by
    about half of 1e-3 of the exchange's own part of the row, and not by a share
    of it of order one."""
    Xi = 0.01
    s, zt, zf, h = _state(Xi, True)
    r, _, _, _ = _state(Xi, False)
    n0, _, _, _ = _state(0.0, False)                   # the rows without exchange
    sec = s._section(h, zf - zt, s.b)
    rho = sec["relax"] * s._Bn / ((1 - s.lambda_p) * s.b * (s._Bn - s.b))
    dt = 1e-3 / rho.max()
    a, b_, c = (_floodplain_rows(x, zt, zf, h, dt) for x in (s, r, n0))
    part = np.abs(b_ - c)                              # the exchange's own part
    moving = part > 0                                  # no load, no migration
    assert moving.sum() > 50
    np.testing.assert_array_equal(a[~moving], b_[~moving])
    E = np.exp(-rho * dt)
    off = np.abs(a / E - b_)[moving] / part[moving]
    assert np.max(off) < 1e-3 and np.max(off) > 1e-4   # near rho dt / 2 at most


def test_the_row_stays_small_where_the_rate_form_is_enormous():
    """Read: the largest of the floodplain's rows at a state with the head channel's
    banks 5 m high, Xi = 1, a step of 31.25 yr (docs/analysis-gravel-threshold/
    DIAGNOSIS.md: the state at which a long step failed). Expected: less than the
    gap itself by the relaxation, where the rate form gives more than 1,000 m."""
    out = {}
    for relaxed in (True, False):
        s, zt, zf, h = _state(1.0, relaxed)
        zt = zt.copy(); zt[0] = zf[0] - 5.0
        out[relaxed] = np.abs(_floodplain_rows(s, zt, zf, h, 31.25 * YR)).max()
    assert out[True] < 5.0
    assert out[False] > 1000.0
