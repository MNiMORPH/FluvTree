"""
The exchange between channel and floodplain over a step (AW, 2026-11-29).

Lateral migration at the rate set by ``Xi`` closes the gap between the bank top
and the water surface. Its rate at the end of a step, times the step, has no bound:
at ``Xi = 1`` and a trial state with high banks it is tens of times the channel's
load. Taken as the relaxation it is, ``du/dt = -rho u + r`` for
``u = (b / B)(H - h)`` with ``r`` (what everything else does to ``u``) steady over
the step, the floodplain's row is, with ``x = rho dt``, ``E = exp(-x)``,
``phi = (1 - E) / x``,

    F0 phi + u (1 - phi) - u_old (E - phi),

``F0`` the floodplain's balance without the exchange. No exchange: ``F0``. Small
``x``: ``F0 + x (u + u_old) / 2``, the exchange as a rate. Large ``x``:
``u = -(F0 - u + u_old) / x``, the bank top at the water surface but for what the
other fluxes do in a relaxation time: channel and floodplain as one (GRLP).
"""

import numpy as np

from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

from test_evolving_channel import GRAVEL, YR, _net


def _state(Xi, relaxed):
    """A solver and a state off equilibrium, set by hand (every cell held open)."""
    s = EvolvingChannelSolver(_net(1.0), GRAVEL, Xi=Xi, k_w=1.0,
                              floodplain_relief=0.0)     # the row read is F, which the floor replaces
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


def _pieces(s, zt, zf, h, dt):
    """x = rho dt, u and u_old of the state, computed apart from the solver's row."""
    sec = s._section(h, zf - zt, s.b)
    x = dt * sec["relax"] * s._Bn / ((1 - s.lambda_p) * s.b * (s._Bn - s.b))
    u = s.b / s._Bn * ((zf - zt) - h)
    u_old = s.b / s._Bn * ((s.z_f - s.z_t) - s.h)
    return x, u, u_old


def test_no_exchange_and_full_exchange_are_its_two_ends():
    """Read: the floodplain's rows. Expected: with Xi = 0 the rows of the balance
    alone, whichever way the exchange is taken; with Xi = 1 over a very long step,
    u + (F0 - u + u_old) / x: the bank top at the water surface, but for the other
    fluxes' work in one relaxation time."""
    s, zt, zf, h = _state(0.0, True)
    s0, _, _, _ = _state(0.0, False)
    np.testing.assert_array_equal(_floodplain_rows(s, zt, zf, h, 3 * YR),
                                  _floodplain_rows(s0, zt, zf, h, 3 * YR))
    s, zt, zf, h = _state(1.0, True)
    dt = 1e5 * YR
    rows = _floodplain_rows(s, zt, zf, h, dt)
    F0 = _floodplain_rows(s0, zt, zf, h, dt)
    x, u, u_old = _pieces(s, zt, zf, h, dt)
    moving = x > 0                                     # no load, no migration
    assert moving.sum() > 50 and x[moving].min() > 1e4
    np.testing.assert_allclose(
        rows[moving], u[moving] + (F0 - u + u_old)[moving] / x[moving],
        rtol=1e-9, atol=1e-12)
    assert np.all(np.abs(rows[moving] - u[moving]) < 1e-3 * np.abs(u[moving]) + 1e-2)


def test_it_is_the_rate_form_to_first_order_in_the_step():
    """Read: the floodplain's rows at one state over a step in which the exchange
    closes 1e-3 of the gap. Expected: the row over phi is F0 + x (u + u_old) / 2,
    the exchange as a rate (the mean of its start and end), to within a share of
    the exchange's own part of the order of x, and not of order one."""
    Xi = 0.01
    s, zt, zf, h = _state(Xi, True)
    n0, _, _, _ = _state(0.0, False)                   # the rows without exchange
    x1 = _pieces(s, zt, zf, h, 1.0)[0]
    dt = 1e-3 / x1.max()
    x, u, u_old = _pieces(s, zt, zf, h, dt)
    rows, F0 = (_floodplain_rows(k, zt, zf, h, dt) for k in (s, n0))
    moving = x > 0
    assert moving.sum() > 50
    np.testing.assert_array_equal(rows[~moving], F0[~moving])
    phi = -np.expm1(-x[moving]) / x[moving]
    part = np.abs(x * (u + u_old) / 2)[moving]         # the exchange's own part
    off = np.abs(rows[moving] / phi - (F0 + x * (u + u_old) / 2)[moving]) / part
    assert np.max(off) < 1e-3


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
