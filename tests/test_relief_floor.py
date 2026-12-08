"""
The relief floor (``_relief_floor``, a private trial, off; AW, 2026-12-08;
docs/analysis-relief-floor/NOTES.md): no cell is without a channel; the bank
height is held at H >= s, the floodplain's relief, by the floodplain's row
min(H - s, F) inside the solve, and the width at b >= b_r (20 s by default) by a
smooth max in ``_width``.

What each test reads is where the mechanism acts:
- the switch on with no relief: the state after two steps, bit for bit that of
  the switch off (the floor acts only with s > 0);
- a gravel channel that fills at its head (doubled supply): its bank height,
  which today goes to zero and the channel is erased, stays at s;
- the cells of case E's 3-cell variant, put at the floor (b = b_r = 1 m) and
  narrowing there: their width, which the width law alone takes below b_r;
- the floodplain's row of a cell on, near and away from the floor: the
  Jacobian's entries against one-sided differences;
- b_r at 0.99 of a valley: refused, not capped (AW, 2026-12-08).
"""
import functools
import os
import sys
import warnings

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from fluvtree.processes import build_network                  # noqa: E402
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver  # noqa: E402
from test_evolving_channel import GRAVEL, YR, S0, Q, QS_EQ    # noqa: E402
import test_dynamic_confluence as TD                         # noqa: E402

S_R = 0.05


def _filling_gravel(relief, floor):
    """Six cells of gravel, the supply doubled, no exchange; the head's channel
    0.07 m deep, which fills within the first step of 0.1 yr."""
    x = np.linspace(0.0, 100e3, 6)
    x_bl = x[-1] + (x[1] - x[0])
    net = build_network([[]], [[]], x=[x], z=[S0 * (x_bl - x)], Q=[np.full(x.size, Q)],
                        B=[np.full(x.size, 500.0)], x_bl=x_bl, z_bl=0.0,
                        water_surface_bl="normal", Q_s_0=2.0 * QS_EQ)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = EvolvingChannelSolver(net, GRAVEL, Xi=0.0, k_w=0.1, floodplain_relief=relief)
    s._relief_floor = floor
    zt = s.z_t.copy()
    zt[0] = s.z_f[0] - 0.07
    s.z_t = zt
    return s


def _twin_three(floor=True):
    """Case E's 3-cell variant with relief S_R, the floor on."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        TD_solver = TD.EvolvingChannelSolver
        TD.EvolvingChannelSolver = functools.partial(EvolvingChannelSolver,
                                                     floodplain_relief=S_R)
        try:
            s = TD._twin_tributaries_one_without_a_channel(3)
        finally:
            TD.EvolvingChannelSolver = TD_solver
    s._relief_floor = floor
    return s


def test_the_floor_with_no_relief_is_todays_code_to_the_bit():
    """Switch on, s = 0: the state after two steps of 0.1 yr is bitwise that of
    the switch off (here the head's channel fills and is erased in both)."""
    states = []
    for floor in (False, True):
        s = _filling_gravel(0.0, floor)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            s.evolve(2, 0.1 * YR)
        states.append(b"".join(np.ascontiguousarray(a).tobytes() for a in
                               (s.z_t, s.z_f, s.b, s.h, np.asarray(s._closed, bool))))
        erased = s.last_erased + int(np.asarray(s._closed, bool)[0])
    assert erased >= 1
    assert states[0] == states[1]


def test_a_filling_channel_keeps_its_banks_at_the_relief():
    """s = 0.05 m: the head's banks, 0.07 m high, come down to s and stay there
    through three steps (within the floor's band, 1 % of s); no cell is without
    a channel and none is erased. Without the floor the same run erases the
    head's channel (bank height zero)."""
    s = _filling_gravel(S_R, True)
    eps = s._relief_floor_band * S_R
    heads = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for _ in range(3):
            s.evolve(1, 0.1 * YR)
            assert s.last_erased == 0 and not np.asarray(s._closed, bool).any()
            heads.append(float(s.z_f[0] - s.z_t[0]))
    assert min(heads) >= S_R * (1.0 - 1e-9)
    assert max(heads[1:]) <= S_R + eps


def test_a_channel_at_the_floor_does_not_narrow_below_its_width():
    """Case E's three stripped cells start at the floor (H = s, b = b_r = 20 s =
    1 m) and narrow there (narrowing beats widening on banks below threshold;
    docs/analysis-newton-failures/seed_out): after a step of 0.001 yr the
    two upper cells are held at b_r to the band's rounding (b_r <= b <= 1.01 b_r)
    while they deepen."""
    s = _twin_three()
    j = np.arange(2 * TD.NT - 3, 2 * TD.NT)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s.evolve(1, 0.001 * 3.15576e7)
    b_r = s._floor_width()
    assert b_r == pytest.approx(20 * S_R)
    assert np.all(s.b[j] >= b_r)
    assert np.all(s.b[j[:2]] <= 1.01 * b_r)
    assert np.all((s.z_f - s.z_t)[j] > S_R)


@pytest.mark.parametrize("target", [-3.0, 0.3, 3.0])
def test_the_floodplain_row_at_the_floor_matches_differences(target):
    """Case E's 3-cell variant at the floor, a part of 1e-4 yr; cell 60's thalweg
    moved until u = (H - s) - F is ``target`` times the band (-3: on the floor,
    the row is H - s; 0.3: inside the band; 3: off it, the row is F). Its
    floodplain row's entries in its own z_t, z_f and h against forward
    differences of 1e-7 m, to 1e-5 of the column's largest entry (the measured
    error falls with the step: docs/analysis-relief-floor/jaccheck.py)."""
    s = _twin_three()
    with warnings.catch_warnings(), np.errstate(all="ignore"):
        warnings.simplefilter("ignore")
        s._take_state()
        s._lift_to_floor()
        s._closed_fixed = s._closed.copy()
        n, j = s._n, 2 * TD.NT - 2
        eps = s._relief_floor_band * S_R
        dt = 1e-4 * 3.15576e7
        old = (s.z_t.copy(), s.z_f.copy(), s.b.copy())
        zt0, zf0, h0, b0 = s.z_t.copy(), s.z_f.copy(), s.h.copy(), s.b.copy()

        def u(d):
            zt = zt0.copy()
            zt[j] += d
            s._reduced(zt, zf0, h0, b0.copy(), old, dt, False)
            return ((zf0[j] - zt[j] - S_R) - s._last_F[j]) / eps - target
        lo, hi = -2.0, 2.0
        flo = u(lo)
        assert np.sign(flo) != np.sign(u(hi))
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            fm = u(mid)
            if np.sign(fm) == np.sign(flo):
                lo, flo = mid, fm
            else:
                hi = mid
        zt = zt0.copy()
        zt[j] += 0.5 * (lo + hi)
        res, b, J = s._reduced(zt, zf0.copy(), h0.copy(), b0.copy(), old, dt, True)
        J = J.toarray()
        for c in (j, n + j, 2 * n + j):
            x = [zt.copy(), zf0.copy(), h0.copy()]
            x[c // n][j] += 1e-7
            fd = (s._reduced(x[0], x[1], x[2], b.copy(), old, dt, False)[0] - res) / 1e-7
            scale = max(np.max(np.abs(fd)), 1e-12)
            assert abs(J[n + j, c] - fd[n + j]) < 1e-5 * scale, (c, J[n + j, c], fd[n + j])


def test_a_floor_width_that_reaches_the_valley_is_refused():
    """b_r at 0.99 of a valley: a ValueError naming the node, not a cap
    (AW, 2026-12-08: the treatment of very narrow valleys is his)."""
    s = _filling_gravel(S_R, True)
    s._relief_floor_width = 0.99 * 500.0
    with pytest.raises(ValueError, match="reaches 0.99 of the valley at node 0"):
        s._floor_width()
