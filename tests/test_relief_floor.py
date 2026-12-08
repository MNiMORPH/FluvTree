"""
The relief floor, on by default (``relief_floor=True`` with the default
``floodplain_relief`` s = 0.1 m; AW, 2026-12-08; docs/analysis-relief-floor/NOTES.md):
no cell is without a channel; the bank height is held at H >= s by the
floodplain's row min(H - s, F) inside the solve, and the width at b >= b_r
(20 s by default) by a smooth max in ``_width``.

What each test reads is where the mechanism acts:
- floodplain_relief = 0: the state after two steps, bit for bit that of the code
  before the floor (a sha256 recorded at fbf857b; the head's channel fills and is
  erased, as on a flat floodplain);
- a gravel channel that fills at its head (doubled supply): its bank height,
  which on a flat floodplain goes to zero and the channel is erased, stays at s;
- case E's 3-cell variant (twin tributaries, one stripped of its channel over its
  last three cells): the stripped cells start at the floor (b = b_r) and narrow
  there; their width, which the width law alone takes below b_r;
- the same cells: they grow from the floor within the first part, with no
  channel formed (births) and none erased;
- the floodplain's row of a cell on, near and away from the floor: the
  Jacobian's entries against one-sided differences;
- what the floor is not written for, at construction: a ValueError that names
  floodplain_relief=0;
- the ground from the bank top to 2 s above it: the Beaver-scale reach's start,
  which equals its flat start because no ground is wet at bankfull, and its first
  1-yr step, in one part; and the floodplain's Froude number just over the bank
  top, of the flat floodplain's order and falling with the stage.
"""
import hashlib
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

S_R = 0.1                       # the default relief [m]


def _gravel_net(n=6, valley=500.0):
    x = np.linspace(0.0, 100e3, n)
    x_bl = x[-1] + (x[1] - x[0])
    return build_network([[]], [[]], x=[x], z=[S0 * (x_bl - x)], Q=[np.full(x.size, Q)],
                         B=[np.full(x.size, valley)], x_bl=x_bl, z_bl=0.0,
                         water_surface_bl="normal", Q_s_0=2.0 * QS_EQ)


def _filling_gravel(depth, **kw):
    """Six cells of gravel, the supply doubled, no exchange; the head's channel
    ``depth`` deep, which fills within the first step of 0.1 yr."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = EvolvingChannelSolver(_gravel_net(), GRAVEL, Xi=0.0, k_w=0.1, **kw)
    zt = s.z_t.copy()
    zt[0] = s.z_f[0] - depth
    s.z_t = zt
    return s


def _twin_three():
    """Case E's 3-cell variant with the default relief and floor."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return TD._twin_tributaries_one_without_a_channel(3, floodplain_relief=S_R)


def test_a_flat_floodplain_is_the_code_before_the_floor_to_the_bit():
    """floodplain_relief = 0, the floor left at its default: the state after two
    steps of 0.1 yr hashes as at fbf857b, before the defaults changed (the
    head's channel, 0.07 m deep, fills and is erased)."""
    s = _filling_gravel(0.07, floodplain_relief=0.0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s.evolve(2, 0.1 * YR)
    blob = b"".join(np.ascontiguousarray(a).tobytes() for a in
                    (s.z_t, s.z_f, s.b, s.h, np.asarray(s._closed, bool)))
    assert bool(np.asarray(s._closed, bool)[0])
    assert hashlib.sha256(blob).hexdigest() == (
        "23829e5cf9b4387d2798b6f005b6a825cd59416b3b1585174419904415ce5ecc")


def test_a_filling_channel_keeps_its_banks_at_the_relief():
    """The defaults: the head's banks, 0.15 m high, come down towards s in a
    step of 0.1 yr (0.109 m), and to s in the next (within the floor's band,
    1 % of s), never below it; no cell is without a channel and none is
    erased."""
    s = _filling_gravel(0.15)
    eps = s._relief_floor_band * S_R
    heads = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for _ in range(2):
            s.evolve(1, 0.1 * YR)
            assert s.last_erased == 0 and not np.asarray(s._closed, bool).any()
            heads.append(float(s.z_f[0] - s.z_t[0]))
    assert min(heads) >= S_R * (1.0 - 1e-9)
    assert heads[-1] <= S_R + eps


def test_a_channel_at_the_floor_does_not_narrow_below_its_width():
    """Case E's three stripped cells start at the floor (H = s, b = b_r = 20 s =
    2 m) and narrow there (narrowing beats widening on banks below threshold;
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


def test_stripped_cells_grow_from_the_floor_with_no_channel_formed():
    """Case E's three stripped cells, marked as having no channel: in a step of
    0.02 yr they are put at the floor and grow from it (bank height above 2 s),
    and no channel is formed or erased: the floor takes the place of the
    births (which on a flat floodplain come 10 to 35 yr late with 5-yr steps)."""
    s = _twin_three()
    j = np.arange(2 * TD.NT - 3, 2 * TD.NT)
    assert np.asarray(s._closed, bool)[j].all()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s.evolve(1, 0.02 * 3.15576e7)
    assert s.last_births == 0 and s.last_erased == 0
    assert not np.asarray(s._closed, bool).any()
    assert np.all((s.z_f - s.z_t)[j] > 2.0 * S_R)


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


def test_a_valley_too_narrow_for_the_floors_width_is_refused():
    """b_r = 20 s = 2 m in a valley 2 m wide: a ValueError at construction that
    names the node and floodplain_relief=0, not a cap (AW, 2026-12-08: the
    treatment of very narrow valleys is his)."""
    with pytest.raises(ValueError, match=r"reaches 0.99 of the valley at node 0.*floodplain_relief=0"):
        EvolvingChannelSolver(_gravel_net(valley=2.0), GRAVEL, Xi=0.0, k_w=0.1)


def test_what_the_floor_is_not_written_for_is_refused_by_name():
    """A held width and the channel blend, with the defaults: a ValueError at
    construction naming floodplain_relief=0; and a held width given a relief
    after construction (a private attribute): the same at its first step."""
    net = _gravel_net()
    net.set_segment_field(0, "b_engineered", np.full(6, 20.0))
    with pytest.raises(ValueError, match=r'width="fixed".*floodplain_relief=0'):
        EvolvingChannelSolver(net, GRAVEL, Xi=0.1, width="fixed")
    with pytest.raises(ValueError, match=r"channel_blend.*floodplain_relief=0"):
        EvolvingChannelSolver(_gravel_net(), GRAVEL, Xi=0.1, k_w=0.1, channel_blend=True)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = EvolvingChannelSolver(net, GRAVEL, Xi=0.1, width="fixed", floodplain_relief=0.0)
    s._floodplain_relief = S_R
    with pytest.raises(ValueError, match=r'width="fixed".*floodplain_relief=0'):
        s.evolve(1, 0.1 * YR)


def _beaver(relief):
    """test_two_flow's Beaver-scale sand reach (10 cells of 100 m, H 0.43 m,
    B 500 m, the head's supply 1e-4 m3/s), divided flow, the floor on."""
    from fluvtree.closures.sand import SandClosure
    x = np.arange(10) * 100.0
    net = build_network([[]], [[]], x=[x], z=[0.00238 * (1000.0 - x)], Q=[np.full(10, 5.93)],
                        B=[np.full(10, 500.0)], x_bl=1000.0, z_bl=0.0,
                        water_surface_bl="normal", Q_s_0=1e-4)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return EvolvingChannelSolver(net, SandClosure(D=0.3e-3, n=0.03, tau_crit_bank=8.0),
                                     Xi=0.00404, k_w=3.1491e-7, k_n=1e-3, intermittency=0.0502,
                                     flow_parts="divided", floodplain_relief=relief, max_parts=5)


def test_no_ground_is_wet_at_bankfull():
    """The ground lies from the bank top to 2 s above it (AW, 2026-12-08), so at
    bankfull none of it is wet: the Beaver-scale reach starts at its flat start
    (the width law's balance with all the water in the channel, b 15.0377 m),
    and its first 1-yr step is one part. With the ground spread over the bank
    top plus and minus s, half the floodplain was wet at bankfull and carried
    55 % of the water, the start was 6.82 m wide, and the step stalled
    (docs/analysis-relief-floor/NOTES.md, P8, P9)."""
    flat, s = _beaver(0.0), _beaver(S_R)
    np.testing.assert_allclose(s.b, flat.b, rtol=1e-9)
    np.testing.assert_allclose(s.h, flat.h, rtol=1e-9)
    assert abs(float(flat.b[0]) - 15.0377) < 1e-4
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s.evolve(1, YR)
    assert s.last_substeps == 1


def test_the_floodplain_froude_number_falls_to_zero_at_the_onset():
    """The floodplain's own Froude number takes the standard hydraulic depth,
    wetted area over wetted top width: with relief, the wetted bands' mean
    depth. Read: Fr_f of the Beaver-scale reach's start just over its bank
    top, the lowest ground. Expected: of the flat floodplain's order there
    (flat 0.01 at 1e-6 m), and falling with the stage, as on a flat
    floodplain. With the mean depth over the whole floodplain it was 5.3 at
    1e-6 m on the junction case's start and grew as the stage fell
    (docs/analysis-relief-floor/NOTES.md, P9)."""
    flat, s = _beaver(0.0), _beaver(S_R)
    H = s.z_f - s.z_t
    fr = [s._froude_parts(H + x, H, s.b)[1].max() for x in (1e-8, 1e-6)]
    fr_flat = flat._froude_parts(H + 1e-6, H, flat.b)[1].max()
    assert 0.0 < fr[1] < 3.0 * fr_flat
    assert fr[0] < fr[1]
