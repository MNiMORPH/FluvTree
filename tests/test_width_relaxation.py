"""
The width over a step as a relaxation towards the balance of widening and
narrowing (AW, 2026-11-29; docs/note-width-relaxation), on its own: the routine
is given depths and bank heights and asked for the width after a time.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "docs",
                                "analysis-stage2-benchmark"))
from rivers import RIVERS, YR, net, k_w_for_widening_time    # noqa: E402

from fluvtree.closures.gravel import GravelClosure           # noqa: E402
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver  # noqa: E402


def _case():
    """The gravel river's channel (tapered law, banks of widening time 0.07 yr)
    with the flow depth set from 0.8 to 1.25 of bankfull along the reach: channels
    that will narrow, hold, and widen."""
    r = RIVERS["gravel"]
    c = GravelClosure(D=0.03, transport_law="wong_parker_tapered")
    s = EvolvingChannelSolver(net(r, 1.0), c, Xi=0.01, k_w=k_w_for_widening_time(r, 0.07))
    H = (s.z_f - s.z_t).copy()
    h = s.h * np.linspace(0.8, 1.25, s._n)

    def rate(b):
        return s._section(h, H, b, only_width=True)["dbdt"]
    return s, h, H, s.b.copy(), rate


def test_over_a_short_time_the_width_moves_at_the_laws_rate():
    s, h, H, b0, rate = _case()
    dt = 1e-4 * YR
    b = s._width_relaxation(h, H, b0, dt)
    g0 = rate(b0)
    assert np.any(g0 > 0) and np.any(g0 < 0)
    np.testing.assert_allclose(b - b0, dt * g0, rtol=0.01, atol=1e-9)


def test_the_width_never_passes_its_balance_and_never_turns_back():
    """Over 5 and 50,000 yr. Expected: every width has moved in the direction of its
    rate at the start; where it has not arrived, the rate there still has that
    sign (it has not passed the balance); and after 50,000 yr every cell whose
    balance lies inside the bounds is at it: the rate is less than a millionth
    of the largest at the start."""
    s, h, H, b0, rate = _case()
    g0 = rate(b0)
    for years in (5.0, 5.0e4):
        b = s._width_relaxation(h, H, b0, years * YR)
        assert np.all((b - b0) * g0 >= 0)
        g = rate(b)
        assert np.all(g * g0 >= -1e-12 * np.abs(g0).max() ** 2)
    floor, cap = s._least_width(H), s._Bn
    inside = (b > floor * (1 + 1e-6)) & (b < cap * (1 - 1e-6))
    assert inside.sum() > s._n // 2
    assert np.max(np.abs(g[inside])) < 1e-6 * np.abs(g0).max()


def test_the_relaxed_width_follows_the_laws_own_solution_at_fixed_depth():
    """Against the width law integrated at these depths by fourth-order
    Runge-Kutta in 4,000 steps, over 0.05 yr. Expected: within 1 % of the change
    in the middle cell of the distribution, and within 10 % in the worst (a
    channel just starting to narrow, whose narrowing then reinforces itself);
    0.2 % and 5.8 % when written."""
    s, h, H, b0, rate = _case()
    dt = 0.05 * YR
    x, d = b0.copy(), dt / 4000
    for _ in range(4000):
        k1 = rate(x); k2 = rate(x + 0.5 * d * k1)
        k3 = rate(x + 0.5 * d * k2); k4 = rate(x + d * k3)
        x = x + d * (k1 + 2 * k2 + 2 * k3 + k4) / 6
    b = s._width_relaxation(h, H, b0, dt)
    moved = np.abs(x - b0) > 1e-6
    err = np.abs(b - x)[moved] / np.abs(x - b0)[moved]
    assert np.median(err) < 0.01
    assert err.max() < 0.10


def test_the_relaxed_width_has_one_value_whatever_the_guess():
    s, h, H, b0, rate = _case()
    assert s._width_relaxed
    dt = 0.5 * YR
    one = s._width(h, H, b0.copy(), b0, dt)
    for guess in (0.2 * b0, 3.0 * b0, np.full_like(b0, 400.0)):
        np.testing.assert_array_equal(s._width(h, H, guess, b0, dt), one)


def _two_flow_case():
    """The Beaver Y in two flows (tests/test_two_flow.py), its floodplain state sigma
    that of the start of a solve, depths 0.9 to 1.2 of the normal flow's."""
    import test_two_flow as T
    net, s = T._beaver_y("two")
    h = s.h * np.linspace(0.9, 1.2, s._n)
    s._sig_now = s._sigma_start(h)
    return s, h, (s.z_f - s.z_t).copy(), s.b.copy()


def test_the_width_relaxation_is_its_reference_to_the_last_bit():
    """The width relaxation evaluates the rate of the width at several trial widths
    in one call (docs/analysis-width-speed); the reference takes one at a time.
    Expected: the same widths and brackets, bitwise, over steps from 1e-4 to
    5e4 yr, in one flow (cells that narrow and widen to a balance; and, with
    depths of 0.3 to 3 times the normal flow's, 67 of 101 with no balance, which
    go to their bounds) and in two, and at any number of cell-points to a call
    (1: the march one width at a time, as in the reference; 10**6: the whole
    march in a few calls)."""
    s1, h1, H1, b1, _ = _case()
    s2, h2, H2, b2 = _two_flow_case()
    checked = 0
    h3 = s1.h * np.linspace(0.3, 3.0, s1._n)
    for s, h, H, b0 in ((s1, h1, H1, b1), (s1, h3, H1, b1), (s2, h2, H2, b2)):
        for years in (1e-4, 0.5, 5.0, 5.0e4):
            ref = s._width_relaxation_reference(h, H, b0, years * YR)
            bracket = s._last_bracket.copy()
            for cells in (1, 64, 1024, 10 ** 6):
                s._width_batch_cells = cells
                new = s._width_relaxation(h, H, b0, years * YR)
                assert np.array_equal(new.view(np.int64), ref.view(np.int64))
                assert np.array_equal(s._last_bracket.view(np.int64), bracket.view(np.int64))
                checked += 1
            s._width_batch_cells = 1024
    assert checked == 48


def test_the_width_rate_alone_is_that_of_the_whole_section_in_two_flows():
    """``_section(..., only_width=True)``, which the width solve calls some fifty times
    a solve, forms the channel's discharge in two flows from the geometry alone
    (docs/analysis-width-speed); the whole section forms it with the parts' levels,
    slopes, floors and derivatives (``_parts_two``). Expected: the same rate of the
    width, bitwise, on the Beaver Y in two flows (a junction; 6 of 15 nodes over
    their banks, and all 15), without and with Debord's drag, without and with the
    per-part floor and the fitted friction weight, in the plain and the scaled
    form, at widths from half to twice the channel's."""
    import test_two_flow as T
    checked = 0
    for drag in (None, "debord"):
        s = T._beaver_y("two")[1]
        if drag:
            s.floodplain_interaction = drag
        H = s.z_f - s.z_t
        k = np.arange(s._n)
        for over in (1.0, 1.3):
            h = over * s.h * (1.0 + 0.02 * np.sin(k + 0.5))
            s._sig_now = s._sigma_dcm(h, H, s.b) * (1.0 + 0.1 * np.cos(k))
            for form in ("plain", "scaled"):
                s.hydraulics_form = form
                for floor, fit in ((None, None), (0.1, 10.0 / 3.0)):
                    s._energy_floor, s._friction_fit = floor, fit
                    s._floor_anchor = h.copy()
                    for f in (0.5, 1.0, 2.0):
                        b = f * s.b
                        alone = s._section(h, H, b, only_width=True)["dbdt"]
                        whole = s._section(h, H, b)["dbdt"]
                        assert np.array_equal(alone.view(np.int64), whole.view(np.int64))
                        assert np.count_nonzero(alone) > s._n // 2
                        checked += 1
    assert checked == 48
