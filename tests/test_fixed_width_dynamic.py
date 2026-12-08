"""
The evolving-channel solver with its channel width held (``width="fixed"``): a
channel of a declared width beside a floodplain that stores sediment.

What each test reads is what the option sets:
- the width: the solver's ``b`` after a run, against the segment field it was
  given;
- the steady state: the slope of the thalweg and the bank height, against the
  closure's fixed-width transport law solved apart from the solver for the
  slope at which a channel of that width carries the supply, and against the
  finite-volume solver (a channel of the same width with no floodplain), which
  must come to the same slope;
- that a channel is never erased: the count of erased channels and the state of
  each cell, in a channel narrower than twice its bank height, which the
  dynamic model erases.
"""

import warnings

import numpy as np
import pytest
from scipy.optimize import brentq

from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
from fluvtree.solvers.finite_volume import FiniteVolumeSolver
from test_dynamic_against_base import RIVERS, YR, load, net, k_w_for_widening_time


def _width(r):
    """A width to hold: the closure's own at the initial slope."""
    return float(r["c"].channel_width(r["Q"], r["S0"]))


def _fixed(r, factor, b, Xi=0.1, **kw):
    nw = net(r, factor)
    nw.set_segment_field(0, "b_engineered", np.full(r["X"].size, b))
    return EvolvingChannelSolver(nw, r["c"], Xi=Xi, width="fixed", floodplain_relief=0.0, **kw)


def _to_steady(solver, read, dt=2e4 * YR, max_steps=400):
    last = np.inf
    for _ in range(max_steps):
        z = read().copy()
        solver.evolve(1, dt)
        last = np.max(np.abs(read() - z))
        if last < 1e-7:
            break
    return last


@pytest.mark.parametrize("name, factor", [
    ("gravel", 2.0), ("gravel", 0.5), ("sand", 2.0), ("sand", 0.5)])
def test_steady_state_is_that_of_the_fixed_width_law(name, factor):
    r = RIVERS[name]
    c, Q, b, Qs = r["c"], r["Q"], _width(r), load(r, factor)
    S_law = brentq(lambda S: float(c.sediment_discharge_fixed_width(Q, S, b)) - Qs,
                   1e-8, 1.0, xtol=1e-16)
    s = _fixed(r, factor, b)
    with warnings.catch_warnings():
        warnings.simplefilter("error")             # every solve converges
        assert _to_steady(s, lambda: s.z_f) < 1e-7
    dx = r["X"][1] - r["X"][0]
    S = (s.z_t[:-1] - s.z_t[1:]) / dx
    assert np.allclose(S, S_law, rtol=1e-6, atol=0.0)
    # with an exchange, a steady channel is bankfull
    assert np.allclose(s.h, s.z_f - s.z_t, rtol=1e-8, atol=0.0)
    # the width is the one declared, to the last bit, and no channel came or went
    assert np.array_equal(s.b, np.full(s.b.size, b))
    assert s.last_births == 0 and s.last_erased == 0 and not s._closed.any()


@pytest.mark.parametrize("name, factor", [("gravel", 2.0), ("sand", 0.5)])
def test_steady_slope_is_that_of_the_channel_without_a_floodplain(name, factor):
    r = RIVERS[name]
    b = _width(r)
    s = _fixed(r, factor, b)
    nw = net(r, factor)
    nw.set_segment_field(0, "b_engineered", np.full(r["X"].size, b))
    fv = FiniteVolumeSolver(nw, r["c"])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        assert _to_steady(s, lambda: s.z_f) < 1e-7
        assert _to_steady(fv, lambda: np.asarray(nw.get_segment_field(0, "z"))) < 1e-7
    z = np.asarray(nw.get_segment_field(0, "z"))
    dx = r["X"][1] - r["X"][0]
    assert np.allclose((s.z_t[:-1] - s.z_t[1:]) / dx, (z[:-1] - z[1:]) / dx,
                       rtol=1e-6, atol=0.0)


def test_a_held_channel_is_not_erased_where_the_dynamic_model_erases_one():
    # narrower than twice its bank height: the dynamic model's narrowest channel
    r = RIVERS["gravel"]
    nw = net(r, 1.0)
    n = r["X"].size
    b = np.full(n, 4.0)
    nw.set_segment_field(0, "b_engineered", b)
    nw.set_segment_field(0, "thalweg", np.asarray(nw.get_segment_field(0, "z")) - 3.0)
    s = EvolvingChannelSolver(nw, r["c"], Xi=0.1, width="fixed", floodplain_relief=0.0)
    assert np.all(s.b <= 2.0 * (s.z_f - s.z_t))    # the condition under which one is erased
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s.evolve(1, 1.0 * YR)
    assert s.last_erased == 0 and not s._closed.any()
    assert np.array_equal(s.b, b)


def test_the_starting_flow_over_low_banks_is_normal_flow_in_the_whole_section():
    # banks 3 m high where the channel alone would flow 4.15 m deep: the flow is
    # over the floodplain, and the depth the solver starts from is the one whose
    # friction slope, in channel and floodplain together, is the slope of the bed
    r = RIVERS["gravel"]
    nw = net(r, 1.0)
    n = r["X"].size
    nw.set_segment_field(0, "b_engineered", np.full(n, 4.0))
    nw.set_segment_field(0, "thalweg", np.asarray(nw.get_segment_field(0, "z")) - 3.0)
    s = EvolvingChannelSolver(nw, r["c"], Xi=0.1, width="fixed", floodplain_relief=0.0)
    assert np.all(s.h > s.z_f - s.z_t)
    S_f = s._section(s.h, s.z_f - s.z_t, s.b)["S"]
    assert np.allclose(S_f, r["S0"], rtol=1e-9, atol=0.0)


def test_fixed_width_needs_its_width_and_takes_no_bank_coefficients():
    r = RIVERS["sand"]
    with pytest.raises(ValueError, match="b_engineered"):
        EvolvingChannelSolver(net(r), r["c"], Xi=0.1, width="fixed", floodplain_relief=0.0)
    nw = net(r)
    nw.set_segment_field(0, "b_engineered", np.full(r["X"].size, _width(r)))
    with pytest.raises(ValueError, match="no meaning"):
        EvolvingChannelSolver(nw, r["c"], Xi=0.1, k_w=k_w_for_widening_time(r, 0.07),
                              width="fixed", floodplain_relief=0.0)
    with pytest.raises(TypeError, match="k_w is required"):
        EvolvingChannelSolver(net(r), r["c"], Xi=0.1)
    with pytest.raises(ValueError, match='"dynamic" or "fixed"'):
        EvolvingChannelSolver(net(r), r["c"], Xi=0.1, width="held")


@pytest.mark.parametrize("S0, fast", [(0.005, False), (0.02, True)])
def test_supercritical_flow_is_told(S0, fast):
    # the closure's own channel on the gravel river: Froude number 0.68 at a bed
    # slope of 0.005 and 1.08 at 0.02. What is read is what the check computes:
    # the sign of the change of specific energy with depth, against the Froude
    # number of a rectangular channel in bank, and the warning that follows
    r = dict(RIVERS["gravel"])
    r["S0"] = S0
    b = _width(r)
    r["B"] = 5.0 * b
    s = _fixed(r, 0.8, b)
    froude = r["Q"] / (b * s.h) / np.sqrt(s.g * s.h)
    assert np.array_equal(s._supercritical(), froude > 1.0)
    assert bool(s._supercritical().all()) is fast
    with warnings.catch_warnings(record=True) as told:
        warnings.simplefilter("always")
        s.evolve(2, 1.0 * YR)
    said = [w for w in told if "supercritical" in str(w.message)]
    assert len(said) == (1 if fast else 0)             # once for a call, not per step
