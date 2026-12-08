"""
Whole runs of the dynamic-channel solver as it stands by default (no seed channel,
bed material divided by capacity, width as a relaxation, flat floodplain), on the
gravel test river with its supply doubled. Two kinds of check:

- a known comparison: where the model is built to meet the base model (full
  exchange, banks that respond at once), it must follow FiniteVolumeSolver given
  the same supply and the same steps;
- a filling river at a realistic bank speed, with what must hold in any such run
  (the budget of bed material, no bank below zero, no solve left unconverged, a
  filled channel erased and not formed again), and one number kept as a record
  of what the code gave on 2026-11-29 (marked as such: it is not a truth).
"""
import os
import sys
import warnings

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "docs",
                                "analysis-stage2-benchmark"))
from rivers import RIVERS, YR, x_bl, net, k_w_for_widening_time    # noqa: E402

from fluvtree.closures.gravel import GravelClosure           # noqa: E402
from fluvtree.processes import build_network                 # noqa: E402
from fluvtree.solvers import FiniteVolumeSolver              # noqa: E402
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver  # noqa: E402


def _valley_mean(s):
    return (s.b * s.z_t + (s._Bn - s.b) * s.z_f) / s._Bn


def _count_budget(solver):
    """Sum, over every part of every step from now on, of the part's length times
    (supply less outflow at its end); read it as ``budget[0]``."""
    budget = [0.0]
    finish = solver._finish_step

    def finished():
        finish()
        supplied, leaving = solver.boundary_fluxes()
        budget[0] += solver.last_substep_lengths[-1] * (supplied - leaving)
    solver._finish_step = finished
    return budget


def test_with_full_exchange_and_instant_banks_a_run_follows_the_base_model():
    """Xi = 1, banks of widening time 1e-6 yr, Wong and Parker's law; supply twice
    the initial load, the same number for both models (the network's Q_s_0); 20
    steps of 100 yr, the base model on backward Euler in the same parts.
    Expected: both hold that supply; every step is taken in one part; the budget
    of bed material closes over the run; and while the head rises by more than
    80 m, the valley-mean elevation stays within 0.35 m of the base model's bed
    and the floodplain within 0.2 m (0.283 m and 0.149 m when written)."""
    r = RIVERS["gravel"]
    rn, rb = net(r, 2.0), net(r, 2.0)
    s = EvolvingChannelSolver(rn, r["c"], Xi=1.0, k_w=k_w_for_widening_time(r, 1e-6), floodplain_relief=0.0)
    fv = FiniteVolumeSolver(rb, r["c"])
    assert s.sediment_partition == "capacity" and s._width_relaxed and not s.channel_blend
    supply = rn.graph.graph["Q_s_0"]
    assert s._supply.sum() == pytest.approx(supply, rel=1e-12)
    assert fv._head_supply(np.concatenate(fv.B))[fv._head].sum() == pytest.approx(supply, rel=1e-12)
    budget = _count_budget(s)
    m0, v0 = _valley_mean(s).copy(), s.stored_volume()
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        for _ in range(20):
            s.evolve(1, 100 * YR)
            assert s.last_substeps == 1
            for part in s.last_substep_lengths:
                fv._zold2 = None                                  # backward Euler
                fv.evolve(nt=1, dt=part, step_control=False)
    change = s.stored_volume() - v0
    assert change == pytest.approx(budget[0], rel=1e-9)
    zb = rb.get_segment_field(0, "z")
    m = _valley_mean(s)
    assert m[0] - m0[0] > 80.0
    assert np.max(np.abs(m - zb)) < 0.35
    assert np.max(np.abs(s.z_f - zb)) < 0.2


def _filling_river():
    """The filling case of docs/analysis-working-code: Xi = 0.01, banks of widening
    time 0.07 yr, the tapered law, supply twice the load of the solver's own
    initial channel."""
    r = RIVERS["gravel"]
    c = GravelClosure(D=0.03, transport_law="wong_parker_tapered")
    X = r["X"]

    def network(Qs):
        return build_network(
            [[]], [[]], x=[X.copy()], z=[r["S0"] * (x_bl(r) - X)],
            Q=[np.full(X.size, r["Q"])], B=[np.full(X.size, r["B"])],
            x_bl=x_bl(r), z_bl=0.0, water_surface_bl="normal", Q_s_0=Qs)
    k_w = k_w_for_widening_time(r, 0.07)
    first = EvolvingChannelSolver(network(1e-3), c, Xi=0.01, k_w=k_w, floodplain_relief=0.0)
    sec = first._section(first.h, first.z_f - first.z_t, first.b)
    Qs = 2.0 * float((sec["Qc"] + sec["Qf"])[0])
    return EvolvingChannelSolver(network(Qs), c, Xi=0.01, k_w=k_w, floodplain_relief=0.0), Qs


@pytest.mark.long
def test_a_filling_river_runs_on_through_the_loss_of_its_head_channel():
    """Twelve steps of a year. The doubled supply fills the head channel within
    weeks, and the filling moves down the reach. Expected: the head channel is
    erased in the first year and the next cell's in a later one, and those cells
    then have none (thalweg and floodplain at one level) to the end; no channel
    forms again; no bank is ever below zero; no solve is left unconverged; every
    year is taken in one part but those in which a channel is erased and the
    year after each; and the budget of bed material closes over the run, the
    erasures included."""
    s, Qs = _filling_river()
    assert s._supply.sum() == pytest.approx(Qs, rel=1e-12)
    budget = _count_budget(s)
    m0, v0 = _valley_mean(s).copy(), s.stored_volume()
    erased, formed, parts = [], [], []
    with warnings.catch_warnings():
        warnings.filterwarnings("error", message=".*did not converge.*")
        warnings.simplefilter("ignore", RuntimeWarning)           # NumPy's, in cells with no bank
        warnings.filterwarnings("error", message=".*did not converge.*")
        for _ in range(12):
            s.evolve(1, YR)
            erased.append(s.last_erased)
            formed.append(s.last_births)
            parts.append(s.last_substeps)
            assert np.all(s.z_f - s.z_t >= 0)
    assert erased[0] == 1 and sum(erased) == 2 and sum(formed) == 0
    assert s._closed[:2].all() and np.all(s.z_t[:2] == s.z_f[:2]) and not s._closed[2:].any()
    quiet = [p for k, p in enumerate(parts)
             if not erased[k] and not (k > 0 and erased[k - 1])]
    assert parts[0] > 1 and quiet == [1] * len(quiet) and len(quiet) == 8
    change = s.stored_volume() - v0
    assert change == pytest.approx(budget[0], rel=1e-7)
    # a record of what the code gave on 2026-12-03, to notice a change by: the
    # head's valley-mean elevation had risen 15.5551 m, with the standard step
    # and the law face (13.9720 m on 11-30, with the centered energy slope and
    # face sections; 12.0242 m on 11-29, with the width relaxation's bug of that
    # day, which held the second cell's channel open)
    assert _valley_mean(s)[0] - m0[0] == pytest.approx(15.5551, rel=0.01)


# ---------------------------------------------------------------------- #
# The sand-bed river, by the same recipe (AW, 2026-11-29)
# ---------------------------------------------------------------------- #

@pytest.mark.parametrize("factor, head_change", [(2.0, 25.24), (0.5, -11.86)])
def test_the_sand_river_with_full_exchange_and_instant_banks_follows_the_base_model(
        factor, head_change):
    """As for the gravel river: Xi = 1, banks of widening time 1e-6 yr, one supply
    for both models, 20 steps of 100 yr, the base model in the same parts.
    Expected: every step in one part; and the floodplain within 0.1 m of the base
    model's bed (0.075 m and 0.012 m when written) while the head moves by more
    than 10 m (the valley mean stands below the floodplain by the channel's own
    area over the valley's width, about 0.6 m here, from the start)."""
    r = RIVERS["sand"]
    rn, rb = net(r, factor), net(r, factor)
    s = EvolvingChannelSolver(rn, r["c"], Xi=1.0, k_w=k_w_for_widening_time(r, 1e-6), floodplain_relief=0.0)
    fv = FiniteVolumeSolver(rb, r["c"])
    assert s._supply.sum() == pytest.approx(rn.graph.graph["Q_s_0"], rel=1e-12)
    budget = _count_budget(s)
    f0, v0 = s.z_f.copy(), s.stored_volume()
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        for _ in range(20):
            s.evolve(1, 100 * YR)
            assert s.last_substeps == 1
            for part in s.last_substep_lengths:
                fv._zold2 = None
                fv.evolve(nt=1, dt=part, step_control=False)
    assert s.stored_volume() - v0 == pytest.approx(budget[0], rel=1e-6)
    zb = rb.get_segment_field(0, "z")
    assert abs(s.z_f[0] - f0[0]) > 10.0
    assert s.z_f[0] - f0[0] == pytest.approx(head_change, abs=0.5)
    assert np.max(np.abs(s.z_f - zb)) < 0.1


def _sand_river(factor):
    """The sand river at Xi = 0.1 with banks of widening time 0.07 yr, supply
    ``factor`` times the load of the solver's own initial channel."""
    r = RIVERS["sand"]
    X = r["X"]

    def network(Qs):
        return build_network(
            [[]], [[]], x=[X.copy()], z=[r["S0"] * (x_bl(r) - X)],
            Q=[np.full(X.size, r["Q"])], B=[np.full(X.size, r["B"])],
            x_bl=x_bl(r), z_bl=0.0, water_surface_bl="normal", Q_s_0=Qs)
    k_w = k_w_for_widening_time(r, 0.07)
    first = EvolvingChannelSolver(network(1e-3), r["c"], Xi=0.1, k_w=k_w, floodplain_relief=0.0)
    sec = first._section(first.h, first.z_f - first.z_t, first.b)
    Qs = factor * float((sec["Qc"] + sec["Qf"])[0])
    return EvolvingChannelSolver(network(Qs), r["c"], Xi=0.1, k_w=k_w, floodplain_relief=0.0)


@pytest.mark.long
def test_the_sand_river_takes_a_doubled_supply_a_step_at_a_time():
    """Forty steps of a year. Expected: every step in one part, with no warning;
    every cell keeps its channel; the budget of bed material closes; and (a
    record of 2026-11-29) the head's valley-mean elevation rises 5.3827 m."""
    s = _sand_river(2.0)
    budget = _count_budget(s)
    m0, v0 = _valley_mean(s).copy(), s.stored_volume()
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        for _ in range(40):
            s.evolve(1, YR)
            assert s.last_substeps == 1 and s.last_erased == 0 and s.last_births == 0
    assert not s._closed.any() and np.all(s.z_f - s.z_t > 0)
    assert s.stored_volume() - v0 == pytest.approx(budget[0], rel=1e-6)
    assert _valley_mean(s)[0] - m0[0] == pytest.approx(5.3827, rel=0.01)


@pytest.mark.long
def test_a_sand_channel_that_widens_to_its_valley_becomes_the_valley_floor():
    """Five times the supply, twelve steps of 5 yr: the head channel widens until
    it is as wide as its valley (AW, 2026-11-29: "it becomes the floodplain with
    no channel"). Expected: it is erased, and the run goes on; that cell is one
    surface; no channel is as wide as its valley at the end of any step; no solve
    is left unconverged; the budget of bed material closes."""
    s = _sand_river(5.0)
    budget = _count_budget(s)
    v0 = s.stored_volume()
    erased = 0
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)           # NumPy's, in cells with no bank
        warnings.filterwarnings("error", message=".*did not converge.*")
        for _ in range(12):
            s.evolve(1, 5 * YR)
            erased += s.last_erased
            open_ = ~s._closed
            assert np.all(s.b[open_] < 0.99 * s._Bn[open_])
            assert np.all(s.z_f - s.z_t >= 0)
    assert erased >= 1 and s._closed[0] and s.z_t[0] == s.z_f[0]
    assert s.stored_volume() - v0 == pytest.approx(budget[0], rel=1e-6)


def test_a_cell_with_no_channel_is_one_layer_whatever_width_it_carries_unit():
    """Unit-like form of the next test, which is in the long tier: the head cell
    of the filling river's initial state is made one with no channel by hand, as
    the solver erases one (thalweg and floodplain at their mean over the valley,
    the water surface kept), in place of the two years of filling that erase it
    there. The same residuals and the same tolerances."""
    s, _ = _filling_river()
    gone = np.arange(s._n) == 0
    mean, surface = _valley_mean(s), s.z_t + s.h
    s.z_t, s.z_f = np.where(gone, mean, s.z_t), np.where(gone, mean, s.z_f)
    s.h = np.where(gone, surface - mean, s.h)
    s._closed = gone.copy()
    s._closed_fixed = s._closed.copy()
    kept = s.b.copy()
    out = []
    for label in (5.0, kept[0], 0.98 * s._Bn[0]):
        b = kept.copy()
        b[0] = label
        s.b = b
        out.append(s._reduced(s.z_t, s.z_f, s.h, b.copy(), (s.z_t, s.z_f, b), 0.5 * YR, False)[0])
    assert np.max(np.abs(out[1])) > 1e-6                          # a residual worth comparing
    np.testing.assert_allclose(out[0], out[1], rtol=0, atol=1e-13)
    np.testing.assert_allclose(out[2], out[1], rtol=0, atol=1e-13)


@pytest.mark.long
def test_a_cell_with_no_channel_is_one_layer_whatever_width_it_carries():
    """AW, 2026-11-30: a channel that has filled and a channel that has grown to
    the width of its valley both leave one layer, "and either way, it should
    behave the same". The width that such a cell still carries is a label. Read:
    the residual of the whole system for a step of half a year from the filling
    river's state after two years (its head cell has no channel), with that
    cell's label set to 5 m, left as it is, and set to 0.98 of the valley's
    width. Expected: the same residual, to rounding, in every row."""
    s, _ = _filling_river()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        s.evolve(2, YR)
    assert s._closed[0] and not s._closed[1]
    s._closed_fixed = s._closed.copy()
    kept = s.b.copy()
    out = []
    for label in (5.0, kept[0], 0.98 * s._Bn[0]):
        b = kept.copy()
        b[0] = label
        s.b = b
        out.append(s._reduced(s.z_t, s.z_f, s.h, b.copy(), (s.z_t, s.z_f, b), 0.5 * YR, False)[0])
    assert np.max(np.abs(out[1])) > 1e-6                          # a residual worth comparing
    np.testing.assert_allclose(out[0], out[1], rtol=0, atol=1e-13)
    np.testing.assert_allclose(out[2], out[1], rtol=0, atol=1e-13)
