"""
The warning for a self-formed channel that ends at a normal-depth outlet and is
shorter than one backwater length (normal depth over bed slope at the outlet).
Such a reach, with a fixed supply at its head, cycles instead of settling
(``docs/analysis-backwater-outlet-warning/NOTES.md``). The sand reach here has
a backwater length of 32.6 km.
"""
import os
import sys
import warnings

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from fluvtree.closures.sand import SandClosure                      # noqa: E402
from fluvtree.hydraulics import (                                   # noqa: E402
    GraduallyVariedFlow, CompoundChannelFlow, BackwaterWarning)
from fluvtree.processes import (                                    # noqa: E402
    SandBed, ShortReachNormalOutletWarning, build_network)
from fluvtree.solvers import FiniteVolumeSolver                     # noqa: E402

YR = 3.15e7
SAND = SandClosure(D=0.5e-3, n=0.035, tau_crit_bank=6.0)
S0, QW, B, DX = 1.5e-4, 300.0, 1500.0, 2500.0
WIDTH = float(SAND.channel_width(QW, S0))
DEPTH = float(SAND.flow_depth_fixed_width(QW, S0, WIDTH))
BACKWATER_LENGTH = DEPTH / S0


def reach(N, fixed_width=False):
    """A uniform reach of ``N`` cells of 2.5 km at its normal slope."""
    x = DX * np.arange(N)
    rn = build_network(
        [[]], [[]], [x], [S0 * (DX * N - x)], [np.full(N, QW)], [np.full(N, B)],
        x_bl=DX * N, z_bl=0.0,
        Q_s_0=float(SAND.sediment_discharge_fixed_width(QW, S0, WIDTH)))
    if fixed_width:
        rn.set_segment_field(0, "b_engineered", np.full(N, WIDTH))
    return rn


def step(rn, water_level="normal", flow=GraduallyVariedFlow, nt=1):
    solver = FiniteVolumeSolver(rn, SAND, hydraulics=flow(water_level))
    for _ in range(nt):
        solver.evolve(1, YR)
    return np.array(rn.get_segment_field(0, "z"))


def test_short_self_formed_reach_with_normal_outlet_warns():
    assert 8 * DX < BACKWATER_LENGTH
    with pytest.warns(ShortReachNormalOutletWarning) as record:
        step(reach(8))
    message = str(record[0].message)
    assert "20.0 km" in message and "%.1f km" % (BACKWATER_LENGTH / 1e3) in message
    for remedy in ("set_water_surface_bl", "b_engineered", "lengthen the reach"):
        assert remedy in message


def test_warning_is_issued_once_per_solver():
    with warnings.catch_warnings(record=True) as record:
        warnings.simplefilter("always")
        step(reach(8), nt=3)
    assert [w.category for w in record] == [ShortReachNormalOutletWarning]
    assert issubclass(ShortReachNormalOutletWarning, BackwaterWarning)


def test_reach_longer_than_one_backwater_length_does_not_warn():
    assert 14 * DX > BACKWATER_LENGTH > 13 * DX
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        step(reach(14))
    with pytest.warns(ShortReachNormalOutletWarning):       # one cell shorter
        step(reach(13))


def test_fixed_level_outlet_does_not_warn():
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        step(reach(8), water_level=DEPTH)


def test_fixed_width_reach_does_not_warn():
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        step(reach(8, fixed_width=True))
        step(reach(8), flow=CompoundChannelFlow)


def test_warning_does_not_change_the_bed():
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", ShortReachNormalOutletWarning)
        z = step(reach(8), nt=3)
    GraduallyVariedFlow.check_normal_outlet, kept = (
        lambda self, z, B: None, GraduallyVariedFlow.check_normal_outlet)
    try:
        z_unchecked = step(reach(8), nt=3)
    finally:
        GraduallyVariedFlow.check_normal_outlet = kept
    assert np.array_equal(z, z_unchecked)


def test_process_with_backwater_warns_through_the_same_check():
    process = SandBed(reach(8), D=0.5e-3, n=0.035, tau_crit_bank=6.0,
                      backwater=True, water_level="normal")
    with pytest.warns(ShortReachNormalOutletWarning):
        process.step(YR)


def test_network_length_is_the_longest_path_to_base_level():
    """Tributaries of 5 and 10 km into a trunk of 5 km: 15 km."""
    xa, xb, xt = (np.arange(5000.0, 10000.0, 1000.0), np.arange(0.0, 10000.0, 1000.0),
                  np.arange(10000.0, 15000.0, 1000.0))
    rn = build_network(
        [[], [], [0, 1]], [[2], [2], []], [xa, xb, xt],
        [S0 * (15000.0 - x) for x in (xa, xb, xt)],
        [np.full(5, 100.0), np.full(10, 200.0), np.full(5, QW)],
        [np.full(len(x), B) for x in (xa, xb, xt)],
        x_bl=15000.0, z_bl=0.0, Q_s_0=0.005)
    solver = FiniteVolumeSolver(rn, SAND, hydraulics=GraduallyVariedFlow("normal"))
    z = np.concatenate(solver._pull_z())
    length, backwater = solver.hydraulics.normal_outlet_lengths(
        z, solver._valley_width(z))
    assert length == 15000.0
    assert backwater == pytest.approx(BACKWATER_LENGTH, rel=1e-12)
