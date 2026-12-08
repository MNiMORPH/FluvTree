"""
A held channel (``width="fixed"``) with one grain size that fills with bed
material stops the run with ``ChannelFilledError`` (AW, 2026-12-06: a known
limit of the held-width channel, to be said plainly;
docs/analysis-channel-filling-literature, docs/analysis-small-discharge).

Network: the gravel confluence of test_small_discharge.py, the width held at
the width law's balance at the start. Tributary 1 is cut to 1e-3 of its
discharge: the trunk keeps its width at half its discharge, its Shields
number falls to 0.79 of critical and its bed stops, while tributary 0 still
delivers its load.
"""

import warnings

import numpy as np
import pytest

import test_small_discharge as T
from fluvtree.closures.gravel import GravelClosure
from fluvtree.solvers.evolving_channel import ChannelFilledError, EvolvingChannelSolver

YR = 3.15576e7
GRAVEL = GravelClosure(D=0.03)


def _held():
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = EvolvingChannelSolver(T._network(), GRAVEL, Xi=0.1, k_w=4.880e-4)
        for si, seg in enumerate(s._segs):
            sl = slice(s._starts[si], s._starts[si] + s._lengths[si])
            s.network.set_segment_field(seg, "b_engineered", s.b[sl].copy())
        s = EvolvingChannelSolver(s.network, GRAVEL, Xi=0.1, width="fixed", floodplain_relief=0.0, resume=True)
        s.evolve(2, 20 * YR)
    return s


def test_a_held_channel_that_fills_stops_the_run_and_says_so():
    s = _held()
    T._set_trib(s.network, 1e-3)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with pytest.raises(ChannelFilledError) as stop:
            s.evolve(1, 20 * YR)
    # the state on the network is that of the moment it filled: the node the
    # error names has banks lower than 0.1 mm
    H = s.z_f - s.z_t
    j = int(np.argmin(H))
    assert H[j] < 1e-4
    assert "node %d " % j in str(stop.value)
    assert 'width="dynamic"' in str(stop.value) and "threshold of motion" in str(stop.value)
    assert s.last_substeps < 50                       # and not after thousands of parts


def test_a_held_channel_whose_bed_moves_runs_on():
    s = _held()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s.evolve(1, 20 * YR)
    assert np.all(s.z_f - s.z_t > 0.5)


def _failing(s):
    """Solver ``s`` with a solve that never converges and changes nothing."""
    def newton(dt, tol, max_iter):
        return s.z_t.copy(), s.z_f.copy(), s.h.copy(), s.b.copy(), False, 1.0
    s._newton = newton
    return s


def test_a_solve_that_fails_while_a_held_channel_fills_is_said_to_be_that():
    """Where no length of step converges and the forecast kept from the last
    part that converged has a held channel's banks gone before the step
    ends, the error is the known limit in its "filling" form, and names the
    node that fills first."""
    s = _failing(_held())
    H = s.z_f - s.z_t
    rate = np.zeros(s._n)
    rate[3] = H[3] / (5 * YR)                         # gone in 5 yr of a 20-yr step
    rate[7] = H[7] / (2 * YR)                         # gone in 2 yr: the first
    s._fill_rate = rate
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with pytest.raises(ChannelFilledError) as stop:
            s.evolve(1, 20 * YR)
    assert "is filling" in str(stop.value) and "node 7 " in str(stop.value)
    assert "gone in 2 yr" in str(stop.value)


def test_a_solve_that_fails_with_no_channel_filling_keeps_its_own_message():
    """The same failure with banks that last beyond the step (gone in 30 yr
    of a 20-yr step) is not called a filling channel: here the flow is given
    as supercritical, and the error is that one."""
    s = _failing(_held())
    s._fill_rate = (s.z_f - s.z_t) / (30 * YR)
    s._supercritical = lambda: np.ones(s._n, bool)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with pytest.raises(RuntimeError) as stop:
            s.evolve(1, 20 * YR)
    assert not isinstance(stop.value, ChannelFilledError)
    assert "supercritical" in str(stop.value)


def test_a_step_stops_at_its_limit_of_parts_and_says_how_far_it_came():
    """A solve that never converges and no channel filling: every part is
    accepted under-converged at the least length. With ``max_parts`` the step
    stops after that many parts (without it, 2**25 of them would be needed)."""
    from fluvtree.solvers.evolving_channel import StepStalledError
    s = _failing(_held())
    assert s.max_parts == 100                         # the default
    s.max_parts = 7
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with pytest.raises(StepStalledError) as stop:
            s.evolve(1, 20 * YR)
    assert s.last_substeps == 7
    assert "7 parts" in str(stop.value) and "max_parts" in str(stop.value)
