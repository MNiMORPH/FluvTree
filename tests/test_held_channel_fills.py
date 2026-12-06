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
        s = EvolvingChannelSolver(s.network, GRAVEL, Xi=0.1, width="fixed", resume=True)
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
