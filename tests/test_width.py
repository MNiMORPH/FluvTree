"""
Selection of the channel width against the valley width (``fluvtree.width``).

What each test reads is what the selection sets: the channel width ``b`` it returns
and the wall-bound flag, against the valley width, the proposed width and the imposed
width it was given.
"""

import numpy as np
import pytest

from fluvtree.width import select_channel_width

B = np.array([100.0, 100.0, 100.0, 100.0])


def test_proposed_width_is_limited_to_the_valley_width():
    proposed = np.array([40.0, 99.0, 100.0, 250.0])
    b, wall_bound = select_channel_width(B, proposed)
    assert np.array_equal(b, [40.0, 99.0, 100.0, 100.0])
    assert np.array_equal(wall_bound, [False, False, True, True])


def test_no_proposal_fills_the_valley():
    b, wall_bound = select_channel_width(B)
    assert np.array_equal(b, B)
    assert wall_bound.all()


def test_imposed_width_takes_precedence_where_given():
    proposed = np.array([40.0, 250.0, 40.0, 250.0])
    imposed = np.array([np.nan, np.nan, 60.0, 60.0])
    b, wall_bound = select_channel_width(B, proposed, imposed)
    assert np.array_equal(b, [40.0, 100.0, 60.0, 60.0])
    assert np.array_equal(wall_bound, [False, True, False, False])


def test_imposed_width_without_a_proposal():
    imposed = np.array([np.nan, 30.0, np.nan, 100.0])
    b, wall_bound = select_channel_width(B, imposed=imposed)
    assert np.array_equal(b, [100.0, 30.0, 100.0, 100.0])
    assert np.array_equal(wall_bound, [True, False, True, True])


def test_imposed_width_wider_than_the_valley_is_refused():
    with pytest.raises(ValueError, match="exceeds the valley width"):
        select_channel_width(B, imposed=np.array([np.nan, 100.5, np.nan, np.nan]))


def test_unconfined_uses_the_proposed_width_unlimited():
    proposed = np.array([40.0, 99.0, 100.0, 250.0])
    b, wall_bound = select_channel_width(B, proposed, valley_confined=False)
    assert np.array_equal(b, proposed)
    assert not wall_bound.any()


def test_scalar_valley_width_broadcasts():
    b, wall_bound = select_channel_width(100.0, np.array([40.0, 250.0]))
    assert np.array_equal(b, [40.0, 100.0])
    assert np.array_equal(wall_bound, [False, True])
