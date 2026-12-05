"""
One source and sink of bed material, common to the solvers: the segment fields
``source`` (the whole valley floor), ``channel_source``, ``floodplain_source``
and ``source_channel_fraction``, set by the network's own methods and read by
the solvers before every step; the evolving channel takes them, and a process's
``uplift`` and ``source_sink``, inside its step (docs/analysis-common-source/).

What each test reads is what the change acts on: the fields that the setters
write; the rise of the thalweg and of the floodplain where no water flows, so
that the sources alone move them; the stored bed material against what crossed
the boundaries and what the sources brought; what the sources add to the
Jacobian against what they add to the residuals; and, in the two solvers with
one store, the bed and the BDF2 history.
"""

import numpy as np
import pytest

from fluvtree.common.rates import elevation_rate
from fluvtree.processes import build_network

U = 1e-3 / 3.15e7                                # 1 mm/yr


def _y():
    """Two tributaries and a trunk, five nodes each."""
    xs = [np.linspace(0.0, 4000.0, 5), np.linspace(0.0, 4000.0, 5),
          np.linspace(5000.0, 9000.0, 5)]
    return build_network([[], [], [0, 1]], [[2], [2], []], x=xs,
                         z=[0.001 * (10000.0 - x) for x in xs],
                         Q=[np.full(5, 25.0), np.full(5, 25.0), np.full(5, 50.0)],
                         B=[np.full(5, 200.0)] * 3, S0=0.001, x_bl=10000.0, z_bl=0.0)


# --- the network's setters ---------------------------------------------------

def test_the_setters_write_the_fields_in_every_form():
    net = _y()
    net.set_source(U)
    assert all(np.array_equal(net.get_segment_field(s, "source"), np.full(5, U))
               for s in net.segment_ids)
    net.set_source([1.0, 2.0, np.arange(5.0)])           # one per segment
    assert np.array_equal(net.get_segment_field(1, "source"), np.full(5, 2.0))
    assert np.array_equal(net.get_segment_field(2, "source"), np.arange(5.0))
    net.set_source(lambda x: 1e-3 * x, seg=2)            # a function of x, one segment
    assert np.array_equal(net.get_segment_field(2, "source"),
                          1e-3 * np.linspace(5000.0, 9000.0, 5))
    assert np.array_equal(net.get_segment_field(0, "source"), np.full(5, 1.0))
    net.set_source(U, channel_fraction=0.25)
    assert np.array_equal(net.get_segment_field(0, "source_channel_fraction"),
                          np.full(5, 0.25))
    net.set_source(U, seg=0)                             # by width again on segment 0
    with pytest.raises(KeyError):
        net.get_segment_field(0, "source_channel_fraction")
    assert np.array_equal(net.get_segment_field(1, "source_channel_fraction"),
                          np.full(5, 0.25))
    net.set_channel_source(-U, seg=1)
    net.set_floodplain_source(2.0 * U)
    assert np.array_equal(net.get_segment_field(1, "channel_source"), np.full(5, -U))
    with pytest.raises(KeyError):
        net.get_segment_field(0, "channel_source")
    assert np.array_equal(net.get_segment_field(2, "floodplain_source"), np.full(5, 2.0 * U))
    # grains delivered at a volume rate, spread over an area, with porosity
    assert elevation_rate(0.6, 1000.0, 0.4) == 0.6 / (0.6 * 1000.0)
