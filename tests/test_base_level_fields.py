"""
Base level is the network's: its position, its bed elevation and the water
surface there are fields of the outlet node, set by the network's own methods.
Each test reads the field that the method writes.
"""

import numpy as np
import pytest

from fluvtree.processes import build_network


def _net():
    x = np.linspace(0.0, 9000.0, 10)
    return build_network([[]], [[]], x=[x], z=[0.001 * (10000.0 - x)], Q=[np.full(10, 50.0)],
                         B=[np.full(10, 200.0)], S0=0.001, x_bl=10000.0, z_bl=0.0)


def test_base_level_moves_in_x_and_in_z():
    net = _net()
    out = net.outlet_node()
    assert (net.get_node_field(out, "x_bl"), net.get_node_field(out, "z_bl")) == (10000.0, 0.0)
    net.set_x_bl(10500.0)
    net.set_z_bl(-2.0)
    assert (net.get_node_field(out, "x_bl"), net.get_node_field(out, "z_bl")) == (10500.0, -2.0)


def test_the_water_surface_at_base_level_is_an_elevation_or_normal_flow():
    net = _net()
    out = net.outlet_node()
    with pytest.raises(KeyError):                      # not given until it is set
        net.get_node_field(out, "water_surface_bl")
    net.set_water_surface_bl(3.5)
    assert net.get_node_field(out, "water_surface_bl") == 3.5
    net.set_normal_flow_bl()
    assert net.get_node_field(out, "water_surface_bl") == "normal"
