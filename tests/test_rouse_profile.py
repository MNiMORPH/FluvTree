"""
Where a channel's load is in the water column.

The transport law gives the sediment discharge of a section and not its height above
the bed; the Rouse profile (``TransportClosure.load_above``) gives the part of it
that stands above a given height, and the concentration of that upper layer.
"""

import pytest
from scipy.integrate import quad

from fluvtree.closures.gravel import GravelClosure
from fluvtree.closures.sand import SandClosure

SAND = SandClosure(D=0.5e-3, n=0.035, tau_crit_bank=6.0)
H_SAND, S_SAND = 4.895, 1.5e-4          # the sand test river at its start


def _slope_for_rouse_number(c, P, h):
    return (c.settling_velocity() / (c.kappa * P)) ** 2 / (c.g * h)


@pytest.mark.parametrize("P", [0.05, 0.25, 1.0, 2.0, 4.0])
@pytest.mark.parametrize("eta", [0.2, 0.5, 0.84, 0.99])
def test_load_above_is_the_integral_of_the_rouse_profile(P, eta):
    a = SAND.rouse_reference_height
    S = _slope_for_rouse_number(SAND, P, H_SAND)
    assert SAND.rouse_number(H_SAND, S) == pytest.approx(P, rel=1e-12)
    profile = lambda e: ((1 - e) / e * a / (1 - a)) ** P
    expected = quad(profile, eta, 1)[0] / quad(profile, a, 1)[0]
    part, ratio = SAND.load_above(eta, H_SAND, S)
    assert part[0] == pytest.approx(expected, rel=1e-4)
    # the layer above eta holds 1 - eta of the water (uniform velocity)
    assert ratio[0] == pytest.approx(expected / (1 - eta), rel=1e-4)


def test_load_above_limits():
    for eta, part, ratio in ((0.0, 1.0, 1.0), (1.0, 0.0, 0.0), (1.3, 0.0, 0.0)):
        got = SAND.load_above(eta, H_SAND, S_SAND)
        assert got[0][0] == pytest.approx(part, abs=1e-12)
        assert got[1][0] == pytest.approx(ratio, abs=1e-12)
    # still water carries nothing aloft
    assert SAND.load_above(0.5, H_SAND, 0.0)[0][0] == 0.0
    # a well-mixed load (Rouse number towards zero) has the concentration of the
    # flow, but for the layer below the reference height, which holds water and
    # none of the load
    S = _slope_for_rouse_number(SAND, 1e-4, H_SAND)
    assert SAND.load_above(0.84, H_SAND, S)[1][0] == pytest.approx(
        1.0 / (1.0 - SAND.rouse_reference_height), abs=2e-3)


def test_the_test_rivers_carry_almost_nothing_above_their_banks():
    assert SAND.settling_velocity() == pytest.approx(0.0710, abs=5e-5)
    assert SAND.rouse_number(H_SAND, S_SAND) == pytest.approx(2.04, abs=5e-3)
    assert SAND.load_above(0.84, H_SAND, S_SAND)[0][0] < 2e-4
    gravel = GravelClosure(D=0.03)
    assert gravel.rouse_number(0.588, 0.005) > 10
    assert gravel.load_above(0.8, 0.588, 0.005)[0][0] < 1e-15
