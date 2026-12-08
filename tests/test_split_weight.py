"""
The friction weight of the split (``split_weight="fitted"`` with ``flow_parts="two"``; AW, 2026-12-07;
docs/analysis-split-weight/NOTES.md). Each part's friction term of a reach is split into a depth mode
(the discharge-weighted mean slope, the depth's weight) and a split mode (the part's departure from it,
psi(L / lambda) on the lower node), lambda the split's relaxation length.

What each test reads is where the mechanism acts:
- the split mode's decay from cell to cell below a step of the valley, on cells long against lambda: it
  alternates in sign with the weight 1/2 and decays without a change of sign with the split's weight;
- at psi_s = 1/2 the rows are the rows as built, to the bit;
- in bank the depths are the divided channel's (lambda = 0 there, psi_s = 1);
- the rows' Jacobian against central differences, through lambda (flow alone and the coupled system);
- the Beaver Y with the water level at base level 1 m up: the creek's last node keeps its floodplain's
  share of the discharge within [0, 1] (with the weight 1/2 it carries three times the creek's
  discharge, the channel's running upstream), and the creek's water surface follows the divided channel's.
"""

import os
import sys
import warnings

import numpy as np
import pytest

import mixed_regime_cases as C
import test_two_flow as T

from fluvtree.closures.gravel import GravelClosure
from fluvtree.processes import build_network
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

S0 = C.slope_for_froude(0.3)


def _step_reach(split, y=0.1, n=40, dx=100.0):
    """A uniform two-flow reach (the gravel section, banks 0.5 m), the valley 150 m wide above node 20 and
    300 m from there on, normal flow y over the banks in the 300-m valley."""
    x = np.arange(n) * dx
    zt = S0 * (x[-1] + dx - x)
    B = np.where(np.arange(n) < 20, 150.0, C.VALLEY)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = None
        for Q in (1.0, None):
            if Q is None:
                one = lambda v: np.array([float(v)])
                g = s._geometry_two(one(0.5 + y), one(0.5), one(C.B0), one(C.VALLEY))
                Q = float((g["K_c"][0] + g["K_f"][0]) * np.sqrt(S0))
            nw = build_network([[]], [[]], x=[x], z=[zt + 0.5], Q=[np.full(n, Q)], B=[B], x_bl=x[-1] + dx,
                               z_bl=0.5, Q_s_0=1.0)
            nw.set_segment_field(0, "b_engineered", np.full(n, C.B0))
            nw.set_segment_field(0, "thalweg", zt)
            s = EvolvingChannelSolver(nw, GravelClosure(D=C.D), Xi=0.1, width="fixed", floodplain_relief=0.0, g=C.G,
                                      water_level="normal", flow_parts="two")
    s.split_weight = split
    return s


def test_the_split_does_not_alternate_below_a_step_of_the_valley():
    d = {}
    for split in (None, "fitted"):
        s = _step_reach(split)
        o = s.solve_flow(stability_floor=None, friction_fit=None, store=False)
        phi = o["floodplain_share"]
        d[split] = phi[20:27] - phi[-1]
    # lambda 5.3 m against cells of 100 m: the weight 1/2 alternates (trapezoid ratio -0.81)
    ratio = d[None][1:] / d[None][:-1]
    assert np.all(ratio < -0.5)
    # with the split's weight it decays without a change of sign, by more than 100 per cell
    ratio = d["fitted"][1:4] / d["fitted"][:3]
    assert np.all((ratio > 0) & (ratio < 1e-2))


def test_at_one_half_the_rows_are_the_rows_as_built():
    net, s = T._beaver_y("two")
    n, k = s._n, np.arange(s._n)
    h = s.h * (1.0 + 0.05 * np.sin(k + 0.5))
    sig = s._sigma_dcm(h, s.z_f - s.z_t, s.b) * (1.0 + 0.1 * np.cos(k))
    G0 = s._energy_rows_two(s.z_t, s.z_f, h, sig, s.b)[0]
    s.split_weight = "fitted"
    pair = s._split_pair
    s._split_pair = lambda a, b, L: (np.full(np.shape(a), 0.5),) + pair(a, b, L)[1:]
    G1 = s._energy_rows_two(s.z_t, s.z_f, h, sig, s.b)[0]
    assert np.array_equal(G0, G1)
    s._split_pair = pair
    assert not np.array_equal(G0, s._energy_rows_two(s.z_t, s.z_f, h, sig, s.b)[0])


@pytest.mark.parametrize("name", ["L_Fr0.5_high", "L_Fr0.5_low"])
def test_in_bank_it_is_the_divided_channel(name):
    s, x = T._case(name, 200.0)
    a = s.solve_flow(stability_floor=None, friction_fit=None, store=False)
    s.flow_parts, s.split_weight = "two", "fitted"
    b = s.solve_flow(stability_floor=None, friction_fit=None, store=False)
    assert np.all(b["floodplain_share"] == 0.0)
    assert np.max(np.abs(b["h"] - a["h"])) < 1e-10


@pytest.mark.parametrize("fit", [None, 10.0 / 3.0])
@pytest.mark.parametrize("name, floodplain", [("F_banks_fall", "plain"), ("F_backwater", "rough_debord")])
def test_jacobian_against_differences(name, floodplain, fit):
    s, x = T._case(name, 500.0, floodplain)
    s.split_weight = "fitted"
    J, Jn = T._jacobian_pair(s, fit)
    assert np.max(np.abs(J - Jn)) < 1e-6 * np.max(np.abs(J))


def test_jacobian_against_differences_at_a_junction():
    net, s = T._beaver_y("two")
    s.split_weight = "fitted"
    J, Jn = T._jacobian_pair(s, 10.0 / 3.0)
    assert np.max(np.abs(J - Jn)) < 1e-6 * np.max(np.abs(J))


def test_coupled_jacobian_against_differences(monkeypatch):
    monkeypatch.setattr(EvolvingChannelSolver, "split_weight", "fitted")
    T.test_coupled_jacobian_against_differences(None)


def _beaver_raised(parts, split, rise=1.0):
    net, s = T._beaver_y(parts)
    s.split_weight = split
    net.set_water_surface_bl(float(s.z_t[s._out] + s.h[s._out] + rise))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return s, s.solve_flow(stability_floor=None, friction_fit=None, store=False)


def test_the_creek_keeps_its_split_at_the_junction():
    _, a = _beaver_raised("divided", None)
    _, b = _beaver_raised("two", None)
    _, c = _beaver_raised("two", "fitted")
    # node 9, the creek's last node, 0.23 to 0.47 m over its banks
    assert b["floodplain_share"][9] > 1.5                   # with the weight 1/2: the channel runs upstream
    assert 0.0 < c["floodplain_share"][9] < 1.0
    assert c["discharge_channel"][9] > 0.0
    # the creek's water surface (nodes 5-9) follows the divided channel's to 1 cm with the split's weight
    assert np.max(np.abs(c["water_surface"][5:10] - a["water_surface"][5:10])) < 0.01
    assert np.max(np.abs(b["water_surface"][5:10] - a["water_surface"][5:10])) > 0.05


def test_split_weight_is_checked():
    s, x = T._case("F_uniform_mild", 1000.0)
    s.flow_parts, s.split_weight = "two", "always"
    with pytest.raises(ValueError):
        s.solve_flow(stability_floor=None, store=False)
