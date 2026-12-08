"""
The section length's arithmetic made faster (``_section_fast``; docs/analysis-section-speed/NOTES.md)
is bit-identical to the reference it replaced (``_section_fast = False``, kept for this test).

What each test reads is what the faster code returns, against the same quantity from the reference:
- e, s, S of the section's secants (``_section_e_s``) and the fitted ratio X / h with its derivative
  (``_fit_ratio``) on the light Y's nodes at depths from a hundredth of the bank height to three times
  it, plain and scaled forms, with and without Debord's drag, a floodplain's relief and the hydraulic
  radius;
- there, the geometry without its derivatives (``_geometry_two(..., derivatives=False)``) against the
  same values from the geometry with them;
- the initial channel (thalweg, floodplain, width, depth) of the gravel network of
  test_scaled_depth.py with the floor 0.1 and the fitted weight 10/3, plain and scaled, whose search
  over widths reads the width's rate alone and leaves the floor out (``_section(..., floor=False)``)
  (long tier); and, in the default tier, that initial channel with the floor and with none;
- the floor's table (its bounds, E and D at each, where n < mu, and the corners of n), whose corners
  are halved until a halving moves no bound: TWO_STEEP of test_fixed_channel_flow.py on 20 5-m nodes
  (both ends of a false control just over the banks) and F_banks_fall on 100-m nodes (no range of
  n < mu) and on 200 10-m nodes, plain and scaled;
- the floor's drop D and where it acts (``_floor_drop_from_above``), whose quadrature is taken at the
  nodes where it acts alone, on TWO_STEEP and F_banks_fall (200 10-m nodes; on 100-m nodes its
  floor does not act) at 41 depths from 0.3 to 2 times the starting depth, with the
  fitted length "section", "exact" and with no fitted weight (corners as a list, an array, none).
"""

import numpy as np
import pytest

import mixed_regime_cases as C
import test_fixed_channel_flow as F
import test_scaled_depth as SD
import test_two_flow as T
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver


def _both(s, f):
    out = {}
    for fast in (True, False):
        s._section_fast = fast
        out[fast] = [np.asarray(v, float) for v in f()]
    return out[True], out[False]


def _light_y(monkeypatch, form, interaction, relief, radius):
    net, s = T._beaver_y("divided")
    s.hydraulics_form = form
    if interaction:
        s.floodplain_interaction = interaction
    s._floodplain_relief = relief
    monkeypatch.setattr(s.closure, "hydraulic_radius", radius)     # (a closure shared among solvers)
    Hp = np.maximum(s.z_f - s.z_t, 0.0)
    hh = Hp[None, :] * np.linspace(0.01, 3.0, 201)[:, None] + 1e-3
    return s, (hh, Hp, s.b, s._Qn, s._Bn)


CONFIGS = [pytest.param(f, i, r, R, id="%s-%s-relief%g-%s" % (f, i, r, "R" if R else "h"))
           for f in ("plain", "scaled") for i in (None, "debord") for r in (0.0, 0.3) for R in (False, True)]


@pytest.mark.parametrize("form, interaction, relief, radius", CONFIGS)
def test_the_secants_and_the_fitted_ratio_are_the_references(monkeypatch, form, interaction, relief, radius):
    s, args = _light_y(monkeypatch, form, interaction, relief, radius)
    fast, ref = _both(s, lambda: list(s._section_e_s(*args)) + list(s._fit_ratio(*args)))
    for a, b in zip(fast, ref):
        assert a.shape == b.shape and np.array_equal(a, b)


@pytest.mark.parametrize("form, interaction, relief, radius", CONFIGS)
def test_the_geometry_without_derivatives_is_the_geometrys_values(monkeypatch, form, interaction, relief,
                                                                  radius):
    s, (hh, Hp, b, Q, B) = _light_y(monkeypatch, form, interaction, relief, radius)
    full = s._geometry_two(hh, Hp, b, B)
    part = s._geometry_two(hh, Hp, b, B, derivatives=False)
    assert sorted(part) == ["A_c", "K_c", "K_f", "y"]
    for k in part:
        assert np.array_equal(part[k], full[k])


def _initial(form, floor):
    s = EvolvingChannelSolver(SD._network(100.0, 25.0), SD.GRAVEL, Xi=0.1, k_w=4.880e-4,
                              junction="level", stability_floor=floor, friction_fit=10.0 / 3.0,
                              hydraulics_form=form)
    return s.z_t, s.z_f, s.b, s.h


@pytest.mark.long
@pytest.mark.parametrize("form", ["plain", "scaled"])
def test_the_initial_channel_is_the_references(monkeypatch, form):
    # (long: the reference builds the floor's table at each of some 260 trial widths, 9-12 s)
    out = {}
    for fast in (True, False):
        monkeypatch.setattr(EvolvingChannelSolver, "_section_fast", fast)
        out[fast] = _initial(form, 0.1)
    for a, b in zip(out[True], out[False]):
        assert np.array_equal(a, b)


def test_the_initial_channel_does_not_hang_on_the_floor():
    # the search reads the width's rate alone: with the floor 0.1 as with none
    for a, b in zip(_initial("plain", 0.1), _initial("plain", None)):
        assert np.array_equal(a, b)


@pytest.mark.parametrize("form", ["plain", "scaled"])
@pytest.mark.parametrize("case", ["two_steep", "F_banks_fall-100", "F_banks_fall-10"])
def test_the_floors_table_is_the_references(monkeypatch, form, case):
    if case == "two_steep":
        monkeypatch.setattr(C, "LENGTH", 100.0)             # (20 nodes, as test_floor_section_length)
        s, x = C.solver(F.TWO_STEEP, F.DX_TWO)
    elif case == "F_banks_fall-10":
        monkeypatch.setattr(C, "LENGTH", 2000.0)            # (200 nodes)
        s, x = C.solver(C.CASES["F_banks_fall"], 10.0)
    else:
        s, x = C.solver(C.CASES["F_banks_fall"], 100.0)
    s.hydraulics_form = form
    s._energy_floor, s._friction_fit = F.FLOOR, F.FIT
    Hp = np.maximum(s.z_f - s.z_t, 0.0)
    out = {}
    for fast in (True, False):
        s._section_fast, s._floor_key = fast, None
        t = s._floor_table(Hp, s.b, F.FLOOR)
        out[fast] = [t[k] for k in ("edges", "E", "D", "unstable")] + list(t["kink"])
    assert len(out[True]) == len(out[False]) >= 5         # (and at least one corner)
    for a, b in zip(out[True], out[False]):
        assert np.array_equal(a, b)


@pytest.mark.parametrize("form", ["plain", "scaled"])
@pytest.mark.parametrize("case", ["two_steep", "F_banks_fall"])
@pytest.mark.parametrize("length", ["section", "exact", "none"])
def test_the_floors_drop_is_the_references(monkeypatch, form, case, length):
    if case == "two_steep":
        monkeypatch.setattr(C, "LENGTH", 100.0)
        s, x = C.solver(F.TWO_STEEP, F.DX_TWO)
    else:
        monkeypatch.setattr(C, "LENGTH", 2000.0)            # (200 nodes)
        s, x = C.solver(C.CASES[case], 10.0)
    s.hydraulics_form = form
    s._energy_floor = F.FLOOR
    s._friction_fit = None if length == "none" else F.FIT
    if length != "none":
        s._fit_length = length
    Hp = np.maximum(s.z_f - s.z_t, 0.0)
    out, acts = {True: [], False: []}, 0
    for f in np.linspace(0.3, 2.0, 41):
        h = f * s.h
        E = s._floor_raw(h, Hp, s.b)[0]
        for fast in (True, False):
            s._section_fast = fast
            D, under = s._floor_drop_from_above(h, E, Hp, s.b, F.FLOOR)
            out[fast] += [D, under]
        acts += int(under.sum())
    assert acts > 0
    for a, b in zip(out[True], out[False]):
        assert np.array_equal(a, b)
