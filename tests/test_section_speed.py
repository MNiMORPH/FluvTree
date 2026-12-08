"""
The section length's arithmetic made faster (``_section_fast``; docs/analysis-section-speed/NOTES.md)
is bit-identical to the reference it replaced (``_section_fast = False``, kept for this test).

What each test reads is what the faster code returns, against the same quantity from the reference:
- e, s, S of the section's secants (``_section_e_s``) and the fitted ratio X / h with its derivative
  (``_fit_ratio``) on the light Y's nodes at depths from a hundredth of the bank height to three times
  it, plain and scaled forms, with and without Debord's drag, a floodplain's relief and the hydraulic
  radius;
- there, the geometry without its derivatives (``_geometry_two(..., derivatives=False)``) against the
  same values from the geometry with them.
"""

import numpy as np
import pytest

import test_two_flow as T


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
