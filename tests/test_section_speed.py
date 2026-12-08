"""
The section length's arithmetic made faster (``_section_fast``; docs/analysis-section-speed/NOTES.md)
is bit-identical to the reference it replaced (``_section_fast = False``, kept for this test).

What each test reads is what the faster code returns, against the same quantity from the reference:
- e, s, S of the section's secants (``_section_e_s``) and the fitted ratio X / h with its derivative
  (``_fit_ratio``) on the light Y's nodes at depths from a hundredth of the bank height to three times
  it, plain and scaled forms, with and without Debord's drag.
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


@pytest.mark.parametrize("form", ["plain", "scaled"])
@pytest.mark.parametrize("interaction", [None, "debord"])
def test_the_secants_and_the_fitted_ratio_are_the_references(form, interaction):
    net, s = T._beaver_y("divided")
    s.hydraulics_form = form
    if interaction:
        s.floodplain_interaction = interaction
    Hp = np.maximum(s.z_f - s.z_t, 0.0)
    hh = Hp[None, :] * np.linspace(0.01, 3.0, 201)[:, None] + 1e-3
    args = (hh, Hp, s.b, s._Qn, s._Bn)
    fast, ref = _both(s, lambda: list(s._section_e_s(*args)) + list(s._fit_ratio(*args)))
    for a, b in zip(fast, ref):
        assert a.shape == b.shape and np.array_equal(a, b)
