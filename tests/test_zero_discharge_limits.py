"""
Terms of the evolving channel that are posed so that they hold where the
discharge falls to zero (docs/analysis-zero-discharge-limits/NOTES.md).

What each test reads is what the change acts on:
- the fitted friction weight psi of the reach below a node of a tributary
  whose discharge falls to zero, formed in rho = 1 / r from h / S of its two
  nodes: it tends to 1 and is 1 at no discharge, with no floating-point error;
- the part of the load above the banks (``top``) and the concentration of
  that layer (``lift``) at such a node, from the bank height as a part of the
  depth no greater than one: at no bank all of the load at every discharge,
  none above a bank, with no floating-point error.
"""

import warnings

import numpy as np
import pytest

from test_discharge_each_step import _confluence, _tributary_at, _channel, _quiet, YR

FS = (1e-6, 1e-9, 1e-12, 0.0)


@pytest.fixture(scope="module")
def taken_up():
    """For each f, a solver on one state of the confluence (one step of 20 yr
    with its discharge), tributary 1 at f of its own, the flow alone solved;
    the node j in the middle of tributary 1, and the depths."""
    # a flat floodplain: with the default relief (0.1 m) and the fitted weight
    # the step of 20 yr stalls (docs/analysis-relief-floor/NOTES.md, P4)
    s0 = _channel(_confluence(), friction_fit=10.0 / 3.0, floodplain_relief=0.0)
    _quiet(s0.evolve, 1, 20 * YR)
    out = {}
    for f in FS:
        net = _confluence()
        for seg in range(3):
            for name in ("z", "thalweg", "b", "h", "Q_of_h", "no_channel", "cut_without_channel"):
                try:
                    value = s0.network.get_segment_field(seg, name)
                except KeyError:
                    continue
                net.set_segment_field(seg, name, np.array(value).copy())
        _tributary_at(net, f)
        s = _channel(net, resume=True, friction_fit=10.0 / 3.0, floodplain_relief=0.0)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            h, _ = s._flow_only(tol=1e-13, max_iter=400)
        out[f] = (s, h)
    return out, s0._starts[1] + 5


def test_the_fitted_weight_tends_to_one_and_is_one_at_no_discharge(taken_up):
    runs, j = taken_up
    psi = {}
    for f, (s, h) in runs.items():
        with np.errstate(all="raise", under="ignore"):
            sec = s._section(h, s.z_f - s.z_t, s.b)
            fitted = s._fitted_weight(sec, h)
        assert all(np.all(np.isfinite(v)) for v in fitted)
        psi[f] = fitted[0][j]
    assert psi[0.0] == 1.0
    gaps = [1.0 - psi[f] for f in FS[:-1]]
    assert all(g > 0 for g in gaps) and gaps[0] > gaps[1] > gaps[2]
    assert gaps[-1] < 1e-7                           # measured 4e-9 at f = 1e-12


def test_the_load_above_the_banks_holds_its_limits_at_no_discharge(taken_up):
    runs, j = taken_up
    for f, (s, h) in runs.items():
        H = s.z_f - s.z_t
        for bank, part in ((0.0, 1.0), (0.3, 0.0)):  # no bank; a bank above the water
            H2 = H.copy()
            H2[j] = bank
            with np.errstate(all="raise", under="ignore"):
                sec = s._section(h, H2, s.b)
            assert sec["top"][j] == part and sec["lift"][j] == part
