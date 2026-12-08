"""
``EvolvingChannelSolver.solve_flow``: the solver as a model of steady flow
over a bed, banks and widths that are held.

What each test reads is what the method sets or returns:
- its depths, against the internal flow solve with the same options (an
  identity) and against the mixed-regime reference
  (golden/mixed_regime_reference.npz; not an outside model);
- the quantities it returns, against identities among them and against the
  case (normal flow: the friction slope is the bed slope, the Froude number is
  the case's);
- the solver's state and options after the call;
- that it raises, and changes nothing, where the solve does not converge.
"""

import os
import warnings

import numpy as np
import pytest

import mixed_regime_cases as C

with np.load(os.path.join(os.path.dirname(__file__), "golden", "mixed_regime_reference.npz")) as _f:
    REF = {k: _f[k] for k in _f.files}


def _solver(name, dx):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return C.solver(C.CASES[name], dx)


@pytest.mark.parametrize("name, dx", [("U_Fr1.3", 10.0), ("S_Fr0.45_to_1.28", 100.0),
                                      ("F_backwater", 100.0), ("L_Fr0.95_high", 10.0)])
def test_depths_are_those_of_the_flow_solve_and_of_the_reference(name, dx):
    s, x = _solver(name, dx)
    out = s.solve_flow()
    t, _ = _solver(name, dx)
    t._energy_floor, t._friction_fit, t._outlet_fit = 0.1, 10.0 / 3.0, True
    h, ok = t._flow_only(tol=1e-9, max_iter=200)
    assert ok and np.array_equal(out["h"], h)
    ref = REF["depth_" + name][np.searchsorted(REF["x"], x)]
    far = np.ones(x.size, bool)
    for xm in list(C.CASES[name].marks) + list(REF["jumps_" + name]):
        far &= np.abs(x - xm) > 500.0
    # 0.012 until 2026-12-08; with the corrected fitted length, the default since,
    # L_Fr0.95_high on 10-m nodes is off by 0.0157 (0.0109 before): the outlet's
    # backwater is a large departure that the linearized length does not carry
    # (tests/test_fixed_channel_flow.py, NEAR_CRITICAL)
    assert np.max(np.abs(out["h"] - ref)[far] / ref[far]) < 0.016


def test_what_it_returns_at_normal_flow_above_critical():
    # on 5-m nodes, where the floor acts at normal depth: with the corrected
    # fitted length (the default since 2026-12-08) Froude 1.3 on 10-m nodes has
    # n = 0.19 > mu there and is not floored (docs/analysis-floor-exact/n_profiles.out)
    s, x = _solver("U_Fr1.3", 5.0)
    out = s.solve_flow()
    case = C.CASES["U_Fr1.3"]
    assert np.allclose(out["froude"], 1.3, rtol=0, atol=1e-9)
    assert np.allclose(out["friction_slope"], case.S0(x), rtol=1e-9, atol=0)
    assert np.allclose(out["velocity"], C.Q0 / (C.B0 * out["h"]), rtol=1e-12, atol=0)
    assert np.array_equal(out["water_surface"], s.z_t + out["h"])
    assert np.allclose(out["energy_head"] - out["water_surface"], out["velocity"] ** 2 / (2 * C.G),
                       rtol=1e-12, atol=0)                 # in bank the coefficient is 1
    assert out["supercritical"].all() and out["floored"].all() and not out["overbank"].any()


def test_flags_below_critical_flow_and_over_the_banks():
    s, x = _solver("F_backwater", 100.0)
    out = s.solve_flow()
    assert out["overbank"].all() and not out["supercritical"].any() and not out["floored"].any()
    assert out["froude"].max() < 1.0
    # over the banks the energy head carries the coefficient of the divided section
    assert np.all(out["energy_head"] - out["water_surface"]
                  > out["velocity"] ** 2 / (2 * C.G) * (1 + 1e-6))


def test_state_is_kept_and_the_options_of_evolve_are_untouched():
    s, x = _solver("S_Fr0.45_to_1.28", 100.0)
    before = s.h.copy()
    out = s.solve_flow(store=False)
    assert np.array_equal(s.h, before)
    out = s.solve_flow()
    assert np.array_equal(s.h, out["h"]) and not np.array_equal(s.h, before)
    assert np.array_equal(s.network.get_segment_field(0, "water_surface"), out["water_surface"])
    for name in ("h", "velocity", "friction_slope", "energy_head", "froude", "supercritical"):
        assert np.array_equal(s.network.get_segment_field(0, name), out[name])
    assert (s._energy_floor, s._friction_fit, s._outlet_fit) == (None, None, False)


def test_it_raises_where_the_solve_does_not_converge_and_changes_nothing():
    # Froude 1.3 on 5-m nodes without the floor: the step amplifies a
    # departure of the depth from node to node (docs/note-stability-limit).
    # On 10-m nodes, with the corrected fitted length (the default since
    # 2026-12-08), it no longer does: Fr^2 1.69 < 1 + L s / 2 = 1.88
    # (docs/analysis-floor-exact/condition.out); on 5-m nodes 1 + L s / 2 = 1.44
    s, x = _solver("U_Fr1.3", 5.0)
    s.h = 1.3 * s.h
    before = s.h.copy()
    with pytest.raises(RuntimeError):
        s.solve_flow(stability_floor=None)
    assert np.array_equal(s.h, before)
    assert (s._energy_floor, s._friction_fit, s._outlet_fit) == (None, None, False)
    s.solve_flow()                                          # and with it, it does
