"""
Water-surface profiles of the compound-channel flow (``CompoundChannelFlow``, the
standard step method of ``GraduallyVariedFlow`` on a channel with a floodplain)
against three outside models, from stored results (a golden test: none of the
models need be installed).

The reference ``tests/golden/flow_reference.npz`` is collected by
``tests/golden/generate_flow_reference.py`` from results already in the
repository (docs/analysis-mascaret-check, docs/analysis-hecras-benchmark,
docs/analysis-delft-benchmark; versions and sha256 of every source in the file).
One sand river (a rectangular channel in the middle of a flat floodplain, valley
walls, Manning's n in both, 12,000 m3/s), three water levels at base level:
normal flow, a drawdown in bank (-1.5 m) and an overbank backwater (+3.0 m).

What each test reads is what the flow solve sets: the water surface
(``fields(z)["water_surface"]``, the thalweg plus the solved depth) at FluvTree's
nodes, against the outside model's water level at the same x (each model has a
section or node there; nothing is interpolated). FluvTree's nodes are 500 m
apart.

- HEC-RAS 6.6 solves the same equations (energy, standard step, divided
  channel) on the same sections: compared everywhere, and its difference from
  FluvTree must fall as the sections close up, at second order.
- MASCARET composes the section by the Debord formula and solves the momentum
  equation; it is compared with FluvTree's Debord option. It carries an offset
  of 3.3 mm at normal flow that HEC-RAS and D-Flow FM do not share (both agree
  with FluvTree there), taken to be MASCARET's own (its tabulated section).
- D-Flow FM 1D (divided channel, momentum) places its water-level boundary
  outside its last node, so it is compared upstream of x = 190 km only. Overbank
  it differs from FluvTree by 1.2 cm near x = 181 km, where the water first
  leaves the channel; HEC-RAS does not (0.3 mm). The cause is not known
  (docs/analysis-delft-benchmark/REPORT.md suggests the velocity-distribution
  coefficient, untested); the tolerance only holds that difference where it is.

Tolerances are proposals (docs/analysis-golden-tests/REPORT.md, with the
differences measured).
"""

import os
import warnings

import numpy as np
import pytest

from fluvtree.processes import build_network
from fluvtree.solvers import FiniteVolumeSolver
from fluvtree.hydraulics import CompoundChannelFlow
from fluvtree.closures.sand import SandClosure

_REF = np.load(os.path.join(os.path.dirname(__file__), "golden", "flow_reference.npz"))
G = {k.split("__")[1]: float(_REF[k]) for k in _REF.files if k.startswith("geometry__")}
CASES = ("normal_flow", "drawdown", "backwater_overbank")
DX = 500.0

# m; proposals, each above the largest difference measured (in parentheses)
TOL_HECRAS = {"normal_flow": 1e-4,          # (1.56e-05)
              "drawdown": 3e-3,             # (1.50e-03, at the outlet section)
              "backwater_overbank": 1e-3}   # (3.24e-04)
TOL_MASCARET = {"normal_flow": 5e-3,        # (3.32e-03)
                "drawdown": 1e-2,           # (7.86e-03, at x = 156.5 km)
                "backwater_overbank": 7e-3}  # (4.92e-03)
TOL_DFLOWFM = {"normal_flow": 1e-3,         # (4.37e-04)
               "drawdown": 2e-3,            # (8.07e-04)
               "backwater_overbank": 1.5e-2}  # (1.19e-02, at x = 181 km)
X_DFLOWFM = 190e3      # m; D-Flow FM's outlet boundary acts downstream of this


def _water_surface(case, dx=DX, floodplain_interaction=None):
    """FluvTree's water surface at nodes every ``dx`` from x = 0 to x_bl - dx."""
    x = np.arange(0.0, G["x_bl"] - 0.5 * dx, dx)
    closure = SandClosure(D=float(_REF["sand_D"]), n=G["n"], tau_crit_bank=6.0,
                          hydraulic_radius=True)
    rn = build_network(
        [[]], [[]], x=[x.copy()], z=[G["z_bl"] + G["S"] * (G["x_bl"] - x)],
        Q=[np.full(x.size, G["Q"])], B=[np.full(x.size, G["B"])], S0=G["S"],
        x_bl=G["x_bl"], z_bl=G["z_bl"], Q_s_0=1.0)
    rn.set_segment_field(0, "b_engineered", np.full(x.size, G["b"]))
    rn.set_segment_field(0, "bank_height", np.full(x.size, G["bank"]))
    hyd = CompoundChannelFlow(float(_REF["%s__level" % case]),
                              floodplain_interaction=floodplain_interaction)
    solver = FiniteVolumeSolver(rn, closure, hydraulics=hyd)
    z = np.concatenate(solver._pull_z())
    with warnings.catch_warnings():
        warnings.simplefilter("error")                   # the solve converges
        h, eq = hyd.solve(z, solver._valley_width(z))
    hyd.store(h, eq)
    return x, hyd.fields(z)["water_surface"]


def _at(x, x_ref, water_ref):
    """The reference at FluvTree's nodes: each node must be one of its sections."""
    i = np.searchsorted(x_ref, x)
    assert np.array_equal(x_ref[i], x)
    return water_ref[i]


def _hecras(case, spacing, x):
    return _at(x, _REF["%s__hecras%d__x" % (case, spacing)],
               _REF["%s__hecras%d__water" % (case, spacing)])


@pytest.mark.parametrize("case", CASES)
def test_divided_channel_water_surface_matches_stored_hecras(case):
    x, w = _water_surface(case)
    np.testing.assert_allclose(w, _hecras(case, 500, x), rtol=0, atol=TOL_HECRAS[case])


@pytest.mark.parametrize("case", ["drawdown", "backwater_overbank"])
def test_difference_from_hecras_falls_at_second_order_with_the_spacing(case):
    """At sections 2 km and 500 m apart (both models alike), the largest
    difference falls by more than 8 (measured: 17.4 and 16.3; 16 is second
    order). At normal flow the difference is rounding (1e-5 m) and has no order."""
    d = []
    for spacing in (2000, 500):
        x, w = _water_surface(case, dx=float(spacing))
        d.append(np.max(np.abs(w - _hecras(case, spacing, x))))
    assert d[0] / d[1] > 8.0


@pytest.mark.parametrize("case", CASES)
def test_debord_water_surface_matches_stored_mascaret(case):
    x, w = _water_surface(case, floodplain_interaction="debord")
    ref = _at(x, _REF["%s__mascaret__x" % case], _REF["%s__mascaret__water" % case])
    np.testing.assert_allclose(w, ref, rtol=0, atol=TOL_MASCARET[case])


@pytest.mark.parametrize("case", CASES)
def test_divided_channel_water_surface_matches_stored_dflowfm_above_its_outlet(case):
    x, w = _water_surface(case)
    ref = _at(x, _REF["%s__dflowfm__x" % case], _REF["%s__dflowfm__water" % case])
    keep = x <= X_DFLOWFM
    np.testing.assert_allclose(w[keep], ref[keep], rtol=0, atol=TOL_DFLOWFM[case])
