"""
FluvTree's flow and its bed change at fixed width against D-Flow FM run with
its SOBEK-RE flow solver (``FlowSolver = implicit1d``), from stored results (a
golden test: D-Flow FM need not be installed).

The reference ``tests/golden/sobekre_reference.npz`` is collected by
``tests/golden/generate_sobekre_reference.py`` from
docs/analysis-sobek-implicit1d (REPORT.md there; version, patches and the
sha256 of every source are in the file). Of the outside models here this is
the one built most like FluvTree: a steady flow solved implicitly on the whole
reach, with a velocity-distribution coefficient in the divided section. It
differs in two ways that the tolerances hold: it solves the momentum equation
with the Boussinesq coefficient where FluvTree solves the energy equation
(overbank, 5.5 mm between the two continuous solutions), and its water level
wanders by about 1 mm from step to step (stored as ``band``). Its bed update
is D-Flow FM's own explicit step.

What each test reads is what the solve sets, at nodes that both models have
(nothing is interpolated):

- flow: the water surface of ``CompoundChannelFlow`` at nodes 500 m apart,
  the three cases of ``test_golden_flow.py``, at every node (this solver's
  outlet level is at base level, as FluvTree's is);
- bed change: the bed of ``FiniteVolumeSolver`` with ``GraduallyVariedFlow``
  in a rectangular channel that fills its valley, on the reference's own nodes
  (200 m apart), after 1, 5, 20 and 50 yr: at equilibrium, with the level at
  base level raised 3 m, and with the supply doubled.

Tolerances are proposals, each about 1.5 times the largest difference
measured (in parentheses); the bed rose by 0.30 to 2.72 m (raised level) and
by 1.36 to 7.96 m (doubled supply) where the largest differences are 0.0009 to
0.0352 m.
"""

import os
import warnings

import numpy as np
import pytest

from fluvtree.processes import build_network
from fluvtree.solvers import FiniteVolumeSolver
from fluvtree.hydraulics import GraduallyVariedFlow
from fluvtree.closures.sand import SandClosure
from test_golden_flow import CASES, _at, _water_surface

_REF = np.load(os.path.join(os.path.dirname(__file__), "golden", "sobekre_reference.npz"))
YR = 365.25 * 86400.0
Q, S0, X_BL, DX = 12000.0, 1.5e-4, 202e3, 200.0

# m; proposals (largest difference measured)
TOL_FLOW = {"normal_flow": 1e-3,            # (3.62e-04; the reference's own band 1.07e-03)
            "drawdown": 3e-3,               # (1.74e-03, at the outlet)
            "backwater_overbank": 8e-3}     # (5.48e-03, at x = 180.5 km)
TOL_BED = {"case0": (5e-4, 5e-4, 5e-4, 5e-4),       # (1e-4 at 50 yr)
           "caseA": (2e-3, 1e-2, 3e-2, 4.5e-2),     # (0.0009, 0.0058, 0.0215, 0.0293)
           "caseB": (5e-2, 6e-3, 1e-2, 1.5e-2)}     # (0.0352, 0.0033, 0.0054, 0.0084)


@pytest.mark.parametrize("case", CASES)
def test_divided_channel_water_surface_matches_stored_sobekre(case):
    x, w = _water_surface(case)
    ref = _at(x, _REF["flow__%s__x" % case], _REF["flow__%s__water" % case])
    np.testing.assert_allclose(w, ref, rtol=0, atol=TOL_FLOW[case])


def _bed(case, supply_factor=1.0, times=None):
    """FluvTree's bed on the reference's nodes at the reference's times (the
    first ``times`` of them, or all)."""
    b, level, supply = (float(_REF["bed__%s__%s" % (case, k)]) for k in ("b", "level", "supply"))
    closure = SandClosure(D=0.5e-3, n=0.035, tau_crit_bank=6.0, hydraulic_radius=True)
    assert closure.lambda_p == float(_REF["bed__%s__lambda_p" % case])
    x = np.arange(0.0, X_BL - 0.5 * DX, DX)
    rn = build_network([[]], [[]], x=[x], z=[S0 * (X_BL - x)], Q=[np.full(x.size, Q)],
                       B=[np.full(x.size, b)], x_bl=X_BL, z_bl=0.0,
                       Q_s_0=supply_factor * supply)
    rn.set_segment_field(0, "b_engineered", np.full(x.size, b))
    solver = FiniteVolumeSolver(rn, closure, hydraulics=GraduallyVariedFlow(water_level=level))
    # the same river: the reference's bed before its first step, in single precision
    start = _at(x, _REF["bed__%s__x" % case], _REF["bed__%s__bed0" % case])
    np.testing.assert_allclose(np.concatenate(solver._pull_z()), start, rtol=0, atol=1e-5)
    beds, t = [], 0.0
    with warnings.catch_warnings():
        warnings.simplefilter("error")                   # every solve converges
        for T in _REF["bed__times_yr"][:times]:
            while t < T * YR - 1e-6 * YR:
                dt = min(0.05 * YR, T * YR - t)
                solver.evolve(1, dt)
                t += dt
            beds.append(np.concatenate(solver._pull_z()).copy())
    return x, beds


@pytest.mark.parametrize("case", ["case0", "caseA", "caseB"])
def test_bed_at_fixed_width_matches_stored_sobekre_after_a_year(case):
    """Unit-like part of the next test (in the long tier: 1,000 steps to 50 yr):
    the bed after the first stored time, 1 yr (20 steps), against the same
    reference, at the same tolerance."""
    x, beds = _bed(case, times=1)
    assert float(_REF["bed__%s__year_s" % case]) == YR
    assert float(_REF["bed__times_yr"][0]) == 1.0
    ref = _at(x, _REF["bed__%s__x" % case], _REF["bed__%s__bed" % case][0])
    np.testing.assert_allclose(beds[0], ref, rtol=0, atol=TOL_BED[case][0],
                               err_msg="%s at 1 yr" % case)


@pytest.mark.long
@pytest.mark.parametrize("case", ["case0", "caseA", "caseB"])
def test_bed_at_fixed_width_matches_stored_sobekre(case):
    x, beds = _bed(case)
    assert float(_REF["bed__%s__year_s" % case]) == YR
    for k, z in enumerate(beds):
        ref = _at(x, _REF["bed__%s__x" % case], _REF["bed__%s__bed" % case][k])
        np.testing.assert_allclose(z, ref, rtol=0, atol=TOL_BED[case][k],
                                   err_msg="%s at %g yr" % (case, _REF["bed__times_yr"][k]))
