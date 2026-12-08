"""
Gravel (GravelClosure, Wong and Parker) in the DiffusionSolver width modes.

A 20-km reach whose valley narrows downstream, fed the self-formed channel's load at
S = 2e-3 and started steeper than that. What each test reads:
- the sediment budget of every step, with the step's own time weights, against the
  supply and the flux through the outlet face;
- each face's regime (``face_state``) against the self-formed width b_thr and the valley
  width B: in "capped", self-formed upstream and wall-bound below the place where
  b_thr reaches B; in "valley", wall-bound everywhere;
- at steady state, each face's slope against the slope at which that face's own law
  (Wickert and Schildgen's fixed-width law on B, or the threshold-width law) passes
  the supply.
The last test is a known breakdown, made loud: in "valley", where the valley is wide
enough that the flow spread over it is below the threshold of motion, the solve leaves
the bed NaN; the solver now raises NonFiniteBedError and writes nothing
(docs/analysis-diffusion-decisions/NOTES.md, item 4; the physical fixes are proposals).
"""

import warnings

import numpy as np
import pytest
from scipy.optimize import brentq

from fluvtree.processes import build_network
from fluvtree.solvers.diffusion import DiffusionSolver, NonFiniteBedError
from fluvtree.closures.gravel import GravelClosure

G = GravelClosure(D=0.03)
Q, S = 100.0, 2e-3
X = np.arange(0.0, 20e3 + 1, 500.0)
X_BL = X[-1] + 500.0
B_THR = G.channel_width(Q, S)             # 35.6 m
QS0 = G.sediment_discharge(Q, S)
DT = 500 * 3.15576e7


def _run(mode, widest, steps, at_prediction=False):
    """``steps`` steps from the steeper start, or, ``at_prediction``, from the bed
    on which every face has the slope that ``_predicted`` gives it."""
    B = np.linspace(widest, 0.3, X.size) * B_THR
    rn = build_network([[]], [[]], x=[X.copy()], z=[1.5 * S * (X_BL - X)],
                       Q=[np.full(X.size, Q)], B=[B], x_bl=X_BL, z_bl=0.0, Q_s_0=QS0)
    sv = DiffusionSolver(rn, G, width_mode=mode)
    if at_prediction:
        # face k from node k to k + 1, the last from the last node to base level
        # (to rounding: at brentq's default xtol, 2e-12 on a slope of 2e-3, the
        # flux is off by 1e-9 of itself, the tolerance of the budget below)
        slope = _predicted(sv.face_state(), capped=mode == "capped", xtol=1e-18)[1]
        L = np.append(np.diff(X), X_BL - X[-1])
        rn.set_segment_field(0, "z", np.cumsum((slope * L)[::-1])[::-1])
    A = (1.0 - G.lambda_p) * sv._node_area
    outlet = sv._fd[sv._fu >= 0] < 0
    zm = zn = rn.get_segment_field(0, "z").copy()
    for _ in range(steps):
        sv.evolve(nt=1, dt=DT, tol=1e-8, max_iter=500)
        z1 = rn.get_segment_field(0, "z").copy()
        w = sv.step_weights
        export = float(np.sum(sv.face_state()["Q_s"][outlet]))
        stored = np.sum(A * (w["a"] * z1 - w["b"] * zn + w["c"] * zm))
        assert stored == pytest.approx(DT * (QS0 - export), abs=1e-9 * DT * QS0)
        zm, zn = zn, z1
    return sv, sv.face_state()


def _predicted(fs, capped, xtol=2e-12):
    """Regime and slope at which each face passes the supply, from the closure alone:
    self-formed at S (the supply is the self-formed load at S, and every face carries
    Q) wherever B exceeds b_thr at S, else wall-bound at the slope where Wickert and
    Schildgen's fixed-width law on B passes it."""
    wall = (fs["B_valley"] <= B_THR) if capped else np.ones(fs["Q"].size, bool)
    slope = np.full(fs["Q"].size, S)
    for i in np.nonzero(wall)[0]:
        slope[i] = brentq(lambda s: float(G.sediment_discharge_fixed_width(
            fs["Q"][i], s, fs["B_valley"][i])) - QS0, 1e-7, 1.0, xtol=xtol)
    return wall, slope


def test_capped_gravel_at_the_predicted_slopes_stays_there_and_switches_regime_at_the_walls():
    """Unit-like form of the next test (in the long tier, 40 steps from the
    steeper start): started on the slopes predicted face by face, two steps of
    the solver keep them, with the same regimes, to the same tolerance, the
    budget of each step closing as there."""
    sv, fs = _run("capped", 3.0, 2, at_prediction=True)
    wall, slope = _predicted(fs, capped=True)
    assert wall.any() and not wall.all()
    assert np.array_equal(fs["wall_bound"], wall)
    assert np.allclose(fs["S"], slope, rtol=1e-6)


def test_valley_gravel_at_the_predicted_slopes_is_wall_bound_and_stays_there():
    """Unit-like form of the valley test below (in the long tier), as above."""
    sv, fs = _run("valley", 1.0, 2, at_prediction=True)
    wall, slope = _predicted(fs, capped=False)
    assert np.all(fs["wall_bound"])
    assert np.allclose(fs["S"], slope, rtol=1e-6)
    assert np.all(np.diff(fs["S"]) < 0)


@pytest.mark.long
def test_capped_gravel_switches_regime_where_the_channel_meets_the_walls():
    sv, fs = _run("capped", 3.0, 40)
    wall, slope = _predicted(fs, capped=True)
    assert wall.any() and not wall.all()
    assert np.array_equal(fs["wall_bound"], wall)
    assert np.allclose(fs["S"], slope, rtol=1e-6)


@pytest.mark.long
def test_valley_gravel_is_wall_bound_and_carries_its_supply():
    sv, fs = _run("valley", 1.0, 40)
    wall, slope = _predicted(fs, capped=False)
    assert np.all(fs["wall_bound"])
    assert np.allclose(fs["S"], slope, rtol=1e-6)
    # narrower valley, deeper flow: the slope that passes the supply falls downstream
    assert np.all(np.diff(fs["S"]) < 0)


def test_valley_gravel_below_the_threshold_of_motion_raises_and_keeps_the_bed():
    # Picard does not converge (changes of 68 m) and the Newton retake's p_eff is 0/0
    # on faces with no transport: before the error, the bed became NaN with a warning.
    B = np.linspace(3.0, 0.3, X.size) * B_THR
    rn = build_network([[]], [[]], x=[X.copy()], z=[1.5 * S * (X_BL - X)],
                       Q=[np.full(X.size, Q)], B=[B], x_bl=X_BL, z_bl=0.0, Q_s_0=QS0)
    z0 = rn.get_segment_field(0, "z").copy()
    sv = DiffusionSolver(rn, G, width_mode="valley")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with pytest.raises(NonFiniteBedError, match="carried no sediment"):
            sv.evolve(nt=1, dt=DT, tol=1e-8, max_iter=500)
    assert np.array_equal(rn.get_segment_field(0, "z"), z0)
