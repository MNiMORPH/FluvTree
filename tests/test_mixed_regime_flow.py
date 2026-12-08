"""
Flow through critical flow and on cells longer than the backwater length, in
the evolving-channel solver: two trial options, off by default.

- ``_energy_floor = mu``: the specific energy is continued below the
  depth at which the step's stability quantity falls to ``mu``
  (docs/note-stability-limit).
- ``_friction_fit = kappa``: the weight of the upper node's friction slope in
  the standard step is fitted to the reach's length over the backwater length,
  and the face's reach to its neighbors follows it.

What each test reads is what the option sets:
- the weight: the function itself, against the identity that defines it;
- the depths of a flow-only solve over a fixed bed, against a mixed-regime
  reference on 2-m nodes (tests/golden/mixed_regime_reference.npz; not an
  outside model), with the option and, to show that the test bites, without;
- whether Newton's iteration on the depths converges, and to one answer from
  two starting states;
- the Jacobian of the coupled system, against central differences of its
  residuals;
- the bed of a mobile-bed run: at fixed width against the finite-volume solver
  with normal flow, and with dynamic width against the self-formed solver.

Tolerances are about 1.3 times what was measured on 2026-12-03 with the fading
(10, 1) (docs/analysis-partial-inertia/README.md); the floor, which replaced
it on 2026-12-04, passes them unchanged.
"""

import os
import warnings

import numpy as np
import pytest

import fluvtree.solvers.evolving_channel as ec
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
from fluvtree.solvers.finite_volume import FiniteVolumeSolver
import mixed_regime_cases as C
from test_dynamic_against_base import RIVERS, YR, net, k_w_for_widening_time

with np.load(os.path.join(os.path.dirname(__file__), "golden", "mixed_regime_reference.npz")) as _f:
    REF = {k: _f[k] for k in _f.files}
FADE, FIT = 0.1, 10.0 / 3.0
BEDS = {"uniform": "U_Fr1.3", "break": "S_Fr0.45_to_1.28", "jump": "S_Fr1.28_to_0.45",
        "steepens": "S_Fr1.2_to_2"}


def _fixed_bed(bed, dx):
    """The solver on a fixed bed of the reference (a case of
    ``mixed_regime_cases.py``), nodes ``dx`` apart, at the local normal depth;
    the reference depths at its nodes; and the nodes more than 500 m from the
    break and from any jump."""
    name = BEDS[bed]
    s, x = C.solver(C.CASES[name], dx)
    ref = REF["depth_" + name][np.searchsorted(REF["x"], x)]
    far = np.ones(x.size, bool)
    for xm in list(C.CASES[name].marks) + list(REF["jumps_" + name]):
        far &= np.abs(x - xm) > 500.0
    return s, ref, far


def _depth_error(bed, dx, fade, fit):
    s, ref, far = _fixed_bed(bed, dx)
    s._energy_floor, s._friction_fit = fade, fit
    h, ok = s._flow_only(tol=1e-9, max_iter=200)
    return ok, np.abs(h - ref) / ref, far


def test_the_fitted_weight_makes_the_decay_over_a_reach_exact():
    # psi is a function of rho = 1 / r, regular at rho = 0 (r without bound)
    r = np.concatenate([np.logspace(-6, 2, 400), [0.00999, 0.01, 0.01001, 49.9, 50.0, 50.1]])
    psi, dpsi = ec._fitted_psi(1.0 / r)
    assert np.allclose((1.0 - r * (1.0 - psi)) / (1.0 + r * psi), np.exp(-r), rtol=0.0, atol=1e-12)
    assert abs(psi[0] - 0.5) < 1e-6 and abs(psi[399] - 1.0) < 0.011       # r = 1e-6, r = 100
    assert ec._fitted_psi(0.0)[0] == 1.0 and ec._fitted_psi(0.0)[1] == -1.0
    rho, dpsi = 1.0 / r[:-6], dpsi[:-6]      # not across the changes of form
    dr = 1e-4 * rho
    central = (ec._fitted_psi(rho + dr)[0] - ec._fitted_psi(rho - dr)[0]) / (2.0 * dr)
    assert np.allclose(dpsi[r[:-6] > 1e-3], central[r[:-6] > 1e-3], rtol=1e-5, atol=0.0)


@pytest.mark.parametrize("bed, tol_far, tol_all", [("break", 0.045, 0.16), ("jump", 0.006, 0.006)])
def test_depths_on_cells_fifty_backwater_lengths_long(bed, tol_far, tol_all):
    # 1,000-m nodes; the backwater length of the steep reach is 20 m
    ok, err, far = _depth_error(bed, 1000.0, FADE, FIT)
    assert ok and err[far].max() < tol_far and err.max() < tol_all
    # the test bites: under the mean of the two friction slopes the depth is
    # wrong by more than half of itself over kilometers
    ok, err, far = _depth_error(bed, 1000.0, FADE, None)
    assert err[far].max() > 0.5


def test_normal_flow_at_a_froude_number_above_one_is_held():
    for dx in (1000.0, 100.0):
        ok, err, far = _depth_error("uniform", dx, FADE, FIT)
        assert ok and err.max() < 1e-9


@pytest.mark.parametrize("bed", ["uniform", "steepens"])
def test_the_fading_lets_the_flow_solve_pass_critical_flow(bed):
    # 100-m nodes, from the normal depths and from 1.3 times them
    s, ref, far = _fixed_bed(bed, 100.0)
    start = s.h.copy()
    ends = {}
    for fade in (FADE, None):
        s._energy_floor = fade
        out = []
        for factor in (1.0, 1.3):
            s.h = factor * start
            out.append(s._flow_only(tol=1e-9, max_iter=200))
        ends[fade] = out
    (ha, oka), (hb, okb) = ends[FADE]
    assert oka and okb and np.max(np.abs(ha - hb)) < 1e-8
    # dE/dh > 0 at every node: the energy determines the depth
    H = s.z_f - s.z_t
    s._energy_floor = FADE
    rise = s._section(ha * (1 + 1e-6), H, s.b)["E"] - s._section(ha * (1 - 1e-6), H, s.b)["E"]
    assert np.all(rise > 0)
    # the test bites: without the fading the same solves do not all converge
    assert not (ends[None][0][1] and ends[None][1][1])


def _jacobian_miss(s):
    """Largest difference between the Jacobian of the coupled system and
    central differences of its residuals, relative to the largest entry."""
    n = s._n
    rng = np.random.default_rng(0)
    zt = s.z_t + 0.02 * rng.standard_normal(n)
    zf = zt + (s.z_f - s.z_t) * (1.0 + 0.02 * rng.standard_normal(n))
    h = s.h * (1.0 + 0.05 * rng.standard_normal(n))
    b, dt = s.b.copy(), 0.1 * YR

    def residual(x):
        a, c, hh = x[:n], x[n:2 * n], x[2 * n:]
        return s._system(a, c, hh, s._width(hh, c - a, b, b, dt), zt, zf, b, dt, False)[0]

    J = s._system(zt, zf, h, s._width(h, zf - zt, b, b, dt), zt, zf, b, dt, True)[2].toarray()
    x = np.concatenate([zt, zf, h])
    miss = 0.0
    for k in range(3 * n):
        dx = 1e-6 * h[k % n]
        xp, xm = x.copy(), x.copy()
        xp[k] += dx
        xm[k] -= dx
        miss = max(miss, np.max(np.abs((residual(xp) - residual(xm)) / (2.0 * dx) - J[:, k])))
    return miss / np.max(np.abs(J))


def test_jacobian_with_the_fitted_weight_on_26_nodes(monkeypatch):
    # unit-like form of the next test (101 nodes, in the long tier): the same
    # river on 26 nodes (4-km cells), the same tolerances; measured 3.7e-7, and
    # 1.4e-2 without the weight's derivative (21 nodes gave 1.5e-5, near the
    # tolerance; 11 nodes, 1.4e-4 without the derivative, under the bite's line).
    # On a flat floodplain: with the default relief, whose ground lies above the
    # bank top (2026-12-08), fewer of the scattered nodes are over their banks,
    # and the bite falls to 1.6e-4 (docs/analysis-relief-floor/NOTES.md, P9)
    r = dict(RIVERS["gravel"])
    r["X"] = np.linspace(0.0, 100e3, 26)
    s = EvolvingChannelSolver(net(r, 1.5), r["c"], Xi=0.1, k_w=k_w_for_widening_time(r, 0.07),
                              floodplain_relief=0.0)     # (the flat floodplain it was measured on)
    s._energy_floor, s._friction_fit = FADE, FIT
    assert _jacobian_miss(s) < 2e-5
    # the test bites: without the derivative of the weight the Jacobian is off.
    # Read under "exact" since "section" became the default (2026-12-08): at this
    # state 14 of 26 nodes are over their banks, under "section" 18 reaches have
    # psi = 1 (counted in round 4 of docs/analysis-bed-odd-even/NOTES.md), and the
    # weight's derivative moves the Jacobian by 3.7e-7 alone (under "exact" 1.4e-2;
    # in bank, depths 0.8 of these, 2.2e-7 under both;
    # docs/analysis-section-default/jacobian_26.out). The derivative under
    # "section" bites in test_bed_odd_even's coupled Jacobian (without it the miss
    # is 1.41 against its bound 5.0e-4)
    s._fit_length = "exact"
    fitted = ec._fitted_psi
    monkeypatch.setattr(ec, "_fitted_psi", lambda r: (fitted(r)[0], 0.0 * fitted(r)[1]))
    assert _jacobian_miss(s) > 2e-4


@pytest.mark.long
def test_jacobian_with_the_fitted_weight(monkeypatch):
    r = RIVERS["gravel"]
    s = EvolvingChannelSolver(net(r, 1.5), r["c"], Xi=0.1, k_w=k_w_for_widening_time(r, 0.07),
                              floodplain_relief=0.0)     # (the flat floodplain it was measured on)
    s._energy_floor, s._friction_fit = FADE, FIT
    assert _jacobian_miss(s) < 2e-5
    # the test bites: without the derivative of the weight the Jacobian is off
    fitted = ec._fitted_psi
    monkeypatch.setattr(ec, "_fitted_psi", lambda r: (fitted(r)[0], 0.0 * fitted(r)[1]))
    assert _jacobian_miss(s) > 2e-4


def test_incision_at_fixed_width_at_froude_1_37_follows_normal_flow():
    # bed slope 0.04 on 1,000-m cells: under the defaults this run stalls in
    # its first years (docs/analysis-partial-inertia/fixed_width_mobile_output.txt)
    r = dict(RIVERS["gravel"])
    r["S0"] = 0.04
    b = float(r["c"].channel_width(r["Q"], r["S0"]))
    r["B"] = 5.0 * b
    nw = net(r, 0.8)
    nw.set_segment_field(0, "b_engineered", np.full(r["X"].size, b))
    fv = FiniteVolumeSolver(nw, r["c"])
    z0 = np.asarray(nw.get_segment_field(0, "z")).copy()
    nw2 = net(r, 0.8)
    nw2.set_segment_field(0, "b_engineered", np.full(r["X"].size, b))
    s = EvolvingChannelSolver(nw2, r["c"], Xi=0.1, width="fixed", floodplain_relief=0.0)
    s._energy_floor, s._friction_fit = FADE, FIT
    zt0 = s.z_t.copy()
    parts = 0
    with warnings.catch_warnings():
        warnings.simplefilter("error")                 # no warning of supercritical flow
        for _ in range(10):
            s.evolve(1, YR)
            parts += s.last_substeps
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        fv.evolve(10, YR)
    cut = np.asarray(nw.get_segment_field(0, "z")) - z0
    assert parts == 10                                 # every step in one part
    assert cut[0] < -0.5                               # the head has incised
    assert np.max(np.abs((s.z_t - zt0) - cut)) < 0.05 * abs(cut[0])     # measured 0.036


def _gap_to_the_self_formed_solver(face_follows):
    """Largest difference of the valley floor from the self-formed solver after
    8 steps of 250 yr at twice the supply (gravel, Xi = 1, fast banks, 1-km
    cells: the case of test_evolving_channel.py's
    test_full_exchange_and_fast_widening_follow_the_self_formed_solver)."""
    import test_evolving_channel as T
    rn, rn1 = T._net(2.0), T._net(2.0)
    s = EvolvingChannelSolver(rn, T.GRAVEL, Xi=1.0, k_w=1.0, floodplain_relief=0.0)   # as the self-formed solver
    s._friction_fit, s._face_fit = FIT, face_follows
    fv = FiniteVolumeSolver(rn1, T.GRAVEL)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for _ in range(8):
            s.evolve(nt=1, dt=250 * T.YR)
            for part in s.last_substep_lengths:
                fv._zold2 = None
                fv.evolve(nt=1, dt=part, step_control=False)
    return np.max(np.abs(s.z_f - rn1.get_segment_field(0, "z")))


def test_the_face_follows_the_fitted_weight():
    # with the upper node's friction slope a node's depth is the normal depth
    # of the reach below it: its section is already the face's
    assert _gap_to_the_self_formed_solver(True) < 0.016          # measured 0.0121 m
    # the test bites: with the face reaching to both neighbors as under the
    # mean of two friction slopes, the bed is half a cell out of place
    assert _gap_to_the_self_formed_solver(False) > 0.5           # measured 0.9704 m
