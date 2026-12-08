"""
Floodplain relief (``_floodplain_relief = s``, a private trial; AW, 2026-12-07:
"Attempt to return the floodplain relief option"; docs/analysis-floodplain-relief/
NOTES.md): the floodplain's ground spread evenly from the bank top to 2 s above
it (AW, 2026-12-08: "Ground above bank top makes sense"), each band flowing and
carrying load at its own depth.

What each test reads is where the mechanism acts:
- relief 0 against arrays stored from 4143c3c, before relief was returned: equal
  bit for bit;
- the floodplain's conveyance (``_flow``) and load (``_section``) against a direct
  mean over 100,000 bands, at depths from below the lowest band to above the
  highest; and the onset's power (K_f as the depth over the lowest band to the 8/3);
- the three-cell face (rule "law") against the cells, in a uniform reach where
  every cell is the same: face loads equal cell loads;
- the Jacobian of the system with the face against central differences;
- the start: widening equals narrowing, and the section's friction slope is the
  bed's (dynamic width); the friction slope is the bed's (held width);
- the scaled hydraulics against the plain ones, and the face depth of each;
- the two flows: their rows' Jacobian against differences, and normal flow over
  the banks split by conveyance;
- a run with relief takes its steps and conserves bed material.
"""
import os
import sys
import warnings

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "docs", "analysis-stage2-benchmark"))
sys.path.insert(0, os.path.join(HERE, "..", "docs", "analysis-floodplain-relief"))
from rivers import RIVERS, YR, net, k_w_for_widening_time    # noqa: E402

import mixed_regime_cases as M                               # noqa: E402
import relief_cases as R                                     # noqa: E402
from fluvtree.closures.gravel import GravelClosure           # noqa: E402
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver  # noqa: E402


def _gravel(relief, **kw):
    r = RIVERS["gravel"]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return EvolvingChannelSolver(net(r, 2.0), GravelClosure(D=0.03, transport_law="wong_parker_tapered"),
                                     Xi=0.01, k_w=k_w_for_widening_time(r, 0.07),
                                     floodplain_relief=relief, relief_floor=False, **kw)


def _sand(relief):
    r = RIVERS["sand"]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return EvolvingChannelSolver(net(r, 2.0), r["c"], Xi=0.1, k_w=k_w_for_widening_time(r, 0.07),
                                     floodplain_relief=relief, relief_floor=False)


def test_relief_zero_starts_and_solves_the_flow_bit_identical_to_4143c3c():
    """Unit-like part of the next test (in the long tier, whose two years of
    evolution take 7 parts in the first): the start of the gravel river and the
    solves of the flow on F_backwater, against the same stored arrays, bit for
    bit."""
    ref = np.load(os.path.join(HERE, "golden", "relief_zero_4143c3c.npz"))
    exact = np.load(os.path.join(HERE, "golden", "relief_zero_exact_length.npz"))
    s = _gravel(0.0)
    for k in ("z_f", "z_t", "b", "h"):
        np.testing.assert_array_equal(getattr(s, k), ref["start_" + k])
    for length in ("depth", "exact"):
        for fp in ("plain", "rough_debord"):
            s, x = M.solver(M.CASES["F_backwater"], 1000.0, fp)
            s._fit_length = length
            np.testing.assert_array_equal(s.solve_flow(store=False)["h"],
                                          (ref if length == "depth" else exact)["flow_F_backwater_" + fp])
        s, x = M.solver(M.CASES["F_backwater"], 1000.0, "plain")
        s.flow_parts, s._fit_length = "two", length
        now = (np.load(os.path.join(HERE, "golden", "two_F_backwater_split_weight.npz"))["two_F_backwater"]
               if length == "depth" else exact["two_F_backwater"])
        np.testing.assert_array_equal(s.solve_flow(stability_floor=None, store=False)["h"], now)


@pytest.mark.long
def test_relief_zero_is_bit_identical_to_4143c3c():
    """The arrays of tests/golden/relief_zero_4143c3c.npz were written by
    docs/analysis-floodplain-relief/make_golden.py from a checkout of 4143c3c:
    the gravel river's start and two steps of a year, and solve_flow on
    F_backwater (divided, plain and rough with Debord; two flows)."""
    ref = np.load(os.path.join(HERE, "golden", "relief_zero_4143c3c.npz"))
    s = _gravel(0.0)
    for k in ("z_f", "z_t", "b", "h"):
        np.testing.assert_array_equal(getattr(s, k), ref["start_" + k])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s.evolve(nt=2, dt=YR)
    for k in ("z_f", "z_t", "b", "h"):
        np.testing.assert_array_equal(getattr(s, k), ref["gravel2yr_" + k])
    # The solves with a fitted weight (solve_flow's default 10/3) are taken with
    # the fitted length of 4143c3c, h / (kappa S) (``_fit_length = "depth"``), and
    # with the corrected length, the default since 2026-12-08, against
    # golden/relief_zero_exact_length.npz (written on this branch by
    # docs/analysis-floor-exact/golden_relief.py; the move, at node 18 of 20:
    # 1.007e-03 m plain, 7.181e-04 m rough with Debord, 9.838e-04 m two flows).
    exact = np.load(os.path.join(HERE, "golden", "relief_zero_exact_length.npz"))
    for length in ("depth", "exact"):
        for fp in ("plain", "rough_debord"):
            s, x = M.solver(M.CASES["F_backwater"], 1000.0, fp)
            s._fit_length = length
            np.testing.assert_array_equal(s.solve_flow(store=False)["h"],
                                          (ref if length == "depth" else exact)["flow_F_backwater_" + fp])
        # two flows with the fitted weight: since the depth-weight build's decision 4
        # (2026-12-07, docs/analysis-depth-weight/BUILD.md) a fitted weight carries
        # the split's weight and the floodplain's mirrored weight is gone, which
        # moved this solve from ref["two_F_backwater"] by up to 2.236e-02 m (the
        # last node). Its reference since then: golden/two_F_backwater_split_weight.npz
        # (written by that build at its step 5, from the split's weight's rows).
        s, x = M.solver(M.CASES["F_backwater"], 1000.0, "plain")
        s.flow_parts, s._fit_length = "two", length
        now = (np.load(os.path.join(HERE, "golden", "two_F_backwater_split_weight.npz"))["two_F_backwater"]
               if length == "depth" else exact["two_F_backwater"])
        np.testing.assert_array_equal(s.solve_flow(stability_floor=None, store=False)["h"], now)


def test_conveyance_and_load_rise_from_the_lowest_band_as_a_direct_mean_over_the_bands():
    """Sand, relief 0.5 m over a bank top 5 m above the bed; the depth over the
    bank top from -0.1 m (every band dry) to +1.3 m. The direct mean: the bands
    evenly from the bank top to 1 m above it, each a wide flow at its own
    depth, the load at the section's floodplain slope; the wet ones by 100,000
    midpoints, the dry ones counted zero. Before 7fdaab1 the load
    by 16 points over the whole range missed it by 6 % at 1 cm over the lowest band."""
    s = _sand(0.5)
    rel, H, b, B, Q = 0.5, 5.0, 300.0, 20000.0, 12000.0
    over = np.concatenate([[-0.1, 0.0], np.geomspace(1e-3, 1.3, 40)])
    one = np.ones_like(over)
    h = H + over
    fl = s._flow(h, H * one, b * one, Q * one, B * one)
    sec = s._section(h, H * one, b * one, Q=Q * one, B=B * one)
    for j in range(over.size):
        # the wet bands alone, 100,000 midpoints, and the dry ones counted zero
        top = min(h[j], H + 2.0 * rel)
        f = max(top - H, 0.0) / (2.0 * rel)
        z = H + (top - H) * (np.arange(100000) + 0.5) / 100000
        d = h[j] - z
        K = s._Kfp * (B - b) * f * np.mean(d ** (5 / 3.0))
        q = s.closure._unit_sediment_discharge(d, np.full(d.size, sec["S_floodplain"][j]))
        Qf = s.intermittency * (B - b) * f * q.mean()
        if over[j] <= 0.0:
            assert fl[7][j] == 0.0 and sec["Qf"][j] == 0.0
        else:
            assert abs(fl[7][j] / K - 1.0) < 1e-6, (over[j], fl[7][j], K)
            assert abs(sec["Qf"][j] / Qf - 1.0) < 1e-6, (over[j], sec["Qf"][j], Qf)
    # the onset: K_f as the depth over the lowest band to the 8/3
    e = np.array([1e-4, 2e-4])
    K = s._flow(H + e, H * np.ones(2), b * np.ones(2), Q * np.ones(2), B * np.ones(2))[7]
    assert abs(K[1] / K[0] / 2.0 ** (8 / 3.0) - 1.0) < 1e-9


@pytest.mark.parametrize("relief", [0.1, 0.5])
def test_the_law_face_carries_the_cells_loads_in_a_uniform_reach(relief):
    """Sand, every cell the same (the start, uniform), the water raised 0.5 m:
    the loads at the faces between inner cells equal the cells' own, channel
    and floodplain, while the floodplain carries a part of the load."""
    s = _sand(relief)
    h, H = s.h + 0.5, s.z_f - s.z_t
    sec = s._section(h, H, s.b)
    sf, _ = s._faces(h, H, s.b, sec, s._face_slope(s.z_t, sec))
    i = s._inn[2:-2]
    assert np.all(sec["Qf"][i] > 1e-3 * sec["Qc"][i])
    for k in ("Qc", "Qf"):
        assert np.max(np.abs(sf[k][i] / sec[k][i] - 1.0)) < 1e-11, k


def test_the_jacobian_with_relief_matches_differences():
    """Sand, relief 0.5 m, the uneven state of test_three_cell_face.py (water from
    0.17 m under to 0.17 m over the bank top), a step of 0.25 yr: every block of
    the Jacobian against central differences, to 2e-3 of the block's largest
    entry (the bound of the flat floodplain's test)."""
    import test_three_cell_face as T
    s = _sand(0.5)
    T._uneven(s)
    n, dt = s._n, 0.25 * YR
    _, J = T._system(s, dt)
    old = (s.z_t.copy(), s.z_f.copy(), s.b.copy())
    u0 = np.concatenate([s.z_t, s.z_f, s.h])

    def F(u):
        return s._reduced(u[:n].copy(), u[n:2 * n].copy(), u[2 * n:].copy(), s.b.copy(), old, dt, False)[0]
    D = np.zeros_like(J)
    for k in range(3 * n):
        e = 1e-6 * (abs(u0[k]) if k >= 2 * n else 1.0)
        up, um = u0.copy(), u0.copy()
        up[k] += e
        um[k] -= e
        D[:, k] = (F(up) - F(um)) / (2.0 * e)
    for row in range(3):
        for col in range(3):
            blk = (slice(row * n, (row + 1) * n), slice(col * n, (col + 1) * n))
            scale = np.max(np.abs(J[blk]))
            if scale > 0:
                assert np.max(np.abs(J[blk] - D[blk])) < 2e-3 * scale, (row, col)


@pytest.mark.parametrize("relief", [0.1, 0.3])
def test_the_start_with_relief_is_at_the_width_laws_balance_in_normal_flow(relief):
    """Gravel, every node: widening equals narrowing (each times its
    coefficient) and the section's friction slope is the bed's, the slope the
    start is found at. Held width (F_uniform_mild, banks 0.5 m): the friction
    slope is the bed's. Before add49bc, at 0.1 m, the bank stress was 0.99 of
    its threshold: narrowing and no widening."""
    s = _gravel(relief)
    sec = s._section(s.h, s.z_f - s.z_t, s.b)
    W, N = s.k_w * sec["widening"], s.k_n * sec["narrowing"]
    assert np.all(W > 0)
    assert np.max(np.abs(W / N - 1.0)) < 1e-9
    z_d = np.where(s._down < 0, s.z_bl, s.z_f[np.maximum(s._down, 0)])
    S = (s.z_f - z_d) / s._Ldown
    assert np.max(np.abs(sec["S"] / S - 1.0)) < 1e-9
    case = M.CASES["F_uniform_mild"]
    h, x = R.solver(case, 1000.0, relief=relief)
    sec = h._section(h.h, h.z_f - h.z_t, h.b)
    assert np.max(np.abs(sec["S"] / case.S0(x) - 1.0)) < 1e-9


@pytest.mark.parametrize("interaction", [None, "debord"])
def test_scaled_and_plain_hydraulics_agree_with_relief(interaction):
    """Relief 0.2 m, a rough floodplain, depths from 0.2 m (the bank 0.6 m) to
    1.5 m: every quantity of the section in the two forms, and the depth at
    which each carries the discharge at a slope of 0.005."""
    s = _gravel(0.2, floodplain_interaction=interaction, floodplain_manning_n=0.06)
    h = np.linspace(0.2, 1.5, 300)
    one = np.ones_like(h)
    H, b, Q, B = 0.6 * one, 80 * one, 100 * one, 500 * one
    pl = s._hydraulics_plain(h, H, b, Q, B, None, True)
    sc = s._hydraulics_scaled(h, H, b, Q, B, None, True)
    for k in ("S", "S_c", "S_p", "head", "phi", "u", "R_f", "y"):
        np.testing.assert_allclose(sc[k], pl[k], rtol=1e-13, atol=1e-300, err_msg=k)
    s.hydraulics_form = "scaled"
    h_sc = s._face_depth(H, b, B, Q, 0.005 * one, h)
    s.hydraulics_form = "plain"
    h_pl = s._face_depth(H, b, B, Q, 0.005 * one, h)
    np.testing.assert_allclose(h_sc, h_pl, rtol=1e-13)


@pytest.mark.parametrize("fit", [None, 10.0 / 3.0])
@pytest.mark.parametrize("name, floodplain", [("F_banks_fall", "plain"), ("F_backwater", "rough_debord")])
def test_the_two_flow_rows_with_relief_match_differences(name, floodplain, fit):
    """Relief 0.2 m: the Jacobian of the two flows' rows in the depths and
    sigma against central differences (the state of test_two_flow.py)."""
    import test_two_flow as T
    s, x = R.solver(M.CASES[name], 500.0, floodplain, relief=0.2)
    J, Jn = T._jacobian_pair(s, fit)
    assert np.max(np.abs(J - Jn)) < 1e-6 * np.max(np.abs(J))


def test_two_flows_in_normal_flow_over_banks_with_relief_split_by_conveyance():
    """F_uniform_mild (banks 0.5 m), relief 0.2 m, rough floodplain with Debord:
    the floodplain's share is its share of the conveyance, the two parts have
    one friction slope, and the depths are the divided channel's."""
    s, x = R.solver(M.CASES["F_uniform_mild"], 200.0, "rough_debord", relief=0.2)
    a = s.solve_flow(stability_floor=None, friction_fit=10.0 / 3.0, store=False)
    s.flow_parts = "two"
    b = s.solve_flow(stability_floor=None, friction_fit=10.0 / 3.0, store=False)
    H = s.z_f - s.z_t
    W, y, A_c, R_c, K_c, A_f, R_f, K_f = s._flow(b["h"], H, s.b, s._Qn, s._Bn)
    assert np.all(b["floodplain_share"] > 0.01)
    assert np.max(np.abs(b["floodplain_share"] - K_f / (K_c + K_f))) < 1e-12
    assert np.max(np.abs(b["friction_slope_channel"] - b["friction_slope_floodplain"])) < 1e-15
    assert np.max(np.abs(b["h"] - a["h"])) < 1e-10


def test_a_run_with_relief_takes_its_steps_and_conserves_bed_material():
    """Gravel, relief 0.1 m, the supply doubled, five steps of a hundredth of a
    year through the default face: each step's change of the stored bed material
    is its budget, supply less outflow, to within the solver's tolerance over the
    valley's area (the bound of test_capacity_partition.py). Before 70a23fa the
    first step raised NotImplementedError."""
    s = _gravel(0.1)
    dt = 0.01 * YR
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for _ in range(5):
            before = s.stored_volume()
            s.evolve(nt=1, dt=dt)
            supplied, leaving = s.boundary_fluxes()
            if s.last_substeps == 1:
                assert abs(s.stored_volume() - before - dt * (supplied - leaving)) \
                    <= 1e-6 * (1 - s.lambda_p) * np.sum(s._Bn * s._Lcell)


def test_the_coupled_two_flow_jacobian_with_relief_matches_differences():
    """The Beaver Y with two flows (test_two_flow.py's coupled test), relief 0.3 m
    set on the state as handed over: the Jacobian of the whole system in the
    beds, depths and sigma against central differences, to 1e-5 of the largest
    entry (that test's bound). The coupled system differences the two flows'
    section terms itself, so what this reads with relief is the three-cell
    face's partials under the two flows (it fails with the face's partial in
    the depth or in the slope dropped); the exact derivatives of
    ``_geometry_two`` are read by the flow rows' test above."""
    import test_two_flow as T
    net, s = T._beaver_y("two")
    s._floodplain_relief = 0.3
    s._relief_floor = False                 # the relief alone (the floor: test_relief_floor.py)
    s._closed = (s.z_f - s.z_t) <= 0
    s._closed_fixed = s._closed.copy()
    n, dt = s._n, 3.15576e5
    k = np.arange(n)
    zt, zf, h = s.z_t.copy(), s.z_f.copy(), s.h * (1.0 + 0.03 * np.sin(k + 0.5))
    sig = s._sigma_dcm(h, zf - zt, s.b) * (1.0 + 0.05 * np.cos(k))
    old = (s.z_t, s.z_f, s.b)

    def residual(v):
        s._sig_now = v[3 * n:]
        return s._reduced(v[:n], v[n:2 * n], v[2 * n:3 * n], s.b.copy(), old, dt, False)[0]
    s._sig_now = sig
    _, _, J = s._reduced(zt, zf, h, s.b.copy(), old, dt, True)
    J = J.toarray()
    v = np.concatenate([zt, zf, h, sig])
    Jn = np.zeros_like(J)
    for c in range(4 * n):
        d = 1e-6 * max(abs(v[c]), 1e-3)
        vp, vm = v.copy(), v.copy()
        vp[c] += d
        vm[c] -= d
        Jn[:, c] = (residual(vp) - residual(vm)) / (2 * d)
    assert np.max(np.abs(J - Jn)) < 1e-5 * np.max(np.abs(Jn))
