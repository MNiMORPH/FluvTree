"""
The bed's odd-even pattern (docs/analysis-bed-odd-even/NOTES.md) and the trial that removes it,
``_fit_length = "section"``: the fitted friction weight's length from the energy row's own section,
X = (10/3) S max(e, 0) / s, e = dE/dh and s = -dS/dh of the divided section.

What each test reads is where the mechanism acts:
- the odd-even bed mode of one backward-Euler step on a uniform reach in bank: its amplification
  against the linear model of DERIVATION.md (G = 1 / (1 + sigma dt));
- the length: in bank the same as "exact" (e = 1 - Fr**2 there); over the banks the identity
  X s / ((10/3) S) = max(e, 0) with e taken from the solver's own energy (``_hydraulics_plain``), and
  the fitted weight psi = 1 where e <= 0;
- the derivative of the length's ratio, and the coupled Jacobian of evolve with it, against
  differences;
- the light Y's one 0.1-yr step from the solver's start (long tier): its bed change over Beaver Creek
  does not alternate node to node.
"""

import os
import sys
import warnings

import numpy as np
import pytest

import test_two_flow as T

from fluvtree.solvers.evolving_channel import _fitted_psi

YR = 3.15576e7
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "docs", "analysis-bed-odd-even"))
try:
    import reach as R
finally:
    sys.path.pop(0)


def _creek(n=5):
    """Beaver Creek's section on a uniform reach (bankfull: H = h = 0.4274 m, b = 15.04 m, B = 500 m)."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        net, s = R.build(n=n, fit=10.0 / 3.0)
    j = n // 2
    return s, float((s.z_f - s.z_t)[j]), float(s.b[j]), float(s._Qn[j]), float(s._Bn[j])


def _at(s, ys, H, b, Q, B):
    k = np.size(ys)
    return H + np.asarray(ys, float), np.full(k, H), np.full(k, b), np.full(k, Q), np.full(k, B)


def _sections_e_and_s(s, h, Hp, b, Q, B, d=1e-6):
    """e = dE/dh and s = -dS/dh of the divided section from the solver's own energy (the velocity
    head of ``_hydraulics_plain``), by central differences."""
    def ES(hh):
        r = s._hydraulics_plain(hh, Hp, b, Q, B, None, True)
        return hh + r["head"], r["S"]
    Ep, Sp = ES(h + d)
    Em, Sm = ES(h - d)
    return (Ep - Em) / (2 * d), -(Sp - Sm) / (2 * d), ES(h)[1]


# ---------------------------------------------------------------------------------------------------
# The odd-even bed mode on a uniform reach in bank: the linear model


@pytest.mark.parametrize("fit", [None, 10.0 / 3.0])
def test_odd_even_bed_mode_in_bank_decays_as_the_linear_model_says(fit):
    # banks 0.3 m over the water: the flow stays in bank; G of the thalweg's odd-even part against
    # G = 1 / (1 + sigma dt), sigma = 20 q / (h (1 - lambda) L [2 (1 - Fr^2) + L s (2 psi - 1)])
    # (diag_d_uniform.py, 30 nodes: 0.1957 against 0.2056 at dt = 0.01 yr, no fit). Size: 10 nodes,
    # the perturbation on 2-7 and G read on 3-6, the fewest that keep the head and the outlet two
    # nodes off the read and still fit a + b j + c (-1)^j (measured G 0.1901 at 10, 12 and 16 nodes,
    # 0.1920 at 30); one step of 0.01 yr, where G is far from both 0 and 1.
    N, P, M, dt = 10, np.arange(2, 8), np.arange(3, 7), 0.01 * YR
    out = []
    for amp in (0.0, 1e-3):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            net, s = R.build(n=N, extra=0.3, fit=fit)
            p = np.zeros(N)
            p[P] = amp * (-1.0) ** P
            s.z_t, s.z_f = s.z_t + p, s.z_f + p
            before = s.z_t.copy()
            s.evolve(1, dt)
        out.append((before, s.z_t.copy()))
    G = R.oe_amp(out[1][1] - out[0][1], M) / R.oe_amp(out[1][0] - out[0][0], M)
    sec = s._section(s.h, s.z_f - s.z_t, s.b)
    j = N // 2
    h, S, b, Q, L = s.h[j], sec["S"][j], s.b[j], s._Qn[j], s._Ldown[j]
    q = (sec["Qc"][j] + sec["Qf"][j]) / b
    Fr2 = (Q / (b * h)) ** 2 / (s.g * h)
    Ls = L * (10.0 / 3.0) * S / h
    psi = 0.5 if fit is None else float(_fitted_psi(1.0 / (fit * L * S / h))[0])
    sigma = 20.0 * q / (h * (1.0 - s.lambda_p) * L * (2.0 * (1.0 - Fr2) + Ls * (2.0 * psi - 1.0)))
    model = 1.0 / (1.0 + sigma * dt)
    assert 0.0 < G < 1.0
    assert abs(G - model) < 0.1 * model


# ---------------------------------------------------------------------------------------------------
# The length "section"


def test_default_length_is_section():
    # the default since 2026-12-08 (AW: "It sounds like 'section' is the more physical answer.
    # Switch to using it."); "exact" before
    s, *_ = _creek()
    assert s._fit_length == "section" and s._fit_section()


def test_section_length_is_exact_in_bank():
    s, H, b, Q, B = _creek()
    args = _at(s, [-0.3, -0.1, -0.02, -0.001], H, b, Q, B)
    f_exact = s._fit_ratio(*args)[0]
    s._fit_length = "section"
    f_section = s._fit_ratio(*args)[0]
    assert np.max(np.abs(f_section - f_exact)) < 1e-6 * np.max(f_exact)


def test_section_length_in_the_scaled_form_is_the_plain_forms():
    # the scaled section's conveyances give the same e and s: X / h to the round-off of its secants
    # over a millionth of the depth (measured 3.3e-11 at most, here from 0.3 m under to 1 m over the
    # bank top); before 2026-12-08 the scaled form was refused
    s, H, b, Q, B = _creek()
    args = _at(s, [-0.3, -0.05, -0.001, 0.0005, 0.003, 0.01, 0.02, 0.05, 0.2, 1.0], H, b, Q, B)
    s._fit_length = "section"
    f_plain = s._fit_ratio(*args)[0]
    s.hydraulics_form = "scaled"
    f_scaled = s._fit_ratio(*args)[0]
    assert np.max(np.abs(f_scaled - f_plain)) < 1e-9 and np.ptp(f_plain) > 0.5


def test_section_length_is_the_energy_rows_own_decay_length_over_the_banks():
    # the identity X s / ((10/3) S) = max(e, 0), e and s of the solver's own energy and friction
    # slope; e falls below zero at 1 cm over the banks (the false control), where X = 0
    s, H, b, Q, B = _creek()
    ys = np.array([0.003, 0.01, 0.02, 0.05, 0.2])
    h, Hp, bb, QQ, BB = _at(s, ys, H, b, Q, B)
    s._fit_length = "section"
    X = h * s._fit_ratio(h, Hp, bb, QQ, BB)[0]
    e, sl, S = _sections_e_and_s(s, h, Hp, bb, QQ, BB)
    assert np.allclose(X * sl / ((10.0 / 3.0) * S), np.maximum(e, 0.0), rtol=1e-4, atol=1e-6)
    assert e[1] < 0.0 and X[1] == 0.0
    s._fit_length = "exact"
    assert s._fit_ratio(h, Hp, bb, QQ, BB)[0][1] > 0.8      # the channel's Froude number


def test_fitted_weight_is_one_where_the_section_is_at_its_false_control():
    s, H, b, Q, B = _creek()
    n = s._n
    h = np.full(n, H + 0.01)
    Hp = np.full(n, H)
    psi = {}
    for length in ("exact", "section"):
        s._fit_length = length
        sec = s._section(h, Hp, s.b)
        psi[length] = s._fitted_weight(sec, h)[0][:-1]
    assert np.all(psi["section"] == 1.0)
    assert np.all(psi["exact"] < 0.9)


@pytest.mark.parametrize("y", [-0.05, 0.004, 0.03, 0.1])
def test_section_ratio_derivative_against_differences(y):
    s, H, b, Q, B = _creek()
    s._fit_length = "section"
    args = _at(s, [y], H, b, Q, B)
    f, df = s._fit_ratio(*args)
    d = 1e-4
    hp, hm = args[0] + d, args[0] - d
    dn = (s._fit_ratio(hp, *args[1:])[0] - s._fit_ratio(hm, *args[1:])[0]) / (2 * d)
    assert abs(df[0] - dn[0]) < 1e-3 * max(abs(dn[0]), 1e-3)


@pytest.mark.parametrize("rise", [None, 0.3])
def test_coupled_jacobian_with_the_section_length_against_differences(rise):
    # (the light Y, 15 nodes: the smallest case at hand with a head, a junction and, at +0.3 m, nodes
    # over their banks, the states where the length departs from "exact"; 0.5 s)
    net, s = T._beaver_y("divided")
    s._friction_fit, s._fit_length = 10.0 / 3.0, "section"
    if rise is not None:
        net.set_water_surface_bl(float(s.z_t[s._out] + s.h[s._out] + rise))
    s._closed = (s.z_f - s.z_t) <= 0
    s._closed_fixed = s._closed.copy()
    n, dt = s._n, 3.15576e5
    k = np.arange(n)
    # off the bank top and off e = 0 (kinks that central differences straddle)
    zt, zf, h = s.z_t.copy(), s.z_f.copy(), s.h * (1.0 + 0.03 * np.sin(k + 0.5))
    old = (s.z_t, s.z_f, s.b)

    def residual(v):
        return s._reduced(v[:n], v[n:2 * n], v[2 * n:], s.b.copy(), old, dt, False)[0]
    _, _, J = s._reduced(zt, zf, h, s.b.copy(), old, dt, True)
    J = J.toarray()
    v = np.concatenate([zt, zf, h])
    Jn = np.zeros_like(J)
    for c in range(3 * n):
        d = 1e-6 * max(abs(v[c]), 1e-3)
        vp, vm = v.copy(), v.copy()
        vp[c] += d
        vm[c] -= d
        Jn[:, c] = (residual(vp) - residual(vm)) / (2 * d)
    assert np.max(np.abs(J - Jn)) < 1e-4 * np.max(np.abs(Jn))


def test_section_length_with_two_flows_is_the_exact_length():
    # two flows' rows are taken at sigma held, and the divided section's e is not their decay: there
    # "section" is "exact" in every place the divided length enters, to the bit (before 2026-12-08 it
    # was refused; a default must not raise). The light Y with the creek 1, 3 and 10 cm over its banks
    # and 0.1 m under: both branches of the exact length and the false control of the section's
    net, s = T._beaver_y("two")
    s._friction_fit = 10.0 / 3.0
    Hp = np.maximum(s.z_f - s.z_t, 0.0)
    out = {}
    for y in (-0.1, 0.01, 0.03, 0.1):
        h = Hp + y
        for length in ("exact", "section"):
            s._fit_length = length
            out[length, y] = s._fit_ratio(h, Hp, s.b, s._Qn, s._Bn)
    for y in (-0.1, 0.01, 0.03, 0.1):
        assert all(np.array_equal(a, c) for a, c in zip(out["exact", y], out["section", y]))
    with pytest.raises(ValueError):                  # the divided section's own length is not taken
        s._fit_ratio_section(Hp + 0.01, Hp, s.b, s._Qn, s._Bn)


# ---------------------------------------------------------------------------------------------------
# The light Y's one step (where AW's main session saw the pattern; docs/analysis-bed-odd-even/y_split2.py)


def _alternations(d):
    """Interior sign changes of the successive differences of d, each difference larger than 1 mm."""
    df = np.diff(d)
    return int(np.sum((df[:-1] * df[1:] < 0) & (np.abs(df[:-1]) > 1e-3) & (np.abs(df[1:]) > 1e-3)))


@pytest.mark.long
def test_light_y_one_step_bed_does_not_alternate_with_the_section_length():
    # with "exact": dz_t 5-9 = 0.2362 -0.0556 0.2413 -0.0577 0.3836 (3 alternations); with
    # "section": -0.0107 -0.0044 0.1517 0.3525 0.3365 (diag: proto_fit_length_output.txt)
    net, s = T._beaver_y("divided")
    s._friction_fit, s._fit_length = 10.0 / 3.0, "section"
    z0 = s.z_t.copy()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s.evolve(1, 0.1 * YR)
    d = (s.z_t - z0)[5:10]
    assert _alternations(d) <= 1
    assert abs(R.oe_amp(s.z_t - z0, np.arange(5, 10))) < 0.02


def test_light_y_bed_in_short_steps_does_not_alternate_with_the_default_length():
    # the light Y's creek over 0.1 yr in 20 steps (step-converged within a few mm), the divided
    # channel with the fitted weight at its default length ("section"): dz_t at nodes 5-9 =
    # -0.0117 -0.0053 0.0347 0.3629 0.3727, no alternation; with "exact" 0.0332 0.1040 0.2287
    # 0.1536 0.3716, 2 (main session, 2026-12-08). 20 steps: the fewest at which "section" has none
    # (10 steps: 1); the creek's five nodes: the head, three interior nodes and the one above the junction
    net, s = T._beaver_y("divided")
    s._friction_fit = 10.0 / 3.0
    z0 = s.z_t.copy()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s.evolve(20, 0.005 * YR)
    assert _alternations((s.z_t - z0)[5:10]) == 0


# ---------------------------------------------------------------------------------------------------
# Round 3: the march cut at the bank top (``_cut_at_bank_top``, private, off)


def test_cut_at_bank_top_is_off_by_default():
    s, *_ = _creek()
    assert s._cut_at_bank_top is False


def test_bank_top_crossing_is_the_linear_crossing_of_the_band():
    # read where the mechanism acts: the forecast against y = h - H interpolated by hand
    s, H, b, Q, B = _creek()
    n = s._n
    s._closed_fixed = np.zeros(n, bool)
    e = s._bank_top_band
    H0 = np.full(n, H)
    s.h = H0 + np.array([-0.010, 0.020, -0.002, 0.004, 0.0])        # y at the part's start
    y1 = np.array([0.006, -0.030, -0.001, 0.010, 0.0004])           # and at its end
    zt, zf = s.z_t.copy(), s.z_t + H0
    h1 = H0 + y1
    step = 100.0
    t = s._bank_top_crossing(H0, zt, zf, h1, step)
    y0 = s.h - H0
    up = (e - y0[0]) / (y1[0] - y0[0])                               # node 0 rises through +e
    down = (y0[1] + e) / (y0[1] - y1[1])                             # node 1 falls through -e
    assert t == pytest.approx(min(up, down) * step, rel=1e-12)
    s._closed_fixed[:2] = True                                       # no channel: not asked
    assert s._bank_top_crossing(H0, zt, zf, h1, step) == np.inf      # nodes 2-4 stay in the band


@pytest.mark.parametrize("cut", [False, True])
def test_with_the_cut_no_accepted_part_carries_water_across_a_bank_top(cut):
    # the lone bankfull fill, water level 0.3 m over the outlet's normal surface, one step: with
    # the cut every converged solve whose own forecast crossing comes before 0.95 of it is taken
    # again, so none is accepted; without it such parts are accepted. Size: 3 nodes (head, one
    # interior node, outlet: the outlet's backwater carries the water over the banks in the first
    # part) and 0.005 yr (4 cuts with it, 1 early part without; 0.2 s and 1.9 s; 5 nodes and
    # 0.02 yr took 3.6 s)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        net, s = R.build(n=3, rise=0.3, fit=10.0 / 3.0)
    s._fit_length = "section"
    s._cut_at_bank_top = cut
    s.max_parts = None
    early = []
    inner = s._newton

    def logged(dt, tol, max_iter):
        H0 = s.z_f - s.z_t
        out = inner(dt, tol, max_iter)
        if out[4]:
            early.append(s._bank_top_crossing(H0, *out[:3], dt) < 0.95 * dt and dt > 0.005 * YR * 2.0 ** -20)
        return out
    s._newton = logged
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s.evolve(1, 0.005 * YR)
    # every converged solve whose water crosses early was taken again (with the cut), or accepted
    # as it is (without it)
    if cut:
        assert s.last_bank_cuts > 0 and sum(early) == s.last_bank_cuts
    else:
        assert s.last_bank_cuts == 0 and any(early)


# ---------------------------------------------------------------------------------------------------
# Round 4: the two-flow rows' own weights (``_modal_rows``, private, off). Size: the light Y's own
# state (15 nodes, no solve): the weights are a function of a state, read where they are formed.


def _two_state(over):
    net, s = T._beaver_y("two")
    s._friction_fit, s.depth_weight = 10.0 / 3.0, "modal"
    H = s.z_f - s.z_t
    h = np.maximum(H, 0.0) + over
    return s, h, s._sigma_dcm(h, H, s.b), H


def test_modal_rows_is_off_by_default():
    s, *_ = _two_state(0.0)
    assert s._modal_rows is False


def test_modal_rows_channel_row_is_the_modal_weights_in_bank():
    # in bank the channel row's weights are the build's (lam_c = lam_h there); the floodplain row,
    # dry, loses the projector's coupling to the channel slope
    s, h, sig, H = _two_state(-0.01)
    built = s._modal_weights(h, sig, H, s.b)[2]
    s._modal_rows = True
    rows = s._modal_weights(h, sig, H, s.b)[2]
    assert np.allclose(rows[:, 0, :], built[:, 0, :], rtol=1e-9, atol=1e-12)


def test_modal_rows_channel_weight_follows_the_channel_rows_own_decay_over_the_banks():
    # 2 cm over the banks at the divided split: dl_c/dh at sigma held is 0.014 (it falls below zero
    # at the split of the one-step run's end state, diag_two_modes.py), so the channel row's own
    # decay length is short and its weight near 1; the build's projector leaves it near 0.5.
    # Identity: psi_c is _split_pair of lam_c = max(dl_c/dh, 0) / (-dS_c/dh) formed by hand.
    s, h, sig, H = _two_state(0.02)
    p = s._parts_two(h, sig, np.maximum(H, 0.0), s.b, s._Qn, s._Bn)
    lam_c = np.maximum(p["dlc_dh"], 0.0) / (-p["dSc_dh"])
    i, L = s._inn, s._Ldown
    dn = s._down[i]
    creek = [list(i).index(k) for k in (5, 6, 7, 8)]
    by_hand = s._split_pair(lam_c[i], lam_c[dn], L[i])[0]
    built = s._modal_weights(h, sig, H, s.b)[2]
    s._modal_rows = True
    rows = s._modal_weights(h, sig, H, s.b)[2]
    assert np.allclose(rows[:, 0, 0], by_hand, rtol=1e-12) and np.all(rows[:, 0, 1] == 0.0)
    assert np.all(rows[creek, 0, 0] > 0.99) and np.all(built[creek, 0, 0] < 0.9)
