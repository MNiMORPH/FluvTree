"""
The analytical form of the evolving channel's hydraulics
(``hydraulics_form="scaled"``): the section written in the scaled depth
eta = h / h_ref and h_ref = (Q / (K b))^(3/5), so that the discharge cancels out
of every ratio before anything is evaluated. Where there is discharge it is the
same hydraulics as the plain form (``"plain"``, the default) to rounding; where
there is none, h_ref = 0 and each quantity is finite as it stands
(docs/analysis-scaled-depth/NOTES-analytical-form.md).
"""

import warnings

import numpy as np
import pytest

import mixed_regime_cases as C
import test_scaled_depth as T
from fluvtree.closures.gravel import GravelClosure
from fluvtree.processes import EvolvingChannel
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

YR = T.YR
KEYS = ("S", "S_channel", "S_floodplain", "E", "phi", "Qc", "Qf", "X", "relax", "Rc", "Rf", "y")


def _fixed(floodplain="plain"):
    s, _ = C.solver(C.CASES["F_uniform_mild"], 1000.0, floodplain)
    return s


def _both(s, call):
    out = {}
    for form in ("plain", "scaled"):
        s.hydraulics_form = form
        out[form] = call()
    s.hydraulics_form = "plain"
    return out["plain"], out["scaled"]


def _miss(a, b):
    """Largest |b - a| relative to the largest |a| of that quantity."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    return float(np.max(np.abs(b - a)) / max(np.max(np.abs(a)), 1e-300))


def test_the_option_is_validated_and_passed_through():
    with pytest.raises(ValueError, match="hydraulics_form"):
        EvolvingChannelSolver(T._network(100.0, 100.0), T.GRAVEL, Xi=0.1, k_w=4.88e-4,
                              hydraulics_form="analytic")
    p = EvolvingChannel(T._network(100.0, 100.0), T.GRAVEL, Xi=0.1, k_w=4.88e-4,
                        hydraulics_form="scaled")
    assert p.solver.hydraulics_form == "scaled"
    assert T._solver().hydraulics_form == "plain"


@pytest.mark.parametrize("floodplain", ["plain", "rough", "debord", "rough_debord"])
@pytest.mark.parametrize("use_R", [False, True])
def test_the_section_is_the_same_hydraulics_in_both_forms(floodplain, use_R):
    """Every quantity of the section, in bank and over bank, at discharges
    from 1e3 to 1e-9 m3/s: the two forms agree to rounding (an identity:
    S = (Q / K_t)**2 against eta**(-10/3) / kappa**2, and so on)."""
    s = _fixed(floodplain)
    s.closure = GravelClosure(D=0.03, hydraulic_radius=use_R)
    h = np.exp(np.linspace(np.log(1e-6), np.log(12.0), 60))
    o = np.ones_like(h)
    worst = 0.0
    for Q in (1e3, 100.0, 1e-3, 1e-9):
        for H in (0.5, 3.0):
            for b, B in ((100.0, 300.0), (40.0, 150.0)):
                hs = h * (Q / 100.0) ** 0.6 + (h > 2.0) * H      # depths for this discharge, and over bank
                a, c = _both(s, lambda: s._section(hs, H * o, b * o, Q * o, B * o))
                assert "lam" in c and "lam" not in a           # each form is its own
                for k in KEYS:
                    worst = max(worst, _miss(a[k], c[k]))
    assert worst < 1e-12


def test_the_floor_face_depth_and_critical_depth_are_the_same_in_both_forms():
    s = _fixed("debord")
    n = s._n
    H, b = np.maximum(s.z_f - s.z_t, 0.0), s.b
    for h in (0.3 * s.h, s.h, s.h + H + 0.4):
        a, c = _both(s, lambda: s._floor_raw(h, H, b))
        assert _miss(a[0], c[0]) < 1e-14 and _miss(a[1], c[1]) < 1e-13
    a, c = _both(s, lambda: s._face_depth(H, b, s._Bn, s._Qn, np.full(n, 3e-4), s.h))
    assert _miss(a, c) < 1e-13
    a, c = _both(s, lambda: s._critical_depth(s._Qn, b))
    assert _miss(a, c) < 1e-14


def test_with_no_discharge_the_scaled_section_is_finite_as_it_stands():
    """h_ref = 0: no friction slope, velocity or velocity head, E = h at any
    depth (a pond), the fitted weight's h / S at its limit along the flow, 0,
    and the floodplain's share of the conveyance 0 below the banks; without
    the plain form's limits at Q == 0 (``dry`` is not given) and with no
    floating-point error."""
    s = _fixed("debord")
    s.hydraulics_form = "scaled"
    h = np.array([0.0, 0.0, 0.2, 1.5])
    H, b, B, Q = np.full(4, 0.5), np.full(4, 100.0), np.full(4, 300.0), np.zeros(4)
    with np.errstate(all="raise", under="ignore"):
        hy = s._hydraulics_scaled(h, H, b, Q, B, None, True)
        sec = s._section(h, H, b, Q, B)
    assert np.all(hy["S"] == 0.0) and np.all(hy["S_c"] == 0.0) and np.all(hy["S_p"] == 0.0)
    assert np.all(hy["u"] == 0.0) and np.all(hy["head"] == 0.0)
    assert np.all(hy["lam"] == 0.0) and np.all(hy["phi"][:3] == 0.0)
    assert np.all(sec["E"] == h)
    assert np.all(sec["Qc"] == 0.0) and np.all(sec["X"] == 0.0) and np.all(sec["relax"] == 0.0)


@pytest.mark.parametrize("off", [
    pytest.param(0.01, id="off_0.01yr"), pytest.param(20.0, id="off_20yr", marks=pytest.mark.long)])
def test_at_no_discharge_the_energy_row_is_depth_zero_and_the_step_is_the_plain_one(off):
    """Tributary 1 switched off: in the scaled form as in the plain, the
    energy row of a node with no discharge is h = 0 (its Jacobian row the
    identity), and a step of 20 yr leaves the same beds, to rounding, with
    the dry tributary's unchanged. (The step after the switch is of 20 yr in
    the long tier, where it is taken in many parts, and of 0.01 yr in the
    default.)"""
    out = {}
    for form in ("plain", "scaled"):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            s = EvolvingChannelSolver(T._network(100.0, 100.0), T.GRAVEL, Xi=0.1, k_w=4.880e-4,
                                      hydraulics_form=form)
            s.evolve(1, 20 * YR)
            s.network.set_segment_field(1, "Q", np.zeros(20))
            s.network.set_segment_field(2, "Q", np.full(20, 100.0))
            before = s.z_t.copy(), s.z_f.copy(), s.b.copy()
            with np.errstate(all="raise", under="ignore"):
                s.evolve(1, off * YR)
        dry = s._Qn == 0
        G, J = s._energy_rows(s.z_t, s.z_f, s.h, s.b, True)
        assert np.all(G[dry] == s.h[dry]) and np.all(s.h[dry] == 0.0)
        Jd = J.toarray()[dry]
        assert np.all(Jd[:, dry] == np.eye(dry.sum())) and np.all(np.delete(Jd, np.flatnonzero(dry), 1) == 0)
        for a, b4 in zip((s.z_t, s.z_f, s.b), before):
            assert np.all(a[dry] == b4[dry])
        out[form] = s.z_t.copy(), s.z_f.copy(), s.b.copy(), s.h.copy()
    for a, c in zip(out["plain"], out["scaled"]):
        assert _miss(a, c) < 1e-10


def _jacobian_miss(s, rows):
    """Largest |J - central differences| / max|J|, J of ``_system`` (rows
    "system", unknowns z_t, z_f, h) or of ``_energy_rows`` ("energy", h)."""
    n = s._n
    rng = np.random.default_rng(0)
    zt = s.z_t + 1e-4 * rng.standard_normal(n)
    zf = s.z_f + 1e-4 * rng.standard_normal(n)
    h = s.h * (1.0 + 1e-4 * rng.standard_normal(n))
    b, dt = s.b.copy(), 0.1 * YR
    if rows == "system":
        def residual(x):
            a, c, hh = x[:n], x[n:2 * n], x[2 * n:]
            return s._system(a, c, hh, s._width(hh, c - a, b, b, dt), zt, zf, b, dt, False)[0]
        J = s._system(zt, zf, h, s._width(h, zf - zt, b, b, dt), zt, zf, b, dt, True)[2].toarray()
        x = np.concatenate([zt, zf, h])
    else:
        def residual(x):
            return s._energy_rows(zt, zf, x, b)[0]
        J = s._energy_rows(zt, zf, h, b, True)[1].toarray()
        x = h.copy()
    miss = 0.0
    for k in range(x.size):
        dx = 1e-6 * h[k % n]
        xp, xm = x.copy(), x.copy()
        xp[k] += dx
        xm[k] -= dx
        miss = max(miss, np.abs((residual(xp) - residual(xm)) / (2.0 * dx) - J[:, k]).max())
    return miss / np.max(np.abs(J))


@pytest.mark.parametrize("rows", ["system", "energy"])
def test_the_jacobian_of_the_scaled_form_with_the_fitted_weight_and_the_floor(rows):
    """junction="level", the floor and the fitted weight (whose derivative
    through rho = lam_u lam_d / ((lam_u + lam_d) kappa L / 2) assumes
    lam = h / S, which the scaled form gives as h_ref eta**(13/3) kappa**2)."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = EvolvingChannelSolver(T._network(100.0, 25.0), T.GRAVEL, Xi=0.1, k_w=4.880e-4,
                                  junction="level", stability_floor=0.1, friction_fit=10.0 / 3.0,
                                  hydraulics_form="scaled")
        s.evolve(1, 20 * YR)
    assert _jacobian_miss(s, rows) < 2e-5


def test_a_mobile_bed_run_is_the_same_in_both_forms():
    """The gravel network, tributary 1 at a quarter of the discharge, three
    steps of 20 yr: thalweg, floodplain, width and depth agree to 1e-9 of
    each field's largest value."""
    out = {}
    for form in ("plain", "scaled"):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            s = EvolvingChannelSolver(T._network(100.0, 25.0), T.GRAVEL, Xi=0.1, k_w=4.880e-4,
                                      hydraulics_form=form)
            s.evolve(3, 20 * YR)
        out[form] = s.z_t - s.z_t.min(), s.z_f - s.z_t.min(), s.b, s.h
    for a, c in zip(out["plain"], out["scaled"]):
        assert _miss(a, c) < 1e-9
