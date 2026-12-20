"""
Validate the transport closures against the models they are extracted from.

Gravel is checked against a live ``grlp`` (pip-installed, authoritative); sand
against a live ``srlp`` loaded from the sibling checkout if present. The closure
must reproduce each model's ``k_Qs``, flux exponent, and width/depth relations
exactly -- this is what makes the extraction a re-homing, not a re-derivation.
"""

import importlib.util
import os

import numpy as np
import pytest

from fluvtree.closures.base import TransportClosure
from fluvtree.closures.gravel import GravelClosure
from fluvtree.closures.sand import SandClosure


def _load_srlp():
    """Load the srlp module from the sibling checkout, or skip."""
    path = os.path.expanduser("~/models/SRLP/srlp/srlp.py")
    if not os.path.exists(path):
        pytest.skip("SRLP checkout not present")
    spec = importlib.util.spec_from_file_location("srlp", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


# --------------------------------------------------------------------------- #
# Shared flux form
# --------------------------------------------------------------------------- #

def test_shared_flux_form_and_exponents():
    gravel, sand = GravelClosure(), SandClosure(D=0.3e-3, n=0.03, tau_crit_bank=5.0)
    assert gravel.p == pytest.approx(7 / 6.0)
    assert sand.p == pytest.approx(5 / 6.0)
    # the implicit conductance goes as S**(p-1)
    assert gravel.conductance_exponent == pytest.approx(1 / 6.0)
    assert sand.conductance_exponent == pytest.approx(-1 / 6.0)


def test_sediment_discharge_signed_form():
    c = GravelClosure()
    Q, S = 10.0, 0.01
    # downhill (positive S) -> positive Q_s = k_Qs * I * Q * S**p
    assert c.sediment_discharge(Q, S) == pytest.approx(c.k_Qs * Q * S ** c.p)
    # sign follows the slope
    assert c.sediment_discharge(Q, -S) == pytest.approx(-c.k_Qs * Q * S ** c.p)
    # intermittency scales linearly
    assert c.sediment_discharge(Q, S, 0.5) == pytest.approx(0.5 * c.sediment_discharge(Q, S))


def test_base_class_requires_implementation():
    with pytest.raises(NotImplementedError):
        TransportClosure().k_Qs


# --------------------------------------------------------------------------- #
# Gravel vs GRLP (authoritative)
# --------------------------------------------------------------------------- #

def test_gravel_k_Qs_matches_grlp():
    grlp = pytest.importorskip("grlp")
    seg = grlp.LongProfile()
    seg.basic_constants()
    seg.bedload_lumped_constants()
    assert GravelClosure().k_Qs == pytest.approx(seg.k_Qs, rel=0, abs=0)


def test_gravel_width_and_depth_match_grlp():
    grlp = pytest.importorskip("grlp")
    D = 0.05
    Q = np.array([10.0, 20.0])
    S = np.array([0.01, 0.008])
    seg = grlp.LongProfile()
    seg.basic_constants()
    seg.bedload_lumped_constants()
    seg.D, seg.Q, seg.S = D, Q, S
    seg.compute_channel_width()
    seg.compute_flow_depth()
    c = GravelClosure(D=D)
    assert np.allclose(c.channel_width(Q, S), seg.b, rtol=0, atol=1e-12)
    assert np.allclose(c.channel_depth(S), seg.h, rtol=0, atol=1e-12)


# --------------------------------------------------------------------------- #
# Sand vs SRLP
# --------------------------------------------------------------------------- #

def test_sand_k_Qs_matches_srlp():
    srlp = _load_srlp()
    D, n, tau = 0.3e-3, 0.03, 5.0
    seg = srlp.LongProfile()
    seg.basic_constants()
    seg.set_D(D)
    seg.set_Mannings_roughness(n)
    seg.set_tau_crit_bank(tau)
    seg.sediment_lumped_constants()
    assert SandClosure(D=D, n=n, tau_crit_bank=tau).k_Qs == pytest.approx(seg.k_Qs, rel=0, abs=0)


def test_sand_width_and_depth_match_srlp():
    srlp = _load_srlp()
    D, n, tau = 0.3e-3, 0.03, 5.0
    Q = np.array([50.0, 80.0])
    S = np.array([2e-4, 1.5e-4])
    seg = srlp.LongProfile()
    seg.basic_constants()
    seg.set_D(D)
    seg.set_Mannings_roughness(n)
    seg.set_tau_crit_bank(tau)
    seg.Q, seg.S = Q, S
    seg.compute_channel_width()
    seg.compute_flow_depth()
    c = SandClosure(D=D, n=n, tau_crit_bank=tau)
    assert np.allclose(c.channel_width(Q, S), seg.b, rtol=0, atol=1e-12)
    assert np.allclose(c.channel_depth(S), seg.h, rtol=0, atol=1e-12)


# --------------------------------------------------------------------------- #
# Fixed width: the channel width is given, not self-formed
# --------------------------------------------------------------------------- #
#
# What these tests read is the closure's own output at a given width (flux, Shields
# stress, depth), against the closure's own threshold-width relations: an identity
# between two things the closure relates, with no derived expectation.

def _gravel():
    return GravelClosure(D=0.02)


def test_gravel_fixed_width_matches_threshold_width_flux_at_threshold_width():
    c = _gravel()
    Q = np.array([5.0, 100.0, 2000.0])
    S = np.array([0.02, 0.005, 0.0008])
    b_t = c.channel_width(Q, S)
    assert np.allclose(c.sediment_discharge_fixed_width(Q, S, b_t),
                       c.sediment_discharge(Q, S), rtol=1e-12, atol=0.0)
    assert np.allclose(c.shields_stress_fixed_width(Q, S, b_t),
                       (1 + c.epsilon) * c.tau_star_c, rtol=1e-12)
    assert np.allclose(c.flow_depth_fixed_width(Q, S, b_t), c.channel_depth(S),
                       rtol=1e-12)


def test_gravel_fixed_width_flux_rises_as_the_channel_narrows():
    c = _gravel()
    Q, S = 100.0, 0.005
    b_t = c.channel_width(Q, S)
    Qs = c.sediment_discharge_fixed_width(Q, S, b_t * np.array([0.25, 0.5, 1.0]))
    assert Qs[0] > Qs[1] > Qs[2] > 0


def test_gravel_fixed_width_carries_nothing_at_or_below_threshold():
    c = _gravel()
    Q, S = 100.0, 0.005
    b_t = c.channel_width(Q, S)
    # the bed reaches the threshold of motion at (1 + epsilon)**(5/3) threshold widths
    b_c = (1 + c.epsilon) ** (5 / 3.0) * b_t
    assert c.shields_stress_fixed_width(Q, S, b_c) == pytest.approx(c.tau_star_c,
                                                                    rel=1e-12)
    assert c.sediment_discharge_fixed_width(Q, S, 1.001 * b_c) == 0.0
    assert c.sediment_discharge_fixed_width(Q, S, 0.999 * b_c) > 0.0


def test_gravel_fixed_width_threshold_slope_matches_wickert_schildgen_eq42():
    """Eq. 42: the slope at which a fixed-width channel stops moving gravel,
    ``S = 4.57 g**(3/7) R**(10/7) tau*_c**(10/7) D**(9/7) / q**(6/7)``. The printed
    4.57 is rounded, so agreement is to its three figures."""
    c = _gravel()
    Q, b = 100.0, 60.0
    S_eq42 = (4.57 * c.g ** (3 / 7.0) * c.R ** (10 / 7.0)
              * c.tau_star_c ** (10 / 7.0) * c.D ** (9 / 7.0) / (Q / b) ** (6 / 7.0))
    assert c.shields_stress_fixed_width(Q, S_eq42, b) == pytest.approx(
        c.tau_star_c, rel=2e-3)
    assert c.sediment_discharge_fixed_width(Q, 0.98 * S_eq42, b) == 0.0
    assert c.sediment_discharge_fixed_width(Q, 1.02 * S_eq42, b) > 0.0


def test_gravel_fixed_width_is_signed_and_scales_with_intermittency():
    c = _gravel()
    Q, S, b = 100.0, 0.005, 60.0
    Qs = c.sediment_discharge_fixed_width(Q, S, b)
    assert c.sediment_discharge_fixed_width(Q, -S, b) == pytest.approx(-Qs)
    assert c.sediment_discharge_fixed_width(Q, S, b, 0.25) == pytest.approx(0.25 * Qs)


def test_base_class_has_no_fixed_width_law():
    with pytest.raises(NotImplementedError):
        TransportClosure().sediment_discharge_fixed_width(1.0, 1e-3, 10.0)


def _sand():
    return SandClosure(D=0.5e-3, n=0.035, tau_crit_bank=6.0)


def test_sand_fixed_width_matches_self_formed_flux_at_self_formed_width():
    c = _sand()
    Q = np.array([50.0, 1200.0, 12000.0])
    S = np.array([8e-4, 2e-4, 5e-5])
    b_t = c.channel_width(Q, S)
    assert np.allclose(c.sediment_discharge_fixed_width(Q, S, b_t),
                       c.sediment_discharge(Q, S), rtol=1e-12, atol=0.0)
    assert np.allclose(c.flow_depth_fixed_width(Q, S, b_t), c.channel_depth(S),
                       rtol=1e-12)


def test_sand_fixed_width_flux_is_engelund_hansen_on_the_manning_depth():
    """Independent of the lumped coefficient: Engelund-Hansen,
    ``q_s = (0.05 / C_f) sqrt(R g D) D tau***2.5`` with ``C_f = g n**2 / h**(1/3)``,
    evaluated on the closure's own Manning depth."""
    c = _sand()
    Q, S, b = 12000.0, 1.5e-4, 1500.0
    h = c.flow_depth_fixed_width(Q, S, b)
    tau_star = h * S / (c.R * c.D)
    C_f = c.g * c.n ** 2 / h ** (1 / 3.0)
    q_s = 0.05 / C_f * (c.R * c.g * c.D) ** 0.5 * c.D * tau_star ** 2.5
    assert c.sediment_discharge_fixed_width(Q, S, b) == pytest.approx(b * q_s,
                                                                      rel=1e-12)


def test_sand_fixed_width_is_signed_and_scales_with_intermittency():
    c = _sand()
    Q, S, b = 12000.0, 1.5e-4, 1500.0
    Qs = c.sediment_discharge_fixed_width(Q, S, b)
    assert Qs > 0
    assert c.sediment_discharge_fixed_width(Q, -S, b) == pytest.approx(-Qs)
    assert c.sediment_discharge_fixed_width(Q, S, b, 0.25) == pytest.approx(0.25 * Qs)


# --------------------------------------------------------------------------- #
# Varied flow: a depth gives a friction slope
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize("closure, Q, S, b", [
    (GravelClosure(D=0.02), 100.0, 0.005, 60.0),
    (SandClosure(D=0.5e-3, n=0.035, tau_crit_bank=6.0), 12000.0, 1.5e-4, 1500.0),
])
def test_friction_slope_inverts_the_flow_depth(closure, Q, S, b):
    h = closure.flow_depth_fixed_width(Q, S, b)
    assert closure.friction_slope_fixed_width(Q, h, b) == pytest.approx(S, rel=1e-12)
    # deeper water at the same discharge and width: a lower friction slope
    assert closure.friction_slope_fixed_width(Q, 2 * h, b) < S
    # the self-formed channel: depth and friction slope are inverse through h S
    h_self = closure.channel_depth(S)
    assert closure.friction_slope_self_formed(h_self) == pytest.approx(S, rel=1e-12)


# --------------------------------------------------------------------------- #
# Hydraulic radius in place of flow depth (hydraulic_radius=True)
# --------------------------------------------------------------------------- #
#
# The reference is Wickert's note on the hydraulic-radius correction (GRLP issue
# #20): the self-formed bed width, the true depth and the cofactor f have closed
# forms there, written out below independently of the closure's own algebra.

def _pair(kind):
    if kind == "gravel":
        kw = dict(D=0.03)
        return (GravelClosure(**kw), GravelClosure(hydraulic_radius=True, **kw),
                100.0, 0.005)
    kw = dict(D=0.5e-3, n=0.035, tau_crit_bank=6.0)
    return SandClosure(**kw), SandClosure(hydraulic_radius=True, **kw), 12000.0, 1.5e-4


@pytest.mark.parametrize("kind", ["gravel", "sand"])
def test_hydraulic_radius_self_formed_channel_matches_the_cofactor(kind):
    wide, rh, Q, S = _pair(kind)
    b_w, R_star = wide.channel_width(Q, S), wide.channel_depth(S)
    # the note's closed forms (wide-shallow branch)
    h_true = 0.25 * (b_w - np.sqrt(b_w ** 2 - 8 * R_star * b_w))
    b_true = b_w - 2 * h_true
    f = R_star / h_true
    assert f == pytest.approx(b_true / b_w, rel=1e-12) and 0.9 < f < 1.0
    assert rh.channel_width(Q, S) == pytest.approx(b_true, rel=1e-12)
    assert rh.flow_depth_fixed_width(Q, S, b_true) == pytest.approx(h_true, rel=1e-10)
    # the banks hold the hydraulic radius, not the depth, at channel_depth(S)
    assert rh.hydraulic_radius_fixed_width(Q, S, b_true) == pytest.approx(R_star,
                                                                         rel=1e-10)
    # and the sediment discharge is the wide-channel law times f
    assert rh.sediment_discharge(Q, S) == pytest.approx(
        f * wide.sediment_discharge(Q, S), rel=1e-9)
    # the fixed-width law meets it at the self-formed width (no step at the walls)
    assert rh.sediment_discharge_fixed_width(Q, S, b_true) == pytest.approx(
        rh.sediment_discharge(Q, S), rel=1e-12)


@pytest.mark.parametrize("kind", ["gravel", "sand"])
def test_hydraulic_radius_depth_satisfies_continuity_and_inverts(kind):
    wide, rh, Q, S = _pair(kind)
    for b in (0.02, 0.2, 1.0) * np.atleast_1d(wide.channel_width(Q, S)):
        h = rh.flow_depth_fixed_width(Q, S, b)
        R_h = b * h / (b + 2 * h)
        u = rh._resistance_coefficient() * S ** 0.5 * R_h ** (2 / 3.0)
        assert u * b * h == pytest.approx(Q, rel=1e-10)          # continuity
        assert h > wide.flow_depth_fixed_width(Q, S, b)          # walls slow the flow
        assert rh.friction_slope_fixed_width(Q, h, b) == pytest.approx(S, rel=1e-10)


@pytest.mark.parametrize("kind", ["gravel", "sand"])
def test_hydraulic_radius_returns_to_the_wide_channel_laws(kind):
    wide, rh, Q, S = _pair(kind)
    b = 50.0 * wide.channel_width(Q, S)            # very wide: h / b is tiny
    h = wide.flow_depth_fixed_width(Q, S, b)
    assert rh.flow_depth_fixed_width(Q, S, b) == pytest.approx(h, rel=3 * h / b)
    if kind == "sand":                              # (gravel carries nothing there)
        assert rh.sediment_discharge_fixed_width(Q, S, b) == pytest.approx(
            wide.sediment_discharge_fixed_width(Q, S, b), rel=10 * h / b)


@pytest.mark.parametrize("kind", ["gravel", "sand"])
def test_no_self_formed_channel_below_the_discharge_floor(kind):
    wide, rh, Q, S = _pair(kind)
    R_star = wide.channel_depth(S)
    Q_min = rh.minimum_self_formed_discharge(S)
    # at the floor: twice as wide as deep, and half the wide-channel load
    b = rh.channel_width(Q_min, S)
    assert b == pytest.approx(4 * R_star, rel=1e-6)
    assert rh.flow_depth_fixed_width(Q_min, S, b) == pytest.approx(2 * R_star, rel=1e-6)
    assert rh.sediment_discharge(Q_min, S) == pytest.approx(
        0.5 * wide.sediment_discharge(Q_min, S), rel=1e-5)
    # continuous across it (the approach from above goes as a square root, so it
    # is steep), and falling below it
    above, below = (rh.sediment_discharge(q * Q_min, S)
                    for q in (1 + 1e-7, 1 - 1e-7))
    assert above == pytest.approx(below, rel=1e-2)
    load = [rh.sediment_discharge(q * Q_min, S) / wide.sediment_discharge(q * Q_min, S)
            for q in (0.9, 0.6, 0.3)]
    assert load[0] > load[1] >= load[2] and load[0] < 0.5
    if kind == "gravel":       # the bed falls below the threshold of motion: it stops
        assert rh.sediment_discharge(0.5 * Q_min, S) == 0.0


# ---- critical bank stress: the threshold a dynamic channel width widens at ----

@pytest.mark.parametrize("closure, S", [
    (GravelClosure(D=0.03), 0.005),
    (SandClosure(D=0.5e-3, n=0.035, tau_crit_bank=6.0), 1.5e-4),
])
def test_banks_of_the_self_formed_channel_sit_at_the_critical_bank_stress(closure, S):
    """The identity that ties the two: at the closure's own equilibrium depth the
    bank stress, bed stress over (1 + epsilon), is the critical bank stress."""
    bank_stress = closure.rho * closure.g * closure.channel_depth(S) * S \
        / (1 + closure.epsilon)
    assert bank_stress == pytest.approx(closure.critical_bank_stress(), rel=1e-12)


def test_base_class_has_no_critical_bank_stress():
    with pytest.raises(NotImplementedError, match="critical bank stress"):
        TransportClosure().critical_bank_stress()


# --------------------------------------------------------------------------- #
# (from feature/valley-wall-width) Valley-wall (fixed-width) flow
# --------------------------------------------------------------------------- #
# Its test that the gravel closure has no fixed-width law is dropped in the
# merge: the gravel closure has one here (Wickert and Schildgen 2019, beafa4c),
# tested above; test_base_class_has_no_fixed_width_law keeps the refusal.

def _engelund_hansen_manning(Q, S, b, D, n, R=1.65, g=9.805):
    """Independent first-principles Engelund-Hansen flux on a fixed width: Manning
    normal depth, the Manning friction coefficient, then q_s per unit width."""
    h = (n * Q / (b * S ** 0.5)) ** 0.6
    Cf = g * n ** 2 / h ** (1 / 3.0)
    tau_star = h * S / (R * D)
    return b * 0.05 / Cf * np.sqrt(R * g * D) * D * tau_star ** 2.5


def test_sand_fixed_width_flux_matches_first_principles():
    sand = SandClosure(D=0.5e-3, n=0.035, tau_crit_bank=6.0)
    for Q, S, b in ((1000., 2.7e-4, 3000.), (12000., 1.2e-4, 5150.),
                    (30000., 1.58e-4, 2050.)):
        assert sand.sediment_discharge_fixed_width(Q, S, b) == pytest.approx(
            _engelund_hansen_manning(Q, S, b, 0.5e-3, 0.035), rel=1e-12)
        h = sand.flow_depth_fixed_width(Q, S, b)
        assert Q / (b * h) == pytest.approx(h ** (2 / 3.0) * S ** 0.5 / 0.035,
                                            rel=1e-12)


def test_sand_fixed_width_flux_is_continuous_at_the_threshold_width():
    # At b equal to the self-formed width, the wall-bound and threshold-width
    # fluxes are the same Engelund-Hansen + Manning flow.
    sand = SandClosure(D=0.5e-3, n=0.035, tau_crit_bank=6.0)
    for Q, S in ((1000., 2.7e-4), (12000., 1.2e-4), (30000., 1.58e-4)):
        b_thr = sand.channel_width(Q, S)
        assert sand.sediment_discharge_fixed_width(Q, S, b_thr) == pytest.approx(
            sand.sediment_discharge(Q, S), rel=1e-12)
        assert sand.flow_depth_fixed_width(Q, S, b_thr) == pytest.approx(
            sand.channel_depth(S), rel=1e-12)


def test_sand_capped_flux_switches_at_the_valley_walls():
    sand = SandClosure(D=0.5e-3, n=0.035, tau_crit_bank=6.0)
    Q, S = 12000., 1.2e-4
    b_thr = sand.channel_width(Q, S)
    wide, narrow = 2.0 * b_thr, 0.5 * b_thr
    # free channel: the threshold-width flux and width
    assert sand.sediment_discharge_capped(Q, S, wide) == sand.sediment_discharge(Q, S)
    assert sand.effective_channel_width(Q, S, wide) == pytest.approx(b_thr)
    # wall-bound: the fixed-width flux on the valley width, larger than self-formed
    Qs_n = sand.sediment_discharge_capped(Q, S, narrow)
    assert Qs_n == sand.sediment_discharge_fixed_width(Q, S, narrow)
    assert Qs_n > sand.sediment_discharge(Q, S)
    assert sand.effective_channel_width(Q, S, narrow) == narrow
    # signed by the slope, like the threshold flux
    assert sand.sediment_discharge_capped(Q, -S, narrow) == -Qs_n


@pytest.mark.parametrize("closure", [SandClosure(D=0.5e-3, n=0.035, tau_crit_bank=6.0),
                                     GravelClosure(D=0.03)], ids=["sand", "gravel"])
def test_capped_flux_at_zero_slope_is_zero_without_a_warning(closure):
    # a flat reach has a self-formed width of zero; the fixed-width flux there
    # is never used (the self-formed flux, zero, is), and must not warn
    import warnings
    for S in (0.0, np.array([0.0, 1.0e-4])):
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            Qs = closure.sediment_discharge_capped(300.0, S, 400.0)
        assert np.all(np.isfinite(Qs)) and np.ravel(Qs)[0] == 0.0
