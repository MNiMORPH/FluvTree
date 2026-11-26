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
# Valley-wall (fixed-width) flow
# --------------------------------------------------------------------------- #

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


def test_gravel_has_no_fixed_width_law_yet():
    with pytest.raises(NotImplementedError):
        GravelClosure(D=0.02).sediment_discharge_fixed_width(100., 1e-3, 50.)
