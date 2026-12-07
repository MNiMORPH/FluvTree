"""
The fitted depth weight in two flows (``depth_weight="modal"`` with ``flow_parts="two"`` and a fitted
friction weight; AW, 2026-12-07; docs/analysis-depth-weight/PROPOSAL.md and BUILD.md).

What each test reads is where the mechanism acts:
- the two modes of the rows linearized at a node (``_modes_two``): their lengths against numpy's
  eigen-decomposition of -M^-1 N at uniform states, the in-bank limit, and the projector's identities.
"""

import warnings

import numpy as np
import pytest

import mixed_regime_cases as C
import test_two_flow as T

from fluvtree.closures.gravel import GravelClosure
from fluvtree.processes import build_network
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver


def _gravel(debord=False):
    """A three-node two-flow reach of the gravel section (channel 100 m, banks 0.5 m, valley 300 m), for
    its section alone."""
    S0 = C.slope_for_froude(0.3)
    x = np.arange(3) * 10.0
    zt = S0 * (30.0 - x)
    nw = build_network([[]], [[]], x=[x], z=[zt + 0.5], Q=[np.full(3, 100.0)], B=[np.full(3, C.VALLEY)],
                       x_bl=30.0, z_bl=0.5, Q_s_0=1.0)
    nw.set_segment_field(0, "b_engineered", np.full(3, C.B0))
    nw.set_segment_field(0, "thalweg", zt)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = EvolvingChannelSolver(nw, GravelClosure(D=C.D), Xi=0.1, width="fixed", g=C.G,
                                  floodplain_interaction="debord" if debord else None,
                                  water_level="normal", flow_parts="two")
    return s, 0.5, C.B0, C.VALLEY, S0


def _beaver():
    """Beaver Creek's section (node 7 of the light Y: sand, channel 15 m, banks 0.43 m, valley 500 m)."""
    net, s = T._beaver_y("two")
    return s, float((s.z_f - s.z_t)[7]), float(s.b[7]), float(s._Bn[7]), 0.00238


SECTIONS = {"gravel": lambda: _gravel(False), "gravel_debord": lambda: _gravel(True), "beaver": _beaver}


def _uniform(s, H, b, Bv, S0, ys):
    """``_parts_two``'s p at uniform flow (sigma = S0**(1/2), Q = (K_c + K_f) S0**(1/2)) at depths ys
    over the bank top (negative: in bank), all nodes at once."""
    h = H + np.asarray(ys, float)
    one = np.ones_like(h)
    g = s._geometry_two(h, H * one, b * one, Bv * one)
    Q = (g["K_c"] + g["K_f"]) * np.sqrt(S0)
    return s._parts_two(h, np.sqrt(S0) * one, H * one, b * one, Q, Bv * one), h, Q, g


@pytest.mark.parametrize("name", list(SECTIONS))
def test_the_lengths_are_the_eigenvalues_of_the_linearized_rows(name):
    s, H, b, Bv, S0 = SECTIONS[name]()
    ys = (0.001, 0.003, 0.01, 0.03, 0.1, 1.0)
    p = _uniform(s, H, b, Bv, S0, ys)[0]
    lam_h, lam_s, P = s._modes_two(p)
    for k in range(len(ys)):
        M = np.array([[p["dlc_dh"][k], p["dlc_ds"][k]], [p["dlf_dh"][k], p["dlf_ds"][k]]])
        N = np.array([[p["dSc_dh"][k], p["dSc_ds"][k]], [0.0, p["dSf_ds"][k]]])
        mu = np.linalg.eigvals(-np.linalg.solve(M, N)).real
        assert mu.max() > 0 > mu.min()
        assert abs(lam_h[k] * mu.max() - 1.0) < 1e-10
        assert abs(-lam_s[k] * mu.min() - 1.0) < 1e-10


@pytest.mark.parametrize("name", list(SECTIONS))
def test_in_bank_the_depth_length_is_the_divided_channels_backwater_length(name):
    s, H, b, Bv, S0 = SECTIONS[name]()
    ys = (-0.3, -0.1, -0.01, -0.001)
    p, h, Q, g = _uniform(s, H, b, Bv, S0, ys)
    lam_h, lam_s, P = s._modes_two(p)
    Fr2 = (Q / (b * h)) ** 2 / (s.g * h)
    h_K = (5.0 / 3.0) * g["K_c"] / g["dK_c"]
    exact = (1.0 - Fr2) * h_K / ((10.0 / 3.0) * S0)
    assert np.all(np.abs(lam_h / exact - 1.0) < 1e-10)
    assert np.all(lam_s == 0.0)


@pytest.mark.parametrize("name", list(SECTIONS))
def test_the_depth_projector_is_a_projector_onto_the_depth_mode(name):
    s, H, b, Bv, S0 = SECTIONS[name]()
    ys = (-0.01, 0.001, 0.003, 0.01, 0.1, 1.0)
    p = _uniform(s, H, b, Bv, S0, ys)[0]
    lam_h, lam_s, P = s._modes_two(p)
    for k in range(len(ys)):
        M = np.array([[p["dlc_dh"][k], p["dlc_ds"][k]], [p["dlf_dh"][k], p["dlf_ds"][k]]])
        N = np.array([[p["dSc_dh"][k], p["dSc_ds"][k]], [0.0, p["dSf_ds"][k]]])
        Pk = P[k]
        scale = np.abs(Pk).max()
        assert np.abs(Pk @ Pk - Pk).max() < 1e-12 * scale
        # the depth mode's slopes are kept, the split mode's removed
        for l, keep in ((lam_h[k], True), (-lam_s[k], False)):
            A = l * N + M
            v = np.linalg.svd(A)[2][-1]
            e = N @ v
            want = e if keep else 0.0 * e
            assert np.abs(Pk @ e - want).max() < 1e-12 * scale * np.abs(e).max()
