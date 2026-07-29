"""
The closure-parameterized engine reproduces both source models.

This is the "thinnest wrapper" thesis: GRLP's modern implicit engine, with the
transport equations read from a closure, is *the same engine* for gravel and
sand.

  - gravel (default ``p = 7/6``) reproduces a live ``grlp.Network`` to machine
    precision (the only difference is float associativity in one boundary
    coefficient GRLP writes as ``X*7/3``);
  - sand (``SandClosure``, ``p = 5/6``) evolves on the same implicit engine and
    reaches a steady state whose slopes obey the sand flux law -- and are wildly
    inconsistent with the gravel exponent, proving ``p`` is really carried.
"""

import numpy as np
import pytest

import fluvtree.alluvial_core._engine as ace
from fluvtree.alluvial_core import SandClosure


_D = 2000.0

MULTI_LEVEL = dict(
    x=[_D * np.arange(1, 5.0)] * 4
      + [_D * np.arange(5, 9.0), _D * np.arange(9, 13.0), _D * np.arange(13, 17.0)],
    Q=[5 * np.ones(4)] * 4 + [10 * np.ones(4), 15 * np.ones(4), 20 * np.ones(4)],
    up=[[], [], [], [], [0, 1], [4, 2], [5, 3]],
    down=[[4], [4], [5], [6], [5], [6], []], x_bl=_D * 17,
)


def _build(module, spec):
    n_heads = sum(1 for u in spec["up"] if not u)
    net = module.Network()
    net.initialize(
        x_bl=spec["x_bl"], z_bl=0.0, S0=[0.015] * n_heads, Q_s_0=None,
        upstream_segment_IDs=spec["up"], downstream_segment_IDs=spec["down"],
        x=[xi.copy() for xi in spec["x"]],
        z=[np.zeros(len(xi)) for xi in spec["x"]],
        Q=[qi.copy() for qi in spec["Q"]],
        B=[100.0 * np.ones(len(xi)) for xi in spec["x"]])
    net.set_time_integration(2)
    net.set_iteration_tolerance(1.0e-4)
    net.get_z_lengths()
    return net


def test_gravel_reproduces_grlp_to_machine_precision():
    grlp = pytest.importorskip("grlp")
    g = _build(grlp, MULTI_LEVEL)
    a = _build(ace, MULTI_LEVEL)
    for _ in range(6):
        g.evolve_threshold_width_river_network(nt=1, dt=3.15e10)
        a.evolve_threshold_width_river_network(nt=1, dt=3.15e10)
    for i in range(len(MULTI_LEVEL["up"])):
        assert np.allclose(g.segments[i].z, a.segments[i].z, rtol=0, atol=1e-9)


def test_default_segment_is_gravel():
    seg = ace.Segment()
    assert seg.p == pytest.approx(7 / 6.0)
    assert seg.p_conductance == pytest.approx(1 / 6.0)


def test_set_closure_carries_sand_parameters():
    seg = ace.Segment()
    sc = SandClosure(D=0.3e-3, n=0.03, tau_crit_bank=5.0)
    seg.set_closure(sc)
    assert seg.p == pytest.approx(5 / 6.0)
    assert seg.p_conductance == pytest.approx(-1 / 6.0)
    assert seg.k_Qs == pytest.approx(sc.k_Qs)


def test_sand_steady_state_obeys_sand_flux_law():
    """Sand on the implicit engine: steady slopes follow S = (Qs/(k_Qs Q))**(1/p)
    with p = 5/6 -- and are far off the gravel exponent."""
    x = _D * np.arange(1, 9.0)
    Q = np.linspace(30.0, 60.0, 8)
    B = 200.0 * np.ones(8)
    S0 = 1.0e-3
    sc = SandClosure(D=0.3e-3, n=0.03, tau_crit_bank=5.0)

    net = ace.Network()
    net.initialize(
        x_bl=_D * 9, z_bl=0.0, S0=[S0], Q_s_0=None,
        upstream_segment_IDs=[[]], downstream_segment_IDs=[[]],
        x=[x.copy()], z=[S0 * (_D * 9 - x)],   # sloped IC: sand conductance ~ S**(-1/6)
        Q=[Q.copy()], B=[B.copy()])
    seg = net.segments[0]
    seg.set_closure(sc)
    seg.set_S0(S0)                              # re-apply head boundary with sand p
    net.set_time_integration(2)
    net.set_iteration_tolerance(1.0e-4)
    net.get_z_lengths()
    net.evolve_threshold_width_river_network(nt=500, dt=3.0e10)

    assert np.max(np.abs(seg.dz_dt)) < 1e-12          # steady
    Sf = np.abs(np.diff(seg.z) / np.diff(x))
    Qf = 0.5 * (Q[:-1] + Q[1:])
    supply = sc.k_Qs * Q[0] * S0 ** sc.p
    # conserved during-flood flux (coarse 8-node grid -> ~1%)
    qs = sc.k_Qs * Qf * Sf ** sc.p
    assert np.max(np.abs(qs - supply)) / supply < 0.01
    # slopes obey the sand flux law, not the gravel one
    S_sand = (supply / (sc.k_Qs * Qf)) ** (1 / sc.p)
    S_gravel = (supply / (sc.k_Qs * Qf)) ** (6 / 7.0)
    assert np.max(np.abs(Sf - S_sand) / Sf) < 0.02
    assert np.max(np.abs(Sf - S_gravel) / Sf) > 1.0
