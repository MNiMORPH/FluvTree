"""
Erodibility that varies from node to node in n = 1 stream-power incision.

Two checks: the steady slope in each of two rock zones is U / (K Q^m) with that
zone's K (closed form), and a K array gives the same profile as one scalar K with
the ratio carried in the discharge, Q' = Q (K / K0)^(1/m), since the sweep uses
K Q^m as one product (an identity).
"""

import numpy as np

from fluvtree.processes import StreamPower, build_network

_D = 1000.0
K0, M = 1e-9, 0.5
U = 1e-3 / 3.15e7          # 1 mm/yr in m/s


def _reach(Q, nx=20):
    x = _D * np.arange(1, nx + 1)
    return build_network([[]], [[]], [x], [np.zeros(nx)], [np.asarray(Q, float)], [np.ones(nx)],
                         S0=0.01, x_bl=_D * (nx + 1), z_bl=0.0)


def test_steady_slope_in_each_rock_zone_follows_its_own_K():
    nx = 20
    K = np.where(np.arange(nx) < 10, 4.0 * K0, K0)      # upper half four times as erodible
    rn = _reach(np.full(nx, 10.0), nx)
    StreamPower(rn, K=[K], m=M, U=U).step(dt=1e12, nt=400)
    z = rn.get_segment_field(0, "z"); x = rn.get_segment_field(0, "x")
    S = -np.diff(np.append(z, 0.0)) / np.diff(np.append(x, _D * (nx + 1)))
    assert np.allclose(S, U / (K * 10.0 ** M), rtol=1e-6, atol=0)


def test_a_K_array_equals_scalar_K_with_the_ratio_in_the_discharge():
    nx = 20
    rng = np.random.default_rng(0)
    K = K0 * 10.0 ** rng.uniform(-1, 1, nx)
    Q = np.linspace(2.0, 12.0, nx)
    a = _reach(Q, nx); b = _reach(Q * (K / K0) ** (1.0 / M), nx)
    for rn in (a, b):
        outlet = rn.edge_of(rn.mouth_segments()[0])[1]
        rn.set_node_field(outlet, "z_bl", -50.0)
    StreamPower(a, K=[K], m=M, U=U).step(dt=3e10, nt=20)
    StreamPower(b, K=K0, m=M, U=U).step(dt=3e10, nt=20)
    za, zb = a.get_segment_field(0, "z"), b.get_segment_field(0, "z")
    assert np.max(np.abs(za - zb)) < 1e-9 * np.max(np.abs(zb))
    assert np.ptp(za) > 1.0                               # the profile moved


def test_K_may_be_reset_between_steps():
    nx = 20
    rn = _reach(np.full(nx, 10.0), nx)
    sp = StreamPower(rn, K=K0, m=M, U=U)
    sp.step(dt=1e12, nt=300)
    sp.K = [np.full(nx, 2.0 * K0)]                         # the rock becomes twice as erodible
    sp.step(dt=1e12, nt=300)
    z = rn.get_segment_field(0, "z"); x = rn.get_segment_field(0, "x")
    S = -np.diff(z) / np.diff(x)
    assert np.allclose(S, U / (2.0 * K0 * 10.0 ** M), rtol=1e-6, atol=0)
