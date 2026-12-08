"""
Criticality judged part by part (AW, 2026-12-07: "split criticality between channel and
floodplain, and calculate them per each"; docs/analysis-subsection-criticality).

The section is the Whitewater junction node of docs/analysis-whitewater-junctions (Beaver Creek's
last node, graded up): a sand channel 15 m wide with banks 0.427 m high in a valley 500 m wide,
5.93 m3/s. One centimeter over the banks the channel's own Froude number is about 0.41 and the
floodplain's about 0.22, while the divided section's specific energy, taken as one section, falls as
the depth rises: the old criterion called that node supercritical.
"""

import warnings

import numpy as np

from fluvtree.closures.sand import SandClosure
from fluvtree.processes import build_network
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

B_CH, H_BANK, B_VAL, Q = 15.0, 0.427, 500.0, 5.93
N = 5


def _solver(Q=Q):
    x = np.arange(N) * 100.0
    net = build_network([[]], [[]], x=[x], z=[0.00238 * (N * 100.0 - x)], Q=[np.full(N, Q)],
                        B=[np.full(N, B_VAL)], S0=0.00238, x_bl=N * 100.0, z_bl=0.0,
                        water_surface_bl="normal")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = EvolvingChannelSolver(net, SandClosure(D=0.3e-3, n=0.03, tau_crit_bank=8.0),
                                  Xi=0.00404, k_w=3.1491e-7, k_n=1e-3, intermittency=0.0502,
                                  floodplain_relief=0.0)       # the flat bank top
    return s


def _arrays(y):
    h = np.full(N, H_BANK + y)
    return h, np.full(N, H_BANK), np.full(N, B_CH)


def test_a_node_just_over_its_banks_is_subcritical_part_by_part():
    s = _solver()
    h, H, b = _arrays(0.01)
    Fr_c, Fr_f = s._froude_parts(h, H, b)
    assert np.all(Fr_c < 0.5) and np.all((Fr_f > 0.0) & (Fr_f < 0.3))
    # the divided section taken as one section: its specific energy falls with depth here
    d = 1e-6
    E = lambda hh: s._floor_raw(hh, H, b)[0]
    assert np.all(E(h + d) < E(h - d))
    # judged part by part, the node is not supercritical
    s.z_t = s.z_f - H
    s.b = b
    assert not s._supercritical(h).any()


def test_each_part_s_froude_number_is_its_own_flow():
    """Fr = (Q_i / A_i) / sqrt(g A_i / T_i) with the discharge divided by conveyance, at a
    floodplain three times smoother than the channel (so that the parts differ), checked against
    the same arithmetic from the section's conveyances."""
    s = _solver(Q=60.0)
    s._Kfp = 3.0 * s._K
    h, H, b = _arrays(0.05)
    Fr_c, Fr_f = s._froude_parts(h, H, b)
    W, y, A_c, R_c, K_c, A_f, R_f, K_f = s._flow(h, H, b, s._Qn, s._Bn)
    Q_c, Q_f = 60.0 * K_c / (K_c + K_f), 60.0 * K_f / (K_c + K_f)
    assert np.allclose(Fr_c, Q_c / A_c / np.sqrt(s.g * h), rtol=1e-12, atol=0)
    assert np.allclose(Fr_f, Q_f / A_f / np.sqrt(s.g * y), rtol=1e-12, atol=0)
    # a supercritical part makes the node supercritical
    s.z_t = s.z_f - H
    s.b = b
    assert np.array_equal(s._supercritical(h), (Fr_c > 1.0) | (Fr_f > 1.0))
    assert s._supercritical(h).any()


def test_in_bank_the_channel_s_froude_number_is_the_rectangle_s():
    s = _solver()
    h, H, b = _arrays(-0.1)
    Fr_c, Fr_f = s._froude_parts(h, H, b)
    assert np.allclose(Fr_c, Q / (B_CH * h) / np.sqrt(s.g * h), rtol=1e-12, atol=0)
    assert np.all(Fr_f == 0.0)


def test_a_floodplain_barely_wet_has_its_froude_number_fall_as_its_depth_to_the_one_sixth():
    """Over the banks by 1e-12 and 1e-9 m the floodplain carries almost nothing; at equal roughness
    and wide flow its Froude number goes as y**(1/6) with its depth y, so the two stand in the ratio
    1000**(-1/6) (found 2026-12-07: with the floodplain's discharge taken as the total less the
    channel's share, it was round-off, and its Froude number reached 600)."""
    s = _solver()
    lo = s._froude_parts(*_arrays(1e-12))[1]
    hi = s._froude_parts(*_arrays(1e-9))[1]
    assert np.allclose(lo / hi, 1000.0 ** (-1.0 / 6.0), rtol=1e-3, atol=0)
