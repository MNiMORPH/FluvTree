"""
A channel blends into its floodplain (AW, 2026-11-29): the bank that the bank laws
see is the mean height of the floodplain above the channel's bed, and the laws act
in the measure in which the channel carries more bed material per unit width than
its floodplain does in the mean.
The blend is an option, ``channel_blend=True``, off by default.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "docs",
                                "analysis-stage2-benchmark"))
from rivers import RIVERS, net, k_w_for_widening_time        # noqa: E402

from fluvtree.closures.gravel import GravelClosure           # noqa: E402
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver  # noqa: E402


def _solver(relief, blend=True):
    r = RIVERS["gravel"]
    c = GravelClosure(D=0.03, transport_law="wong_parker_tapered")
    s = EvolvingChannelSolver(net(r, 1.0), c, Xi=0.01, k_w=k_w_for_widening_time(r, 0.07),
                              channel_blend=blend, floodplain_relief=0.0,
                              relief_floor=False)     # built flat as before; no floor with the blend
    s._floodplain_relief = relief
    return s


def _sections(s, H):
    one = np.ones_like(H)
    return s._section(0.45 * one, H, 60.0 * one, Q=100.0 * one, B=500.0 * one)


def test_the_bank_seen_is_the_mean_height_of_the_floodplain_above_the_bed():
    """Relief 0.1 m: the floodplain's ground from the bank top to 0.2 m above it
    (AW, 2026-12-08). Read: the bank height in the bank laws. Expected: the
    mean, over 200,001 elevations spread evenly, of each one's height above the
    bed where it is above; the bank height plus 0.1 m from a bank of 0 up; and,
    with no relief, the bank height itself."""
    H = np.array([-0.15, -0.1, -0.055, 0.0, 0.1, 0.5])
    zeta = np.linspace(0.0, 0.2, 200001)
    expected = np.array([np.maximum(Hk + zeta, 0.0).mean() for Hk in H])
    seen = _sections(_solver(0.1), H)["bank_seen"]
    np.testing.assert_allclose(seen, expected, rtol=1e-4)      # the sum over elevations
    np.testing.assert_allclose(seen[3:], H[3:] + 0.1, rtol=1e-12)
    flat = np.array([0.045, 0.1, 0.2, 0.6])
    np.testing.assert_allclose(_sections(_solver(0.0), flat)["bank_seen"], flat, rtol=1e-12)


def test_the_bank_laws_act_as_the_channel_out_carries_its_floodplain():
    """Read: the rate of change of the width, and its measure chi. Expected: chi is
    1 less the floodplain's load per unit width over the channel's, never below
    0; it is 1 where the floodplain is dry and 0 where the floodplain carries as
    much; and the rate is chi times the widening less the narrowing."""
    for relief in (0.0, 0.1):
        s = _solver(relief)
        H = np.array([0.6, 0.3, 0.1, 0.045, 0.01, 0.0])
        sec = _sections(s, H)
        q_c = sec["Qc"] / 60.0
        q_f = sec["Qf"] / (500.0 - 60.0)
        np.testing.assert_allclose(sec["chi"], np.clip(1.0 - q_f / q_c, 0.0, 1.0),
                                   rtol=1e-12, atol=1e-14)
        assert sec["chi"][0] == 1.0 and sec["Qf"][0] == 0.0
        assert np.all(np.diff(sec["chi"]) <= 0)                 # less, the shallower
        np.testing.assert_allclose(
            sec["dbdt"], sec["chi"] * (s.k_w * sec["widening"] - s.k_n * sec["narrowing"]),
            rtol=1e-12, atol=1e-30)
    # with a flat floodplain the two carry alike where there is no bank
    assert _sections(_solver(0.0), np.array([0.0]))["chi"][0] < 1e-3


def test_a_channel_that_carries_no_more_than_its_floodplain_is_removed():
    """A cell is given a channel so shallow, under water over its floodplain, that
    the two carry alike per unit width (chi below the solver's ``_chi_gone``);
    its neighbors keep theirs. Expected after one short step: that cell has no
    channel (thalweg and floodplain at one level), the others have theirs, and
    the stored bed material has changed by the step's budget."""
    import warnings
    YR = 3.15576e7
    s = _solver(0.0)
    s.evolve(nt=1, dt=1e-4 * YR)
    j = 4
    zt, zf, h = s.z_t.copy(), s.z_f.copy(), s.h.copy()
    surface = zt[j] + h[j]
    zf[j] = zf[j] - 0.3                              # 0.3 m lower, so water stands over it
    zt[j] = zf[j] - 2e-4                             # and a bank of 0.2 mm
    h[j] = surface - zt[j]
    s.z_t, s.z_f, s.h = zt, zf, h
    sec = s._section(s.h, s.z_f - s.z_t, s.b, only_width=True)
    assert sec["chi"][j] < s._chi_gone and np.all(np.delete(sec["chi"], j) > 0.5)
    before = s.stored_volume()
    dt = 1e-4 * YR
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s.evolve(nt=1, dt=dt)
    assert s._closed[j] and s.z_t[j] == s.z_f[j]
    assert s.last_erased == 1 and not np.delete(s._closed, j).any()
    supplied, leaving = s.boundary_fluxes()
    assert abs(s.stored_volume() - before - dt * (supplied - leaving)) \
        <= 1e-6 * (1 - s.lambda_p) * np.sum(s._Bn * s._Lcell)


def test_without_the_blend_the_bank_laws_are_as_they_were():
    """``channel_blend=False`` (the default): the bank seen is the bank height, and
    the rate of change of the width is the widening less the narrowing, whatever
    the floodplain carries."""
    for relief in (0.0, 0.1):
        s = _solver(relief, blend=False)
        H = np.array([0.6, 0.3, 0.1, 0.045])
        sec = _sections(s, H)
        np.testing.assert_allclose(sec["bank_seen"], H, rtol=1e-12)
        assert np.any(sec["chi"] < 1)
        np.testing.assert_allclose(sec["dbdt"], s.k_w * sec["widening"] - s.k_n * sec["narrowing"],
                                   rtol=1e-12, atol=1e-30)
