"""
A mobile gravel confluence at a held width (``width="fixed"``) on 10-m
nodes (docs/analysis-mobile-confluence-held/NOTES.md).

Network: two tributaries of 2 km (40 and 160 m3/s) joining a trunk of 2 km
(200 m3/s), one slope 0.005, valley 500 m, GravelClosure(D=0.03), Xi 0.1,
normal flow at base level; 600 nodes. The width is the width law's balance
on the initial bed, then held; every bed moves at the start (Shields number
1.2 of critical, Froude 0.68), and each head is supplied the load of its own
head node's section. Under that supply the bed does not move; with
tributary 1's supply lowered by 10 % the river degrades, each step in one
part, and the answer converges at first order in the length of the step.

A raised supply is NOT tested here: at a held width the bankfull head then
fills (ChannelFilledError) when the steps are short enough to follow it
(0.1 yr), while steps of 1 yr carry it through: see the notes.
"""

import warnings

import numpy as np

from fluvtree.closures.gravel import GravelClosure
from fluvtree.processes import build_network
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

YR = 3.15576e7
GRAVEL = GravelClosure(D=0.03)
S, L, DX = 0.005, 2000.0, 10.0


def _held():
    xt = np.arange(0.0, L - 0.5 * DX, DX)
    xm = L + xt
    zm = S * (2 * L - xm)
    zt = zm[0] + S * (xm[0] - xt)
    nw = build_network([[], [], [0, 1]], [[2], [2], []], x=[xt.copy(), xt.copy(), xm.copy()],
                       z=[zt.copy(), zt.copy(), zm.copy()],
                       Q=[np.full(xt.size, 40.0), np.full(xt.size, 160.0), np.full(xm.size, 200.0)],
                       B=[np.full(xt.size, 500.0)] * 3, S0=S, x_bl=2 * L, z_bl=0.0,
                       water_surface_bl="normal")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = EvolvingChannelSolver(nw, GRAVEL, Xi=0.1, k_w=4.880e-4, floodplain_relief=0.0)
        for si, seg in enumerate(s._segs):
            sl = slice(s._starts[si], s._starts[si] + s._lengths[si])
            s.network.set_segment_field(seg, "b_engineered", s.b[sl].copy())
        s = EvolvingChannelSolver(s.network, GRAVEL, Xi=0.1, width="fixed", floodplain_relief=0.0, resume=True)
    sec = s._section(s.h, s.z_f - s.z_t, s.b)
    supply = {}
    for si, seg in enumerate(s._segs[:2]):
        j = int(s._starts[si])
        supply[seg] = float(sec["Qc"][j] + sec["Qf"][j])
        s.network.set_Q_s_0(supply[seg], head=seg)
    return s, supply


def _steps(s, n, dt):
    parts = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for _ in range(n):
            s.evolve(1, dt * YR)
            parts.append(s.last_substeps)
    return parts


def test_a_held_mobile_confluence_at_its_supply_does_not_move():
    s, _ = _held()
    sec = s._section(s.h, s.z_f - s.z_t, s.b)
    ratio = s.h * sec["S"] / (GRAVEL.R * GRAVEL.D) / GRAVEL.tau_star_c
    assert np.all(ratio > 1.15)                         # every bed moves at the start
    zt, zf = s.z_t.copy(), s.z_f.copy()
    assert _steps(s, 3, 1.0) == [1, 1, 1]
    assert np.max(np.abs(s.z_t - zt)) < 1e-9
    assert np.max(np.abs(s.z_f - zf)) < 1e-9


def _lowered(dt, n):
    s, supply = _held()
    seg1 = s._segs[1]
    s.network.set_Q_s_0(0.9 * supply[seg1], head=seg1)
    H0 = (s.z_f - s.z_t).min()
    zt = s.z_t.copy()
    parts = _steps(s, n, dt)
    return s, zt, H0, parts


def test_a_lowered_supply_degrades_the_held_confluence_in_one_part_per_step():
    s, zt, H0, parts = _lowered(1.0, 5)
    assert parts == [1] * 5
    trib1 = slice(s._starts[1], s._starts[1] + s._lengths[1])
    assert np.all(s.z_t[trib1] < zt[trib1])            # tributary 1 lowered at every node
    assert s.z_t[s._starts[1]] - zt[s._starts[1]] < -0.05
    assert (s.z_f - s.z_t).min() >= H0 - 1e-9          # no bank lower than at the start


def test_the_lowered_supply_converges_at_first_order_in_the_length_of_the_step():
    """5 yr in steps of 1, 1/4 and 1/16 yr, each step in one part: the
    thalweg differs between the first two by 4 times as much as between the
    last two (measured 3.79; backward Euler), and by less than 3 % of its
    change (measured 0.0059 m of 0.219 m)."""
    a, zt, _, _ = _lowered(1.0, 5)
    b, _, _, pb = _lowered(0.25, 20)
    c, _, _, pc = _lowered(0.0625, 80)
    assert max(pb + pc) == 1
    d1 = np.max(np.abs(a.z_t - b.z_t))
    d2 = np.max(np.abs(b.z_t - c.z_t))
    assert 3.0 < d1 / d2 < 5.0
    assert d1 < 0.03 * np.max(np.abs(a.z_t - zt))
