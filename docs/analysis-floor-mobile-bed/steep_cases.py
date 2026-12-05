"""
Mobile-bed reaches through and above critical flow, for A3 (Jacobian) and A4
(runs), built so that the stability floor acts on short cells.

held     the channel of the fixed-channel suite (tests/mixed_regime_cases.py):
         gravel D 30 mm, Q 100 m3/s, channel width 100 m held (width="fixed"),
         valley 300 m, banks 1 m above the thalweg at the start. Bed slope
         from ``slope_for_froude`` of that suite: Froude 1.3 (S 0.02073; normal
         depth 0.392 m, backwater length h / (kappa S) 5.7 m) and 0.7
         (S 0.00524, depth 0.593 m, Shields number 0.063: mobile; at 0.45 the
         bed of that channel does not move).
dynamic  a cobble river whose own width is a threshold channel: gravel D
         300 mm, Q 1,000 m3/s, width on its law (Xi 0.1, k_w 4.88e-4 m/(Pa s),
         the gravel tests' fast banks: at the widening time of 0.07 yr the width
         law has no balance on this bed), valley 5 times the closure's width at S 0.04, bed slope
         0.04 (closure: normal-flow Froude 1.37, depth 0.735 m, width 371 m,
         backwater length 5.5 m) or 0.01 (Froude 0.86, depth 2.94 m, width
         74 m, backwater length 88 m; at 0.004 the closure's channel is
         narrower than twice its depth and the width law has no balance).
Profiles ("shape"): "uniform" at the steep slope; "break" mild above x = L/2
and steep below; "jump" steep above and mild below. Reach of length L, nodes
DX apart, the last node DX above base level; normal flow at base level unless
``level`` (a water surface that many meters above the outlet node's normal
stage). Supply: ``supply`` times the closure's load at the head's slope and
held width (held) or at its own width (dynamic).
"""
import warnings

import numpy as np
from fluvtree.closures.gravel import GravelClosure
from fluvtree.processes import build_network
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
import mixed_regime_cases as C
from test_dynamic_against_base import YR

STEEP_HELD, MILD_HELD = C.slope_for_froude(1.3), C.slope_for_froude(0.7)
STEEP_DYN, MILD_DYN = 0.04, 0.01
COBBLE = GravelClosure(D=0.3)
GRAVEL = GravelClosure(D=0.03)
Q_HELD, Q_DYN = 100.0, 1000.0


def slopes(shape, x, L, steep, mild):
    if shape == "uniform":
        return np.full(x.size, steep)
    if shape == "break":
        return np.where(x < 0.5 * L, mild, steep)
    return np.where(x < 0.5 * L, steep, mild)


def make(kind, shape, dx, L, supply=1.0, level=None, banks=1.0, **opts):
    """The solver; ``opts`` are passed to its constructor (stability_floor,
    friction_fit, hydraulics_form); ``banks``: the held channel's bank height
    at the start [m]."""
    x = np.arange(0.0, L - 0.5 * dx, dx)
    xbl = L
    if kind == "held":
        S = slopes(shape, x, L, STEEP_HELD, MILD_HELD)
        c, b, Bv, H, Q = GRAVEL, 100.0, 300.0, banks, Q_HELD
    else:
        S = slopes(shape, x, L, STEEP_DYN, MILD_DYN)
        c, Q = COBBLE, Q_DYN
        Bv = 5.0 * float(c.channel_width(Q, STEEP_DYN))
    zf = np.cumsum((S * dx)[::-1])[::-1]           # the drop of the reach below each node

    def build(Qs0):
        nw = build_network([[]], [[]], x=[x], z=[zf], Q=[np.full(x.size, Q)], B=[np.full(x.size, Bv)],
                           x_bl=xbl, z_bl=0.0, water_surface_bl="normal", Q_s_0=Qs0)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            if kind == "held":
                nw.set_segment_field(0, "b_engineered", np.full(x.size, b))
                nw.set_segment_field(0, "thalweg", zf - H)
                return nw, EvolvingChannelSolver(nw, c, Xi=0.1, width="fixed", g=C.G, **opts)
            return nw, EvolvingChannelSolver(nw, c, Xi=0.1, k_w=4.88e-4, **opts)
    # supply: the head node's own load at the start (its section's channel and
    # floodplain loads), times ``supply``
    nw, s = build(1.0)
    sec = s._section(s.h, s.z_f - s.z_t, s.b)
    nw, s = build(supply * float(sec["Qc"][0] + sec["Qf"][0]))
    if level is not None:
        o = s._out
        nw.set_water_surface_bl(float(s.z_t[o] + s.h[o] + level))
    return s, x
