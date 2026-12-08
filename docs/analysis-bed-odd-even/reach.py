"""A lone uniform reach at Beaver Creek's discharge and slope (docs/analysis-two-flow/beaver_y.py:
Q = 5.93 m3/s, S = 0.00238, valley 500 m, the sand closure and coefficients of the light Y), in
normal flow at its outlet, its head supplied at its capacity: the solver's own start (resume=False,
bankfull at the width law's balance). Options: n nodes, cell length dx, slope S, discharge Q, banks
raised by `extra` [m] (the floodplain raised, the thalweg and the water kept), and a water level at
base level `rise` [m] above the outlet's normal water surface.
Helpers: oe_amp(v, nodes) the odd-even amplitude of v over nodes (least squares on a + b j + c (-1)^j)."""
import os, sys, warnings
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "src"))
sys.path.insert(0, os.path.join(HERE, "..", "analysis-two-flow"))
import beaver_y as Y
from fluvtree.processes import build_network
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as E

YR = 3.15576e7


def build(n=30, dx=100.0, S=Y.S2, Q=Y.Q2, extra=0.0, rise=None, fit=None, B=Y.BV, **kw):
    x = np.arange(n) * dx
    L = n * dx
    net = build_network([[]], [[]], x=[x], z=[S * (L - x)], Q=[np.full(n, Q)], B=[np.full(n, B)], S0=S,
                        x_bl=L, z_bl=0.0, water_surface_bl="normal")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = E(net, Y.CL, **Y.KW)
    seg = net.segment_ids[0]
    qs = Y.CL.k_Qs * Y.I * Q * S ** Y.CL.p
    if extra:
        net.set_segment_field(seg, "z", net.get_segment_field(seg, "z") + extra)
        net.set_z_bl(float(extra))
    net.set_Q_s_0(qs, head=seg)
    s = E(net, Y.CL, resume=True, friction_fit=fit, **Y.KW, **kw)
    if rise is not None:
        o = s._out
        net.set_water_surface_bl(float(s.z_t[o] + s.h[o] - S * dx + rise))
    return net, s


def oe_amp(v, nodes):
    j = np.asarray(nodes)
    A = np.column_stack([np.ones(j.size), j, (-1.0) ** j])
    c = np.linalg.lstsq(A, np.asarray(v)[j], rcond=None)[0]
    return float(c[2])
