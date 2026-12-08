"""Diagnostic (a): the light Beaver Y's balance at t = 0. Per node (4-9: the larger tributary's
last node, then Beaver Creek's five), the transport capacity of the node's own section, the flux
leaving by the face below, what arrives, the net (leaving less arriving), and the rate of change
of the cell's mean bed that the net gives over 0.1 yr (-net dt / ((1 - lambda) B L)), under three
flows on the same bed:
  "start"  the depth the Y is handed (each reach's own normal depth; no backwater from the trunk);
  "solved" the steady flow solved on the Y (the trunk's backwater felt), with the options of evolve;
  "lone"   Beaver Creek alone, its five nodes, normal flow at its outlet.
Run: python diag_a_balance.py
"""
import os, sys, warnings
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(HERE, "..", "..")
sys.path.insert(0, os.path.join(R, "src")); sys.path.insert(0, os.path.join(R, "docs", "analysis-two-flow"))
warnings.simplefilter("ignore")
import beaver_y as Y
from fluvtree.processes import build_network
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as E
np.set_printoptions(precision=4, suppress=True, linewidth=200)
YR = 3.15576e7
DT = 0.1 * YR


def balance(s, h):
    s._closed = (s.z_f - s.z_t) <= 0
    s._closed_fixed = s._closed.copy()
    zt, zf, b = s.z_t.copy(), s.z_f.copy(), s.b.copy()
    b = s._width(h, zf - zt, b, b, DT)
    sec = s._section(h, zf - zt, b)
    Sf = s._face_slope(zt, sec)
    sf, _ = s._faces(h, zf - zt, b, sec, Sf)
    a = s._arriving(sf, sec["share"])
    leave = sf["Qc"] + sf["Qf"]
    net = leave - a["Q_in"]
    rate = -net * DT / ((1.0 - s.lambda_p) * s._Bn * s._Lcell)
    return dict(cap=sec["Qc"] + sec["Qf"], leave=leave, arrive=a["Q_in"], net=net, dz_mean=rate,
                h=h, S=sec["S"], ws=zt + h)


def show(tag, r, nodes):
    print(tag)
    for k in ("h", "ws", "S", "cap", "leave", "arrive", "net", "dz_mean"):
        print("  %-8s %s" % (k, np.array2string(r[k][nodes], precision=5 if k in ("S",) else 4)))


if __name__ == "__main__":
    print(__doc__)
    for fit in (None, 10.0 / 3.0):
        print("=" * 30, "divided, friction_fit", fit)
        net, s = Y.build("divided")
        s._friction_fit = fit
        nodes = np.arange(4, 10)
        print("supply at the heads [m3/s]: %s" % s._supply[[0, 5]])
        show("start (each reach's own normal depth):", balance(s, s.h.copy()), nodes)
        o = s.solve_flow(stability_floor=None, friction_fit=fit, store=False)
        show("solved on the Y (trunk's backwater felt):", balance(s, o["h"]), nodes)
        print("  depth solved - start: %s" % np.array2string((o["h"] - s.h)[nodes], precision=4))
        # Beaver Creek alone
        n2, s2 = Y.build("divided")
        x = np.arange(5) * Y.DX
        zt = s.z_t[5:10]
        zf = s.z_f[5:10]
        lone = build_network([[]], [[]], x=[x], z=[zf.copy()], Q=[np.full(5, Y.Q2)], B=[np.full(5, Y.BV)],
                             S0=Y.S2, x_bl=5 * Y.DX, z_bl=float(zf[-1] - Y.S2 * Y.DX), water_surface_bl="normal")
        lone.set_segment_field(lone.segment_ids[0], "thalweg", zt.copy())
        lone.set_segment_field(lone.segment_ids[0], "b", s.b[5:10].copy())
        lone.set_segment_field(lone.segment_ids[0], "h", s.h[5:10].copy())
        lone.set_Q_s_0(float(s._supply[5]), head=lone.segment_ids[0])
        s3 = E(lone, Y.CL, resume=True, **Y.KW)
        s3._friction_fit = fit
        o3 = s3.solve_flow(stability_floor=None, friction_fit=fit, store=False)
        r3 = balance(s3, o3["h"])
        show("lone Beaver Creek, normal flow at its outlet (nodes 0-4 = Y's 5-9):",
             {k: np.concatenate([[np.nan], v]) for k, v in r3.items()}, np.arange(6))
