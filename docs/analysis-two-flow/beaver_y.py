"""
The Beaver Y (docs/analysis-whitewater-junctions/ybw_flow_diag.py, arguments 93.63 0.00088 5.93 0.00238
0.00096 up; width mode "dynamic", the widths held by solve_flow): steady flow by the divided channel
and by two flows, at normal flow at base level and with the water level at base level raised, to see
whether the trunk's backwater reaches up the creek through its last node (node 9, about 1 cm over its
banks). Nodes 0-4 the larger tributary, 5-9 Beaver Creek, 10-14 the trunk.
Run: PYTHONPATH=../../src python beaver_y.py
"""
import sys, warnings
import numpy as np
warnings.simplefilter("ignore")
from fluvtree.closures.sand import SandClosure
from fluvtree.processes import build_network
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as E

Q1, S1, Q2, S2, ST, N, M = 93.63, 0.00088, 5.93, 0.00238, 0.00096, 5, 5
YR, I, DX, BV = 3.15576e7, 0.0502, 100.0, 500.0
KW = dict(Xi=0.00404, k_w=3.1491e-07, k_n=1e-3, intermittency=I,
          floodplain_relief=0.0)     # a flat floodplain, as when this analysis was made
CL = SandClosure(D=0.3e-3, n=0.03, tau_crit_bank=8.0)


def build(flow_parts="divided", Q1=Q1, S1=S1, Q2=Q2, S2=S2):
    """The Y of ybw_flow_diag.py (GRADE "up"; by default Beaver's arguments), its state handed to
    the solver."""
    Qt = Q1 + Q2
    cap = lambda Q, S: CL.k_Qs * I * Q * S ** CL.p
    slope = lambda Q, Qs: (Qs / (CL.k_Qs * I * Q)) ** (1.0 / CL.p)
    q1, q2 = cap(Q1, S1), cap(Q2, S2)
    St = slope(Qt, q1 + q2)

    def reach(Q, S):
        x = np.arange(5) * DX
        n = build_network([[]], [[]], x=[x], z=[S * (5 * DX - x)], Q=[np.full(5, Q)], B=[np.full(5, BV)], S0=S,
                          x_bl=5 * DX, z_bl=0.0, water_surface_bl="normal")
        s = E(n, CL, **KW)
        return float(s.b[2]), float(s.h[2])
    (b1, h1), (b2, h2), (bt, ht) = reach(Q1, S1), reach(Q2, S2), reach(Qt, St)
    xt = N * DX + np.arange(M) * DX
    zt_t = St * ((N + M) * DX - xt)
    ws_t = zt_t + ht

    def trib(S, h):
        x = np.arange(N) * DX
        ws = ws_t[0] + 0.5 * (S + St) * DX + S * ((N - 1) * DX - x)
        return x, ws - h
    x1, zt1 = trib(S1, h1)
    x2, zt2 = trib(S2, h2)
    net = build_network([[], [], [0, 1]], [[2], [2], []], x=[x1, x2, xt], z=[zt1 + h1, zt2 + h2, zt_t + ht],
                        Q=[np.full(N, Q1), np.full(N, Q2), np.full(M, Qt)],
                        B=[np.full(N, BV), np.full(N, BV), np.full(M, BV)],
                        S0=[S1, S2], x_bl=float((N + M) * DX), z_bl=float(ht), water_surface_bl="normal")
    for seg, zt, b, h, n in zip(net.segment_ids, (zt1, zt2, zt_t), (b1, b2, bt), (h1, h2, ht), (N, N, M)):
        net.set_segment_field(seg, "thalweg", zt.copy())
        net.set_segment_field(seg, "b", np.full(n, b))
        net.set_segment_field(seg, "h", np.full(n, h))
    for seg, q in zip(net.segment_ids[:2], (q1, q2)):
        net.set_Q_s_0(q, head=seg)
    return net, E(net, CL, resume=True, flow_parts=flow_parts, **KW)


def solve(flow_parts, rise, floor):
    net, s = build(flow_parts)
    if rise is not None:
        zt_bl = s.z_bl - (s.z_f - s.z_t)[s._out]
        net.set_water_surface_bl(float(s.z_t[s._out] + s.h[s._out] + rise))
    try:
        return s, s.solve_flow(stability_floor=floor, store=False)
    except RuntimeError as e:
        return s, None


if __name__ == "__main__":
    print(__doc__)
    runs = (("divided", 0.1), ("divided", None), ("two", None))
    base = {}
    for rise in (None, 0.1, 0.3, 0.6):
        print("water level at base level:", "normal flow" if rise is None
              else "%.1f m above the outlet node's normal water surface" % rise)
        for parts, floor in runs:
            s, o = solve(parts, rise, floor)
            tag = "%-7s floor %-4s" % (parts, floor)
            if o is None:
                print("  %s FAILED to converge" % tag)
                continue
            ws = o["water_surface"]
            H = s.z_f - s.z_t
            line = "  %s ws nodes 5-10 [m] %s | over bank at 9 %.4f m | Fr_c, Fr_f at 9 %.3f %.3f" % (
                tag, np.array2string(ws[5:11], precision=4), o["h"][9] - H[9], o["froude_channel"][9],
                o["froude_floodplain"][9])
            if "floodplain_share" in o:
                line += " | phi at 9 %.4f" % o["floodplain_share"][9]
            print(line)
            if rise is None:
                base[(parts, floor)] = ws
            else:
                d = ws - base[(parts, floor)]
                print("      rise of the water surface, nodes 5-10 [m] %s" % np.array2string(d[5:11], precision=4))
