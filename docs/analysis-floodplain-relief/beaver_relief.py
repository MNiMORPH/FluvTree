"""Does floodplain relief remove the bank-top false control of the divided method at the
Beaver Creek junction? The small Y of docs/analysis-whitewater-junctions/ybw_flow_diag.py
with its arguments 93.63 0.00088 5.93 0.00238 0.00096 up (trunk-side tributary Q 93.63 at
S 0.00088, Beaver Creek Q 5.93 at S 0.00238, trunk S 0.00096, graded up; N = M = 5), its state
built exactly as there and handed to the solver (resume=True), with a floodplain relief
given to the constructor (the beds, banks and widths are the same for every relief).

Part 1, one section (the Beaver Creek junction node: b 15.0 m, bank 0.427 m, valley 500 m,
Q 5.93 m3/s): dE/dh of the solver's specific energy (all of the velocity head, the divided
section's coefficient; ``_floor_raw``) by central differences of 1e-6 m, at depths over the
bank top y from -0.25 to +0.4 m; and the least dE/dh with the y where it lies.
Part 2, the flow solve on the Y by three methods: "floor" (solve_flow's defaults: floor 0.1,
fitted weight 10/3), "nofloor" (fitted weight, no floor), "two" (two flows, fitted weight):
at the Beaver node (9) the depth, the depth over the bank top, the Froude numbers of channel
and floodplain (each of its own flow) and the solver's flags.
Run from the worktree root."""
import os
import sys
import warnings

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "src"))
from fluvtree.closures.sand import SandClosure                           # noqa: E402
from fluvtree.processes import build_network                             # noqa: E402
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as E  # noqa: E402

warnings.simplefilter("ignore")
Q1, S1, Q2, S2, ST, GRADE, N, M = 93.63, 0.00088, 5.93, 0.00238, 0.00096, "up", 5, 5
YR, I, DX, BV = 3.15576e7, 0.0502, 100.0, 500.0
KW = dict(Xi=0.00404, k_w=3.1491e-07, k_n=1e-3, intermittency=I)
CL = SandClosure(D=0.3e-3, n=0.03, tau_crit_bank=8.0)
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


def network():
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
    return net


RELIEFS = (0.0, 0.02, 0.05, 0.1, 0.2)
if __name__ == "__main__":
    print(__doc__)
    j = 9
    print("Part 1: dE/dh at the Beaver node's section")
    ys = np.concatenate([np.linspace(-0.25, -0.01, 25), [-0.005, -0.002, 0.0005, 0.002, 0.005, 0.01, 0.02, 0.05,
                                                         0.1, 0.2, 0.4]])
    fine = np.linspace(-0.3, 0.4, 7001)
    print("%7s " % "y [m]" + " ".join("s=%-6g" % r for r in RELIEFS))
    rows, least = [], []
    for rel in RELIEFS:
        s = E(network(), CL, resume=True, _floodplain_relief=rel, **KW)
        H, b, Q, B = (np.array([v]) for v in (s.z_f[j] - s.z_t[j], s.b[j], s._Qn[j], s._Bn[j]))

        def E_of(hh):
            hh = np.atleast_1d(hh)
            o = np.ones_like(hh)
            sec = s._section(hh, H * o, b * o, Q=Q * o, B=B * o, rouse=False)
            return sec["E"]
        dE = lambda hh: (E_of(hh + 1e-6) - E_of(hh - 1e-6)) / 2e-6
        rows.append(dE(H[0] + ys))
        d = dE(H[0] + fine)
        Ef = E_of(H[0] + fine)
        low = np.flatnonzero((Ef[1:-1] < Ef[:-2]) & (Ef[1:-1] <= Ef[2:])) + 1      # local minima of E
        neg = fine[d < 0]
        runs = np.split(neg, np.flatnonzero(np.diff(neg) > 1.5e-4) + 1) if neg.size else []
        least.append(([(fine[k], Ef[k]) for k in low], [(r[0], r[-1]) for r in runs]))
    for i, y in enumerate(ys):
        print("%7.4f " % y + " ".join("%8.3f" % r[i] for r in rows))
    print("local minima of E (y from -0.3 to 0.4 m in steps of 0.1 mm; the channel's critical depth is"
          " y = %+.4f m), and the ranges of y where dE/dh < 0:" % (((5.93 / 15.0) ** 2 / s.g) ** (1 / 3.0) - H[0]))
    for rel, (mins, runs) in zip(RELIEFS, least):
        print("  relief %.2f m: minima at y = %s; dE/dh < 0 over %s" % (
            rel, ", ".join("%+.4f (E %.5f m)" % m for m in mins) or "none",
            ", ".join("%+.4f to %+.4f" % r for r in runs) or "none"))
    print("\nPart 2: the flow solve on the Y")
    for rel in RELIEFS:
        for method, floor, parts in (("floor", 0.1, "divided"), ("nofloor", None, "divided"), ("two", None, "two")):
            s = E(network(), CL, resume=True, _floodplain_relief=rel, flow_parts=parts, **KW)
            try:
                r = s.solve_flow(stability_floor=floor, store=False)
                H = s.z_f - s.z_t
                print("  relief %.2f %-8s node 9: h %.4f m, over the bank %+.4f m, Fr channel %.3f, floodplain %.3f, "
                      "supercritical nodes %s, floored nodes %s" % (
                          rel, method, r["h"][j], r["h"][j] - H[j], r["froude_channel"][j], r["froude_floodplain"][j],
                          list(np.flatnonzero(r["supercritical"])), list(np.flatnonzero(r["floored"]))))
            except Exception as e:                    # noqa: BLE001  (a measurement: report it)
                print("  relief %.2f %-8s FAILED %s: %s" % (rel, method, type(e).__name__, str(e)[:200]))
