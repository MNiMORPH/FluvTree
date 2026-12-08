"""(Main session, 2026-12-07: ybw_flow.py with a diagnostic of each junction node's section added at the end;
run on the current feature/dynamic-width code: SP/ft_dyn/src linked to its src.)
AW's design (2026-12-07) on a small Y: a graded network whose starting state comes from a backwater march from base level
upstream. Each reach is graded to its share of the sand (GRADE "down": the trunk keeps its measured slope and the tributaries share
its capacity; "up": the tributaries keep theirs and the trunk is steepened to carry both), and runs at the width law's balance in
normal flow at that slope (taken from the solver on a uniform reach). The water surface is marched from base level upstream, through
the junction, along each reach's slope; each node's bed is one equilibrium depth below it, so the beds step at the junction and the
water surfaces meet. The state is handed to the solver (resume=True). Same steps and log as ytest.py.
Args: SP tag Q1 S1 Q2 S2 S_trunk GRADE [N M]"""
import sys, time, warnings, numpy as np
SP, TAG = sys.argv[1], sys.argv[2]
Q1, S1, Q2, S2, ST = map(float, sys.argv[3:8]); GRADE = sys.argv[8]
N = int(sys.argv[9]) if len(sys.argv) > 9 else 5; M = int(sys.argv[10]) if len(sys.argv) > 10 else 5
sys.path.insert(0, SP + "/ft_dyn/src")
from fluvtree.closures.sand import SandClosure
from fluvtree.processes import build_network
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as E
YR, I, DX, BV = 3.15576e7, 0.0502, 100.0, 500.0
KW = dict(Xi=0.00404, k_w=3.1491e-07, k_n=1e-3, intermittency=I)
CL = SandClosure(D=0.3e-3, n=0.03, tau_crit_bank=8.0)
warnings.simplefilter("ignore")
Qt = Q1 + Q2
cap = lambda Q, S: CL.k_Qs * I * Q * S ** CL.p
slope = lambda Q, Qs: (Qs / (CL.k_Qs * I * Q)) ** (1.0 / CL.p)
if GRADE == "down":
    f = cap(Qt, ST) / (cap(Q1, S1) + cap(Q2, S2)); q1, q2 = f * cap(Q1, S1), f * cap(Q2, S2)
    S1, S2, St = slope(Q1, q1), slope(Q2, q2), ST
else:
    q1, q2 = cap(Q1, S1), cap(Q2, S2); St = slope(Qt, q1 + q2)
def reach(Q, S):                       # the width law's balance in normal flow on a uniform reach of this Q and S
    x = np.arange(5) * DX
    n = build_network([[]], [[]], x=[x], z=[S * (5 * DX - x)], Q=[np.full(5, Q)], B=[np.full(5, BV)], S0=S, x_bl=5 * DX, z_bl=0.0,
                      water_surface_bl="normal")
    s = E(n, CL, **KW); return float(s.b[2]), float(s.h[2])
(b1, h1), (b2, h2), (bt, ht) = reach(Q1, S1), reach(Q2, S2), reach(Qt, St)
xt = N * DX + np.arange(M) * DX
zt_t = St * ((N + M) * DX - xt); ws_t = zt_t + ht                      # trunk: normal flow, base level (bed 0) one cell below
def trib(S, h):
    x = np.arange(N) * DX
    ws = ws_t[0] + 0.5 * (S + St) * DX + S * ((N - 1) * DX - x)        # water surface marched up from the trunk's top node
    return x, ws - h
x1, zt1 = trib(S1, h1); x2, zt2 = trib(S2, h2)
net = build_network([[], [], [0, 1]], [[2], [2], []], x=[x1, x2, xt], z=[zt1 + h1, zt2 + h2, zt_t + ht],
                    Q=[np.full(N, Q1), np.full(N, Q2), np.full(M, Qt)], B=[np.full(N, BV), np.full(N, BV), np.full(M, BV)],
                    S0=[S1, S2], x_bl=float((N + M) * DX), z_bl=float(ht), water_surface_bl="normal")   # z_bl is the floodplain at base level
for seg, zt, b, h, n in zip(net.segment_ids, (zt1, zt2, zt_t), (b1, b2, bt), (h1, h2, ht), (N, N, M)):
    net.set_segment_field(seg, "thalweg", zt.copy()); net.set_segment_field(seg, "b", np.full(n, b)); net.set_segment_field(seg, "h", np.full(n, h))
for seg, q in zip(net.segment_ids[:2], (q1, q2)):
    net.set_Q_s_0(q, head=seg)
log = open(f"{SP}/wwdyn/ytests/{TAG}.log", "w")
def say(t): log.write(t + "\n"); log.flush()
s = E(net, CL, resume=True, **KW)
import time; t = time.time()
try:
    r = s.solve_flow()
    h = np.asarray(r["h"]) if isinstance(r, dict) and "h" in r else s.h
    print(f"flow solve: {time.time()-t:.1f} s; keys {sorted(r.keys())[:12] if isinstance(r, dict) else type(r)}")
    for k in ("h", "froude", "friction_slope", "supercritical"):
        if isinstance(r, dict) and k in r: print(k, np.round(np.asarray(r[k], float), 4))
    print("start h", np.round(s.h, 3)); print("thalweg", np.round(s.z_t, 3)); print("floodplain", np.round(s.z_f, 3))
    import numpy as _n
    H = s.z_f - s.z_t; hh = _n.asarray(r["h"])
    for j in (8, 9, 10, 11, 14):
        sec = s._flow(hh[j:j+1], _n.maximum(H[j:j+1], 0), s.b[j:j+1], s._Qn[j:j+1], s._Bn[j:j+1])
        W, y, Ac, Rc, Kc, Af, Rf, Kf = [_n.asarray(v).ravel()[0] for v in sec]
        print("node %d: Q %.2f b %.1f B %.0f H %.3f h %.3f over-bank %.3f m; Fr channel-only Q/(b h)/sqrt(g h) %.2f; Fr as returned %.2f; floodplain area %.2f m2" % (j, s._Qn[j], s.b[j], s._Bn[j], H[j], hh[j], y, s._Qn[j]/(s.b[j]*hh[j])/_n.sqrt(9.81*hh[j]), r["froude"][j], Af))
except Exception as e:
    print("flow solve FAILED", type(e).__name__, str(e)[:400])
