"""AW's design (2026-12-07) on a small Y: a graded network whose starting state comes from a backwater march from base level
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
try:
    s = E(net, CL, resume=True, **KW)
except Exception as e:
    say(f"{TAG}: BUILD FAILED {type(e).__name__}: {str(e)[:300]}"); raise SystemExit
say(f"{TAG}: Q {Q1}+{Q2}={Qt:.2f} m3/s; graded {GRADE}: S {S1:.5f} {S2:.5f} trunk {St:.5f}; supplies {q1:.4e} {q2:.4e} m3/s; "
    f"b {b1:.1f} {b2:.1f} {bt:.1f} m; h {h1:.2f} {h2:.2f} {ht:.2f} m; bed step at the junction {zt1[-1] - St * DX - zt_t[0]:.3f} and "
    f"{zt2[-1] - St * DX - zt_t[0]:.3f} m above the trunk's slope")
t = 0.0; zt0 = s.z_t.copy()
for k, dt in enumerate([1.0] * 10 + [10.0] * 19):
    zp = s.z_t.copy(); w = time.time()
    try:
        s.evolve(1, dt * YR); ok = "ok"
    except Exception as e:
        ok = f"FAILED {type(e).__name__}: {str(e)[:200]}"
    t += dt; d = s.z_t - zp; j = int(np.argmax(np.abs(d)))
    say(f"t {t:4.0f} yr: {ok}; wall {time.time()-w:.1f} s; parts {s.last_substeps}; births {s.last_births} erased {s.last_erased}; "
        f"max |dz_t|/dt {abs(d[j])/dt*100:.2f} cm/yr (sign {np.sign(d[j]):+.0f}) at node {j}; total change max {np.abs(s.z_t-zt0).max():.3f} m; "
        f"H min {np.min(s.z_f-s.z_t):.3f} m")
    if ok != "ok": break
say("DONE")
