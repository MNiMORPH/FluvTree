"""A small Y: two tributaries of N cells join a trunk of M cells (100 m), evolving channel at 8 Pa (Xi 0.00404, k_w 3.1491e-7,
k_n 1e-3, intermittency 0.0502), heads supplied at the capacity of their own slope, normal flow below the trunk.
TRUNK: "data" (the trunk's measured reach slope), "graded" (Q_s = k_Qs I Q S^p carries both tributaries' supplies), or "down"
(the measured trunk slope, the tributaries graded to share its capacity).
JUNCTION: "beds" (each tributary's bed meets the trunk's top node one cell up at its own slope) or "water" (and raised by the trunk's
normal depth less its own, so that the water surfaces meet). 10 steps of 1 yr, 19 of 10 yr; a log line per step.
Args: SP tag Q1 S1 Q2 S2 S_trunk_data TRUNK JUNCTION [N M]"""
import sys, time, warnings, numpy as np
SP, TAG = sys.argv[1], sys.argv[2]
Q1, S1, Q2, S2, ST = map(float, sys.argv[3:8]); TRUNK, JUNC = sys.argv[8], sys.argv[9]
N = int(sys.argv[10]) if len(sys.argv) > 10 else 5; M = int(sys.argv[11]) if len(sys.argv) > 11 else 5
sys.path.insert(0, SP + "/ft_dyn/src")
from fluvtree.closures.sand import SandClosure
from fluvtree.processes import build_network
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as E
YR, I, DX, BV = 3.15576e7, 0.0502, 100.0, 500.0
CL = SandClosure(D=0.3e-3, n=0.03, tau_crit_bank=8.0)
Qt = Q1 + Q2
cap = lambda Q, S: CL.k_Qs * I * Q * S ** CL.p
St = (cap(Q1, S1) + cap(Q2, S2)) / (CL.k_Qs * I * Qt)
St = St ** (1.0 / CL.p) if TRUNK == "graded" else ST
if TRUNK == "down":                     # the trunk keeps its measured slope; each tributary is graded to its share of the trunk's
    f = (cap(Q1, S1) + cap(Q2, S2)) and cap(Qt, ST) / (cap(Q1, S1) + cap(Q2, S2))   # capacity, in proportion to its own
    S1, S2 = [(f * cap(Q, S) / (CL.k_Qs * I * Q)) ** (1.0 / CL.p) for Q, S in ((Q1, S1), (Q2, S2))]
xt = N * DX + np.arange(M) * DX; zt = St * ((N + M) * DX - xt)            # trunk, x downstream; base level one cell below
def trib(S, Q):
    x = np.arange(N) * DX; z = zt[0] + S * (N * DX - x)
    if JUNC == "water":
        z = z + float(CL.flow_depth_fixed_width(Qt, St, CL.channel_width(Qt, St)) - CL.flow_depth_fixed_width(Q, S, CL.channel_width(Q, S)))
    return x, z
x1, z1 = trib(S1, Q1); x2, z2 = trib(S2, Q2)
net = build_network([[], [], [0, 1]], [[2], [2], []], x=[x1, x2, xt], z=[z1, z2, zt],
                    Q=[np.full(N, Q1), np.full(N, Q2), np.full(M, Qt)], B=[np.full(N, BV), np.full(N, BV), np.full(M, BV)],
                    S0=[S1, S2], x_bl=float((N + M) * DX), z_bl=0.0, water_surface_bl="normal")
warnings.simplefilter("ignore")
log = open(f"{SP}/wwdyn/ytests/{TAG}.log", "w")
def say(t): log.write(t + "\n"); log.flush()
try:
    s = E(net, CL, Xi=0.00404, k_w=3.1491e-07, k_n=1e-3, intermittency=I)
except Exception as e:
    say(f"{TAG}: BUILD FAILED {type(e).__name__}: {str(e)[:300]}"); raise SystemExit
sec = s._section(s.h, s.z_f - s.z_t, s.b); Qs = sec["Qc"] + sec["Qf"]
for si, seg in enumerate(s._segs[:2]):
    net.set_Q_s_0(float(Qs[int(s._starts[si])]), head=seg)
j0 = int(s._starts[2])
say(f"{TAG}: Q {Q1}+{Q2}={Qt:.2f} m3/s; S {S1} {S2} trunk {St:.5f} ({TRUNK}); junction {JUNC}; N {N} M {M}; start: arriving "
    f"{Qs[N-1] + Qs[2*N-1]:.4e}, trunk top capacity {Qs[j0]:.4e} m3/s (ratio {(Qs[N-1] + Qs[2*N-1]) / Qs[j0]:.2f}); "
    f"h trib ends {s.h[N-1]:.2f} {s.h[2*N-1]:.2f}, trunk top {s.h[j0]:.2f} m; b {s.b[N-1]:.1f} {s.b[2*N-1]:.1f} {s.b[j0]:.1f} m")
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
