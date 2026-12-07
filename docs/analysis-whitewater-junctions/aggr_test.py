"""Can the evolving-channel model aggrade channel and floodplain together? One reach alone (8 Pa, k_w 3.1491e-7, k_n 1e-3), at
equilibrium supply for 10 yr, then twice that supply for 100 yr. Logs the mean rise of thalweg and floodplain, and bank height, each
step. Args: SP cat Xi factor."""
import sys, time, warnings, numpy as np
SP, CAT, XI, F = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4])
sys.path.insert(0, SP + "/ft_dyn/src"); sys.path.insert(0, SP + "/wwdyn")
import ww_model as wm
from fluvtree.closures.sand import SandClosure
from fluvtree.processes import build_network
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as E
YR = 3.15576e7
CL = SandClosure(D=0.3e-3, n=0.03, tau_crit_bank=8.0)
_, order, idx, m = wm.make(SP + "/wwdyn/wwsand3.json"); i = order.index(CAT)
x, z, Q, B, S = m["x"][i].copy(), m["z"][i].copy(), m["Q"][i].copy(), m["B"][i].copy(), m["S_reach"][i]; dx = float(x[-1] - x[-2])
net = build_network([[]], [[]], x=[x], z=[z], Q=[Q], B=[B], S0=S, x_bl=float(x[-1] + dx), z_bl=float(z[-1] - S * dx), water_surface_bl="normal")
warnings.simplefilter("ignore")
s = E(net, CL, Xi=XI, k_w=3.1491e-07, k_n=1e-3, intermittency=wm.INTERMIT)
sec = s._section(s.h, s.z_f - s.z_t, s.b); q0 = float(sec["Qc"][0] + sec["Qf"][0]); seg = s._segs[0]
net.set_Q_s_0(q0, head=seg)
log = open(f"{SP}/wwdyn/reach_runs/aggr_cat{CAT}_Xi{XI}_x{F}.log", "w")
def say(t): log.write(t + "\n"); log.flush()
zt0, zf0 = s.z_t.copy(), s.z_f.copy(); t = 0.0
say(f"cat {CAT}, Xi {XI}, supply x{F} after 10 yr; start H {np.median(s.z_f-s.z_t):.3f} m, h {np.median(s.h):.3f} m, b {np.median(s.b):.1f} m, B {np.median(B):.0f} m")
for k, dt in enumerate([1.0] * 10 + [2.0] * 50):
    if k == 10: net.set_Q_s_0(F * q0, head=seg)
    w = time.time()
    try:
        s.evolve(1, dt * YR); ok = "ok"
    except Exception as e:
        ok = f"FAILED {type(e).__name__}: {str(e)[:200]}"
    t += dt
    dzt, dzf = s.z_t - zt0, s.z_f - zf0
    say(f"t {t:5.0f} yr: {ok}; wall {time.time()-w:.1f} s; parts {s.last_substeps}; mean rise thalweg {dzt.mean():+.3f} m, floodplain {dzf.mean():+.3f} m; "
        f"upper third {dzt[:len(x)//3].mean():+.3f} / {dzf[:len(x)//3].mean():+.3f} m; H median {np.median(s.z_f-s.z_t):.3f} min {np.min(s.z_f-s.z_t):.3f} m; "
        f"b median {np.median(s.b):.1f} m; closed cells {int(np.sum(s.z_f-s.z_t<=0))}; erased {s.last_erased} births {s.last_births}")
    if ok != "ok": break
say("DONE")
