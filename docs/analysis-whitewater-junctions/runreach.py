"""One Whitewater reach (one segment of the 9-link network) alone in the evolving-channel solver: head supply = the head section's
capacity at the start, normal flow at its outlet. 10 steps of 1 yr, then 10 of 10 yr; one log line per step, flushed (the log is the
checkpoint of what happened). Args: SP cat width_mode(dynamic|fixed)."""
import sys, time, warnings, collections, numpy as np
SP, CAT, MODE = sys.argv[1], int(sys.argv[2]), sys.argv[3]
sys.path.insert(0, SP + "/ft_dyn/src"); sys.path.insert(0, SP + "/wwdyn")
import ww_model as wm
from fluvtree.closures.sand import SandClosure
from fluvtree.processes import build_network
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as E
YR = 3.15576e7; TAU, XI, KW, KN = 8.0, 0.00404, 3.1491e-07, 1e-3
CL = SandClosure(D=0.3e-3, n=0.03, tau_crit_bank=TAU)
_, order, idx, m = wm.make(SP + "/wwdyn/wwsand3.json")
i = order.index(CAT)
x = m["x"][i].copy(); z = m["z"][i].copy(); Q = m["Q"][i].copy(); B = m["B"][i].copy(); S = m["S_reach"][i]
dx = float(x[-1] - x[-2])
net = build_network([[]], [[]], x=[x], z=[z], Q=[Q], B=[B], S0=S, x_bl=float(x[-1] + dx), z_bl=float(z[-1] - S * dx),
                    water_surface_bl="normal")
log = open(f"{SP}/wwdyn/reach_runs/cat{CAT}_{MODE}.log", "w")
def say(t): log.write(t + "\n"); log.flush()
warnings.simplefilter("ignore")
s = E(net, CL, Xi=XI, k_w=KW, k_n=KN, intermittency=wm.INTERMIT)
if MODE == "fixed":
    seg = s._segs[0]; s.network.set_segment_field(seg, "b_engineered", s.b.copy())
    s = E(s.network, CL, Xi=XI, width="fixed", resume=True, intermittency=wm.INTERMIT)
sec = s._section(s.h, s.z_f - s.z_t, s.b)
seg = s._segs[0]; net.set_Q_s_0(float(sec["Qc"][0] + sec["Qf"][0]), head=seg)
say(f"cat {CAT} {MODE}: {s._n} nodes, dx {dx:.1f} m, Q {Q.min():.2f}-{Q.max():.2f} m3/s, S {S:.5f}, B {B.min():.0f}-{B.max():.0f} m; "
    f"tau_c {TAU} Xi {XI} k_w {KW:.4e} k_n {KN}; start b {s.b.min():.1f}-{s.b.max():.1f} m, h {s.h.min():.2f}-{s.h.max():.2f} m, "
    f"head supply {float(sec['Qc'][0] + sec['Qf'][0]):.4e} m3/s")
t_model = 0.0
for k, dt in enumerate([1.0] * 10 + [10.0] * 10):
    zt0, b0 = s.z_t.copy(), s.b.copy(); t = time.time()
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        try:
            s.evolve(1, dt * YR); ok = "ok"
        except Exception as e:
            ok = f"FAILED {type(e).__name__}: {str(e)[:300]}"
    wc = collections.Counter(str(x.message)[:90] for x in w)
    t_model += dt
    dz = s.z_t - zt0; j = int(np.argmax(np.abs(dz)))
    say(f"step {k+1} ({dt:g} yr, t {t_model:g} yr): {ok}; wall {time.time()-t:.1f} s; parts {s.last_substeps}; births {s.last_births}; "
        f"erased {s.last_erased}; supercritical {s.last_supercritical}; max |dz_t| {abs(dz[j]):.3f} m (sign {np.sign(dz[j]):+.0f}) at node {j}/{s._n}; "
        f"max |db| {np.abs(s.b-b0).max():.2f} m; H {np.min(s.z_f-s.z_t):.3f}-{np.max(s.z_f-s.z_t):.3f} m; b {s.b.min():.1f}-{s.b.max():.1f} m; "
        f"warnings {dict(wc) if wc else '-'}")
    if ok != "ok":
        break
say("DONE")
