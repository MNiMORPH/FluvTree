"""A connected subset of the Whitewater reaches (a subtree) in the evolving-channel solver: heads supplied at their head section's
capacity at the start, normal flow below the subset's outlet reach. Same steps and log as runreach.py. Args: SP tag cat,cat,..."""
import sys, time, warnings, collections, numpy as np
SP, TAG, CATS = sys.argv[1], sys.argv[2], [int(c) for c in sys.argv[3].split(",")]
FP_CM = float(sys.argv[4]) if len(sys.argv) > 4 else 0.0     # floodplain_source [cm/yr], a stand-in for overbank fines
sys.path.insert(0, SP + "/ft_dyn/src"); sys.path.insert(0, SP + "/wwdyn")
import ww_model as wm, json
from fluvtree.closures.sand import SandClosure
from fluvtree.processes import build_network
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as E
YR = 3.15576e7; TAU, XI, KW, KN = 8.0, 0.00404, 3.1491e-07, 1e-3
CL = SandClosure(D=0.3e-3, n=0.03, tau_crit_bank=TAU)
_, order, idx, m = wm.make(SP + "/wwdyn/wwsand3.json")
to = {l["source"]: l["target"] for l in json.load(open(SP + "/wwdyn/wwsand3.json"))["links"]}
sub = [c for c in order if c in CATS]; k = {c: n for n, c in enumerate(sub)}
up = [[k[u] for u in sub if to[u] == c] for c in sub]
down = [[k[to[c]]] if to[c] in k else [] for c in sub]
out = [c for c in sub if to[c] not in k]; assert len(out) == 1, out
io = order.index(out[0]); xo, zo, So = m["x"][io], m["z"][io], m["S_reach"][io]; dx = float(xo[-1] - xo[-2])
g = lambda f: [m[f][order.index(c)].copy() for c in sub]
heads_S = [m["S_reach"][order.index(c)] for c in sub if not up[k[c]]]
net = build_network(up, down, x=g("x"), z=g("z"), Q=g("Q"), B=g("B"), S0=heads_S, x_bl=float(xo[-1] + dx),
                    z_bl=float(zo[-1] - So * dx), water_surface_bl="normal")
log = open(f"{SP}/wwdyn/reach_runs/{TAG}.log", "w")
def say(t): log.write(t + "\n"); log.flush()
warnings.simplefilter("ignore")
s = E(net, CL, Xi=XI, k_w=KW, k_n=KN, intermittency=wm.INTERMIT)
sec = s._section(s.h, s.z_f - s.z_t, s.b)
for seg in net.head_segments():
    si = s._segs.index(seg); j = int(s._starts[si]); net.set_Q_s_0(float(sec["Qc"][j] + sec["Qf"][j]), head=seg)
if FP_CM: net.set_floodplain_source(FP_CM / 100.0 / YR)
segof = np.concatenate([[sub[si]] * s._lengths[si] for si in range(len(sub))])
posof = np.concatenate([np.arange(s._lengths[si]) for si in range(len(sub))])
say(f"{TAG}: cats {sub}, {s._n} nodes; tau_c {TAU} Xi {XI} k_w {KW:.4e} k_n {KN}; floodplain_source {FP_CM} cm/yr; start b {s.b.min():.1f}-{s.b.max():.1f} m")
t_model = 0.0
for n_, dt in enumerate([1.0] * 10 + [10.0] * 10):
    zt0, b0 = s.z_t.copy(), s.b.copy(); t = time.time()
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        try:
            s.evolve(1, dt * YR); ok = "ok"
        except Exception as e:
            ok = f"FAILED {type(e).__name__}: {str(e)[:300]}"
    wc = collections.Counter(str(x.message)[:90] for x in w)
    t_model += dt
    dz = s.z_t - zt0; j = int(np.argmax(np.abs(dz))); jb = int(np.argmax(np.abs(s.b - b0)))
    say(f"step {n_+1} ({dt:g} yr, t {t_model:g} yr): {ok}; wall {time.time()-t:.1f} s; parts {s.last_substeps}; births {s.last_births}; "
        f"erased {s.last_erased}; supercritical {s.last_supercritical}; max |dz_t| {abs(dz[j]):.3f} m (sign {np.sign(dz[j]):+.0f}) at cat {segof[j]} node {posof[j]}; "
        f"max |db| {np.abs(s.b-b0).max():.2f} m at cat {segof[jb]} node {posof[jb]}; H min {np.min(s.z_f-s.z_t):.3f} m; warnings {dict(wc) if wc else '-'}")
    if ok != "ok":
        break
say("DONE")
