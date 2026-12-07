import sys, warnings, numpy as np
SP = sys.argv[1]; sys.path.insert(0, SP + "/ft_dyn/src"); sys.path.insert(0, SP + "/wwdyn")
import ww_model as wm
from fluvtree.closures.sand import SandClosure
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as E
YR = 3.15576e7; TAU = 8.0; XI = 0.00404
CL = SandClosure(D=0.3e-3, n=0.03, tau_crit_bank=TAU)
def build(k_w, k_n):
    net, order, idx, m = wm.make(SP + "/wwdyn/wwsand3.json"); net.set_normal_flow_bl()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return E(net, CL, Xi=XI, k_w=k_w, k_n=k_n, intermittency=wm.INTERMIT), order
ref, order = build(1.0, 1e-3)
Hh = ref.z_f - ref.z_t
kw = ref.b * Hh / (2 * 0.6 * ref.h * TAU * 10.0 * YR * wm.INTERMIT)
KW = float(np.median(kw))
print(f"tau_c {TAU} Pa: self-formed widths by reach:")
for si in range(len(order)):
    sl = slice(ref._starts[si], ref._starts[si] + ref._lengths[si])
    print(f"  cat {order[si]:>2}: b {ref.b[sl].min():5.1f}-{ref.b[sl].max():5.1f} m  h {np.median(ref.h[sl]):.2f} m")
print(f"k_w for T_w 10 yr (calendar) at the median node: {KW:.4e} m/(Pa s) (range {kw.min():.3e}-{kw.max():.3e})")
for kn in (1e-2, 3e-3, 1e-3):
    try:
        s, _ = build(KW, kn); r = s.b / ref.b
        print(f"k_n {kn:.0e}: width / self-formed, median {np.median(r):.3f} (min {r.min():.3f})")
    except ValueError as e:
        print(f"k_n {kn:.0e}: no equilibrium")
