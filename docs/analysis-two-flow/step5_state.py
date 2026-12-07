"""The state before the fifth step after the cut (step5.py, f = 1e-3), two flows: the supercritical cell(s), each
part's Froude number of the state's split, depth over the banks, floodplain share, and whether the cell has a channel.
Run: PYTHONPATH=../../src:../analysis-small-discharge python step5_state.py"""
import warnings, numpy as np
warnings.simplefilter("ignore")
import zero_discharge_check as Z
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
print(__doc__)
net = Z.network()
s = EvolvingChannelSolver(net, Z.GRAVEL, Xi=0.1, k_w=Z.K_W, flow_parts="two")
s.evolve(2, Z.DT); Z.set_trib(net, 1e-3)
for k in range(4):
    s.evolve(1, Z.DT)
H = s.z_f - s.z_t
Fc, Ff = s._froude_parts(s.h, H, s.b, s._sig)
p = s._parts_two(s.h, s._sig, np.maximum(H, 0), s.b, s._Qn, s._Bn)
seg = np.concatenate([np.full(L, i) for i, L in enumerate(s._lengths)]); pos = np.concatenate([np.arange(L) for L in s._lengths])
print(" node seg idx  Q [m3/s]   H [m]   y [m]   b [m]  channel  phi     Fr_c   Fr_f")
for j in sorted(set(np.flatnonzero((Fc > 0.8) | (Ff > 0.8))) | set(np.flatnonzero((Fc > 1) | (Ff > 1)))):
    print("%5d %3d %3d %9.4g %7.3f %7.3f %7.2f  %-7s %6.3f %6.3f %6.3f" % (j, seg[j], pos[j], s._Qn[j], H[j], p["y"][j], s.b[j],
          not s._closed[j], p["Qf"][j] / s._Qn[j] if s._Qn[j] > 0 else 0, Fc[j], Ff[j]))
