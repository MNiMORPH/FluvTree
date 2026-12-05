"""
Rounding of h_ref (the first, Q-ratio h_ref of scaled_depth_check.py): two steps on,
two with tributary 1 at f; thalweg, floodplain, width and depth of the iteration in eta
(h_ref as is, and rounded to a power of two: eta2) against the iteration in h: equal to
the bit, or the largest absolute difference [m]. Run from the repository root with
PYTHONPATH=src.
"""
import sys, warnings, numpy as np
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
import scaled_depth_check as C
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
warnings.simplefilter("ignore")
def h_ref_pow2(s):
    Q = s._Qn
    r = np.where(Q > 0, C.H0 * (Q / Q.max()) ** 0.6, 1.0)
    return 2.0 ** np.round(np.log2(r))
out = {}
for mode in ("h", "eta", "eta2"):
    if mode == "eta2":
        C.h_ref = h_ref_pow2; m = "eta"
    else:
        m = mode
    C.install(m)
    for f in (1.0, 1e-3):
        net = C.network(); s = EvolvingChannelSolver(net, C.GRAVEL, Xi=0.1, k_w=C.K_W)
        s.evolve(2, C.DT); C.set_trib(net, f); s.evolve(2, C.DT)
        out[mode, f] = np.concatenate([s.z_t, s.z_f, s.b, s.h])
for f in (1.0, 1e-3):
    for mode in ("eta", "eta2"):
        d = out[mode, f] - out["h", f]
        print(f, mode, "bit-identical" if out[mode, f].tobytes() == out["h", f].tobytes() else "max diff %.3e" % np.abs(d).max())
