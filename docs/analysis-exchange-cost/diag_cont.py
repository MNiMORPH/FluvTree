"""Continuation in the strength of the exchange's terms (a factor lam on T_c and T_f, by a wrapper of
_exchange_two; nothing in src), each solve from the last, on the light Y (level junction, +0.5 m, fit
None, split None): does a root exist at lam = 1, and where does the solve stop?
Run: PYTHONPATH=../../src:../analysis-two-flow:../analysis-creek-backflow python diag_cont.py [terms] [case rise]"""
import sys, warnings
import numpy as np
warnings.simplefilter("ignore")
import measure as M
from fluvtree.solvers.evolving_channel import _Fwd
terms = tuple(sys.argv[1].split(",")) if len(sys.argv) > 1 else ("route",)
case = sys.argv[2] if len(sys.argv) > 2 else "level"
rise = float(sys.argv[3]) if len(sys.argv) > 3 else 0.5
s = M.make(case, rise, None, None, True)
s._exchange_terms = terms
orig = s._exchange_two
lam = [0.0]
def scaled(*a):
    Tc, Tf = orig(*a)
    return _Fwd(lam[0] * Tc.v, lam[0] * Tc.d), _Fwd(lam[0] * Tf.v, lam[0] * Tf.d)
s._exchange_two = scaled
H = s.z_f - s.z_t
for l in (0.0, 1e-3, 3e-3, 0.01, 0.03, 0.1, 0.2, 0.3, 0.5, 0.7, 1.0):
    lam[0] = l
    try:
        o = s.solve_flow(stability_floor=None, friction_fit=None, store=True)
    except RuntimeError as e:
        print("lam %.3f FAILED" % l)
        break
    phi = o["floodplain_share"]
    print("lam %.3f it %3d | y 5-9 %s | phi 5-9 %s | phi9 %.3f max phi %.3f min Qc %+.3f" % (
        l, s.last_flow_iterations, np.array2string(o["h"][5:10] - H[5:10], precision=4),
        np.array2string(phi[5:10], precision=3), phi[9], phi[s._Qn > 0].max(),
        o["discharge_channel"][s._Qn > 0].min()), flush=True)
