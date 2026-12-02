"""Condition number of the Jacobian under the standard step (psi 0.5) at the
starting state of the sand river (supply x 2, Xi 0.1, banks 0.07 yr), by face
rule and step length; the centered form with face sections for reference
(shape_mode_forms.py holds the same numbers for face sections).
Columns: centered + section | step + section | step + centers a_u 0.5 |
step + centers a_u 1 | step + upwind2 kappa -1 | kappa 0 | kappa 1/3
Run: PYTHONPATH=../../src python upwind2_condition.py"""
import sys, warnings
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
warnings.simplefilter("ignore"); print(__doc__)
r = RIVERS["sand"]
def cond(dt_yr, form, rule, au=0.5, kappa=-1.0):
    s = EvolvingChannelSolver(net(r, 2.0), r["c"], Xi=0.1, k_w=k_w_for_widening_time(r, 0.07))
    s._energy_form, s._face_rule, s._face_upwind, s._face_kappa = form, rule, au, kappa
    n = s._n; s._closed = np.zeros(n, bool); s._closed_fixed = s._closed.copy(); old = (s.z_t, s.z_f, s.b)
    return np.linalg.cond(s._reduced(s.z_t.copy(), s.z_f.copy(), s.h.copy(), s.b.copy(), old, dt_yr * YR, True)[2].toarray())
print("\nstep [yr] | cen+sec   step+sec  cen 0.5   cen 1     k -1      k 0       k 1/3")
for dt in (0.01, 0.1, 0.25, 1.0, 5.0, 100.0):
    c = [cond(dt, "centered", "section"), cond(dt, "step", "section"), cond(dt, "step", "centers", 0.5),
         cond(dt, "step", "centers", 1.0), cond(dt, "step", "upwind2", kappa=-1.0),
         cond(dt, "step", "upwind2", kappa=0.0), cond(dt, "step", "upwind2", kappa=1 / 3)]
    print("%-9g | " % dt + "  ".join("%.2e" % v for v in c), flush=True)
