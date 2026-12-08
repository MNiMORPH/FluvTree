"""Is the near-singular Jacobian of the standard step with a two-cell mean at
the face a matter of the width, of the depth, or of both? Condition number of
the reduced Jacobian (unknowns z_t, z_f, h; the width follows its own law
inside it) at the starting state of the sand river (supply x 2, Xi 0.1), with
the banks responding in 0.07 yr and with the width all but frozen (k_w and
k_n both divided by 1e8, which keeps the width they balance at).
Columns: step + centers a_u 0.5 (mean of the two cells' loads) | step + law
kappa 1 (law at the mean of the two cells) | step + law kappa 0 | centered +
section (the default), each for banks 0.07 yr and for a frozen width.
Run: PYTHONPATH=../../src python width_or_depth.py"""
import sys, warnings
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
warnings.simplefilter("ignore"); print(__doc__)
r = RIVERS["sand"]; SLOW = 1e8
def cond(dt_yr, form, rule, frozen, au=0.5, kappa=0.0):
    kw = dict(k_w=k_w_for_widening_time(r, 0.07))
    if frozen:
        kw = dict(k_w=kw["k_w"] / SLOW, k_n=8.0 * 0.1 / SLOW)
    s = EvolvingChannelSolver(net(r, 2.0), r["c"], Xi=0.1, **kw)
    s._energy_form, s._face_rule, s._face_upwind, s._face_kappa = form, rule, au, kappa
    n = s._n; s._closed = np.zeros(n, bool); s._closed_fixed = s._closed.copy(); old = (s.z_t, s.z_f, s.b)
    return np.linalg.cond(s._reduced(s.z_t.copy(), s.z_f.copy(), s.h.copy(), s.b.copy(), old, dt_yr * YR, True)[2].toarray())
cases = (("step", "centers", dict(au=0.5)), ("step", "law", dict(kappa=1.0)),
         ("step", "law", dict(kappa=0.0)), ("centered", "section", {}))
print("\n            mean of loads        law, kappa 1         law, kappa 0         default")
print("step [yr] | banks     frozen     banks     frozen     banks     frozen     banks     frozen")
for dt in (0.01, 0.1, 0.25, 1.0, 5.0, 100.0):
    row = []
    for form, rule, kw in cases:
        for frozen in (False, True):
            row.append("%.2e" % cond(dt, form, rule, frozen, **kw))
    print("%-9g | " % dt + "  ".join(row), flush=True)
