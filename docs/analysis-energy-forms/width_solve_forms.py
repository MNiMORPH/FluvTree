"""The width over a step by its three forms, and the conditioning of the solve.
Condition number of the reduced Jacobian (unknowns z_t, z_f, h; the width on
its own law inside it) at the starting state of the sand river (supply x 2,
Xi 0.1, banks 0.07 yr), under the standard step.
Width forms: relax16 = the exponential approach to the balance of widening and
narrowing in 16 parts of the step (_width_relaxed, the default since
2026-11-29); relax1 = the same as one exponential over the whole step;
euler = the backward-Euler root of the width law (_width_relaxed = False).
Face rules: mean = law face at kappa 1 (the two cells beside the face);
three = law face at kappa 0 (three cells).
Run: PYTHONPATH=../../src python width_solve_forms.py"""
import sys, warnings
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
warnings.simplefilter("ignore"); print(__doc__)
r = RIVERS["sand"]
def cond(dt_yr, kappa, relaxed, parts):
    s = EvolvingChannelSolver(net(r, 2.0), r["c"], Xi=0.1, k_w=k_w_for_widening_time(r, 0.07))
    s._energy_form, s._face_rule, s._face_kappa = "step", "law", kappa
    s._width_relaxed, s._width_relax_parts = relaxed, parts
    n = s._n; s._closed = np.zeros(n, bool); s._closed_fixed = s._closed.copy(); old = (s.z_t, s.z_f, s.b)
    out = s._reduced(s.z_t.copy(), s.z_f.copy(), s.h.copy(), s.b.copy(), old, dt_yr * YR, True)
    return np.linalg.cond(out[2].toarray()) if out[2] is not None else np.nan
print("\n            mean of two cells                three cells")
print("step [yr] | relax16   relax1    euler      relax16   relax1    euler")
for dt in (0.01, 0.03, 0.1, 0.25, 1.0, 5.0, 25.0, 100.0):
    row = ["%.2e" % cond(dt, k, rel, m) for k in (1.0, 0.0)
           for rel, m in ((True, 16), (True, 1), (False, 1))]
    print("%-9g | " % dt + "  ".join(row[:3]) + "   " + "  ".join(row[3:]), flush=True)
