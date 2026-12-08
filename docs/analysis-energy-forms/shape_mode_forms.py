"""Companion to shape_mode.py: the condition number of the Jacobian at the
starting state of the sand river (supply x 2) for the centered form, the
standard step (psi 0.5) and the blend (w = 1), each with face sections (a_u 0.5),
by exchange Xi, bank time and step length; and the stiffness L s / e of the
energy equation along the direction the storage rows leave free at node 50
(shape_mode.py, Part 2), with the roots r of each form's recurrence in that
direction (delta[i+1] = r delta[i]) as predicted from L s / e = z:
  step      r = (1 - psi z) / (1 + (1 - psi) z), one root; its condition is at the outlet
  centered  r^2 + 2 z r - 1 = 0, two roots; conditions at the head and at the outlet
Run: PYTHONPATH=../../src python shape_mode_forms.py"""
import sys, warnings
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
warnings.simplefilter("ignore"); print(__doc__)
r = RIVERS["sand"]
def jac(Xi, Tw, dt_yr, form):
    s = EvolvingChannelSolver(net(r, 2.0), r["c"], Xi=Xi, k_w=k_w_for_widening_time(r, Tw))
    s._energy_form, s._energy_blend = form, 1.0
    n = s._n; s._closed = np.zeros(n, bool); s._closed_fixed = s._closed.copy(); old = (s.z_t, s.z_f, s.b)
    return s, s._reduced(s.z_t.copy(), s.z_f.copy(), s.h.copy(), s.b.copy(), old, dt_yr * YR, True)[2].toarray()
print("\nXi    banks [yr]  step [yr] | cond: centered   step       blend    |  L s / e   | step's root | centered's roots")
k = 50
for Xi, Tw in ((1.0, 1e-6), (1.0, 0.07), (0.1, 0.07)):
    for dt in (0.01, 0.1, 0.25, 1.0, 5.0, 100.0):
        s, J = jac(Xi, Tw, dt, "centered"); n = s._n; L = s._Ldown[k]; cols = [k, n + k, 2 * n + k]
        v = np.linalg.svd(J[[k, n + k]][:, cols])[2][-1]
        e, sl = (-J[2 * n + k - 1][cols]) @ v, (-J[2 * n + k][cols] / (2 * L)) @ v; z = L * sl / e
        c = [np.linalg.cond(J)] + [np.linalg.cond(jac(Xi, Tw, dt, f)[1]) for f in ("step", "blend")]
        print("%-4g  %-10g  %-9g | %.2e   %.2e   %.2e | %+9.2f | %+.3f      | %+.3f, %+.3f" % (
            Xi, Tw, dt, c[0], c[1], c[2], z, (1 - 0.5 * z) / (1 + 0.5 * z), -z + np.sqrt(z * z + 1), -z - np.sqrt(z * z + 1)), flush=True)
