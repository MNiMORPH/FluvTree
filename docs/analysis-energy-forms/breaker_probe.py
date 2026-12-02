"""The run that broke the standard step on 2026-11-28 (sand, supply x 2, Xi = 1,
banks of widening time 1e-6 yr, steps of 0.1 yr), one Newton solve at a time
(no halving), for a variant given as in forms_matrix.py (form, blend weight,
friction weight, face rule, upstream weight; environment HEAD_WEIGHT).
Printed per step: converged or not, iterations, residual; and at the first step
that fails, the first Newton step from the starting state: its largest entries
in z_t, z_f and h with their nodes, the first 8 entries of each, and the
condition number of the Jacobian (and of the default form's at the same state).
Run: PYTHONPATH=../../src python breaker_probe.py step 1 0.5 centers 0.5"""
import os, sys, warnings
import numpy as np
from scipy.sparse.linalg import spsolve
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
warnings.simplefilter("ignore")
form, wb, psi, rule, au = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), sys.argv[4], float(sys.argv[5])
r = RIVERS["sand"]; s = EvolvingChannelSolver(net(r, 2.0), r["c"], Xi=1.0, k_w=k_w_for_widening_time(r, 1e-6))
def setv(form, wb, psi, rule, au):
    s._energy_form, s._energy_blend, s._friction_weight, s._face_rule, s._face_upwind = form, wb, psi, rule, au
setv(form, wb, psi, rule, au)
if os.environ.get("HEAD_WEIGHT"): s._friction_weight_head = float(os.environ["HEAD_WEIGHT"])
print(__doc__); n = s._n; dt = 0.1 * YR
s._closed = np.zeros(n, bool); s._closed_fixed = s._closed.copy()
for k in range(14):
    zt, zf, h, b, ok, norm = s._newton(dt, 1e-6, 50)
    print("step %2d: converged %s, iterations %s, residual %.2e" % (k + 1, ok, s.last_iterations, norm))
    if not ok:
        old = (s.z_t, s.z_f, s.b)
        res, bb, J = s._reduced(s.z_t.copy(), s.z_f.copy(), s.h.copy(), s.b.copy(), old, dt, True)
        st = spsolve(J, -res)
        for nm, a in (("z_t", st[:n]), ("z_f", st[n:2*n]), ("h", st[2*n:])):
            print("  first Newton step in %-3s: largest %.3e m at node %d; nodes 0..7: %s" % (nm, np.max(np.abs(a)), int(np.argmax(np.abs(a))), " ".join("%+.2e" % v for v in a[:8])))
        print("  residual: whole %.2e (node %d), floodplain %.2e (node %d), energy %.2e (node %d)" % tuple(x for blk in (res[:n], res[n:2*n], res[2*n:]) for x in (np.max(np.abs(blk)), int(np.argmax(np.abs(blk))))))
        print("  condition number of J: %.2e" % np.linalg.cond(J.toarray()))
        sv = np.linalg.svd(J.toarray())[2][-1]
        print("  weakest direction (right singular vector), nodes 0..7: z_t %s | z_f %s | h %s" % tuple(" ".join("%+.2f" % v for v in sv[a*n:a*n+8]) for a in range(3)))
        setv("centered", 1, 0.5, "section", 0.5); J0 = s._reduced(s.z_t.copy(), s.z_f.copy(), s.h.copy(), s.b.copy(), old, dt, True)[2]
        print("  condition number of the default form's J at the same state: %.2e" % np.linalg.cond(J0.toarray()))
        break
    s.z_t, s.z_f, s.h, s.b = zt, zf, h, b; s._finish_step()
