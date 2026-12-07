"""
Test of a lead: the two-flow evolve stalls because its first part starts from the old normal-flow depths,
exactly at bank top (y = 0) at every node, while the raised base level needs the flow over the banks.
If so, solving the flow alone first (solve_flow, two flows, no floor, no fit, store=True) and then
evolving should run. Also: the sigma columns of the coupled Jacobian at the start (bank top, K_f = 0).
Run: PYTHONPATH=../../src:../analysis-two-flow:../analysis-split-weight python settle_first.py
"""
import warnings
import numpy as np
warnings.simplefilter("ignore")
import y_test as Y

print(__doc__)
net, s = Y.setup("two", 0.5, None, None)
n = s._n
# the sigma columns at the start
s._check_two()
s._sig_now = s._sig_newton = s._sigma_start(s.h)
res, b, J = s._reduced(s.z_t.copy(), s.z_f.copy(), s.h.copy(), s.b.copy(), (s.z_t, s.z_f, s.b), Y.BY.YR, True)
J = J.tocsc()
cn = np.sqrt(np.asarray(J.multiply(J).sum(axis=0))).ravel()
print("start: y = h - H min/max %.2e %.2e; |column| of the sigma block: min %.3e max %.3e; of the depth block: min %.3e"
      % ((s.h - (s.z_f - s.z_t)).min(), (s.h - (s.z_f - s.z_t)).max(), cn[3 * n:].min(), cn[3 * n:].max(), cn[2 * n:3 * n].min()))
out = s.solve_flow(stability_floor=None, friction_fit=None, store=True)
print("flow alone at +0.5 m: converged; h %s" % np.array2string(out["h"], precision=3, max_line_width=200))
print("over-bank y %s" % np.array2string(out["h"] - (s.z_f - s.z_t), precision=3, max_line_width=200))
for k in range(3):
    try:
        s.evolve(1, Y.BY.YR)
        print("evolve step %d: parts %d" % (k + 1, s.last_substeps), flush=True)
    except Exception as e:
        print("evolve step %d FAILED: %s: %s" % (k + 1, type(e).__name__, str(e)[:150]))
        break
