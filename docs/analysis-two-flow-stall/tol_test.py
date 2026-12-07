"""
Is the stall a floor of precision in the floodplain energy row at the creek's head once its channel has
filled (bank 1 mm; residual stuck near 1.15e-6 m against tol 1e-6 m)? Same run as diag_settled.py (flow
settled at +0.5 m, two flows), evolved 3 steps of 1 yr at tol 1e-6 (as before), 3e-6 and 1e-5 m.
Printed: parts per step or the failure; the creek head's bank height and depth after each step.
Run: PYTHONPATH=../../src:../analysis-two-flow:../analysis-split-weight python tol_test.py
"""
import warnings
import numpy as np
warnings.simplefilter("ignore")
import y_test as Y

print(__doc__)
for tol in (1e-6, 3e-6, 1e-5):
    net, s = Y.setup("two", 0.5, None, None)
    s.solve_flow(stability_floor=None, friction_fit=None, store=True)
    out = []
    for k in range(3):
        try:
            s.evolve(1, Y.BY.YR, tol=tol)
            H = s.z_f - s.z_t
            out.append("step %d: %d parts, head bank %.4f m, depth %.4f m" % (k + 1, s.last_substeps, H[5], s.h[5]))
        except Exception as e:
            out.append("step %d FAILED at %s" % (k + 1, str(e)[60:110]))
            break
    print("tol %.0e: %s" % (tol, "; ".join(out)), flush=True)
