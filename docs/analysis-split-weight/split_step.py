"""
The split mode on coarse cells: the reach of lambda_check.py (gravel section, banks 0.5 m, slope of in-bank
Froude 0.3), 40 nodes 100 m apart, the valley 150 m wide above node 20 and 300 m from there on, normal flow
at depth y over the banks (Q set for the 300-m valley). Below the step, d_j = phi_j - phi_end. Printed for
two flows at psi 1/2 and with split_weight "fitted" (friction_fit None for both): d at nodes 20-26, the
ratio d_21 / d_20, the trapezoid's prediction (1 - r/2)/(1 + r/2) and exp(-r) with r = 100 / lam_E.
Run: PYTHONPATH=../../src:../../tests python split_step.py
"""
import warnings
import numpy as np
warnings.simplefilter("ignore")
import lambda_check as LC

n, dx = 40, 100.0
x = np.arange(n) * dx
B = np.where(np.arange(n) < 20, 150.0, LC.BV)
for debord in (False, True):
    for y in (0.03, 0.1, 0.3, 1.0):
        s0 = LC.make(x[:3], np.full(3, LC.BV), 1.0, debord)
        q = LC.section(s0, LC.H + y)
        r = dx / q["lamE"]
        print("Debord %s, y %.2f m: lam_E %.3f m, r %.2f; trapezoid ratio %.4f, exp(-r) %.3e" % (
            "on" if debord else "off", y, q["lamE"], r, (1 - r / 2) / (1 + r / 2), np.exp(-r)))
        for sw in (None, "fitted"):
            s = LC.make(x, B, q["Q"], debord)
            s.split_weight = sw
            o = s.solve_flow(stability_floor=None, friction_fit=None, store=False)
            d = o["floodplain_share"] - o["floodplain_share"][-1]
            print("   split_weight %-7s iterations %2d  d[20:27] %s  d21/d20 %.4f" % (
                sw, s.last_flow_iterations, np.array2string(d[20:27], precision=3, max_line_width=200),
                d[21] / d[20]))
