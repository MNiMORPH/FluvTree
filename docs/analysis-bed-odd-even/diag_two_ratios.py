"""Two flows on the light Y. (1) At the end state of the two-flow modal one-step run (node 5 over
its banks, node 6 in bank, node 7 over), the flow's departure ratios A_8..A_6 (dh_{k-1}/dh_k, from
a 1-mm rise of node 9, diag_two_march.py) under: two flows modal (fit 10/3), two flows no fit,
two flows fit with depth_weight None refused in evolve so solve_flow only, divided exact, divided
section; with the floodplain share phi. (2) The t = 0 balance under two flows (modal): mean-bed
change over 0.1 yr from the t = 0 fluxes on the solved flow, nodes 5-9, against the divided channel
(diag_a_balance.py), and the channel's own rate (B/b times it where phi = 0).
Run: python diag_two_ratios.py
"""
import warnings
import numpy as np
from reach import YR
import beaver_y as Y
from diag_two_march import ratios, share
from diag_a_balance import balance
warnings.simplefilter("ignore")
np.set_printoptions(precision=4, suppress=True, linewidth=220)

if __name__ == "__main__":
    print(__doc__)
    net, s = Y.build("two")
    s._friction_fit, s.depth_weight = 10.0 / 3.0, "modal"
    s.evolve(1, 0.1 * YR)
    end = (s.z_t.copy(), s.z_f.copy(), s.b.copy(), s.h.copy())
    print("end state y 5-9 %s" % (s.h - s.z_f + s.z_t)[5:10])
    for parts, fit, dw, length in (("two", 10 / 3, "modal", None), ("two", None, None, None),
                                   ("two", 10 / 3, None, None),
                                   ("divided", 10 / 3, None, "exact"), ("divided", 10 / 3, None, "section")):
        net, t = Y.build(parts)
        t._friction_fit = fit
        if dw:
            t.depth_weight = dw
        if length:
            t._fit_length = length
        t.z_t, t.z_f, t.b, t.h = (a.copy() for a in end)
        r = ratios(t)
        try:
            ph = share(t)[5:10] if parts == "divided" else None
        except Exception:
            ph = None
        print("  %-7s fit %-5s %-6s %-8s A_9..6 %s" % (parts, fit and "10/3", dw, length, r))
    print("(2) t = 0 balance, mean-bed change over 0.1 yr from the t = 0 fluxes, nodes 5-9")
    for parts in ("divided", "two"):
        net, t = Y.build(parts)
        t._friction_fit = 10 / 3
        if parts == "two":
            t.depth_weight = "modal"
        o = t.solve_flow(stability_floor=None, friction_fit=10 / 3, store=True)
        r = balance(t, t.h.copy())
        print("  %-7s h 5-9 %s  dz_mean %s  channel x B/b %s" % (
            parts, t.h[5:10], r["dz_mean"][5:10], (r["dz_mean"] * t._Bn / t.b)[5:10]))
