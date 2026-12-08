"""A failing solve at relief 0.1 m (even, p 0, cost on): Beaver Creek alone, base level +0.75 m, fit 10/3,
the solver's start (measure_r0.1_even_p0.out). Newton's largest residual by iteration and its row, and at
the last state each node's water over the bank top, wetted share F, and phi, with each reach's dQ.
Run: PYTHONPATH=../../src:../analysis-two-flow:../analysis-creek-backflow:../analysis-exchange-cost \
     python diag_fail.py [case rise fit split]"""
import sys, warnings
import numpy as np
warnings.simplefilter("ignore")
sys.argv = [sys.argv[0], "0.1", "even", "0"] + sys.argv[1:]
import measure_relief as R
case = sys.argv[4] if len(sys.argv) > 4 else "alone"
rise = float(sys.argv[5]) if len(sys.argv) > 5 else 0.75
fit = {"None": None, "10/3": 10 / 3}[sys.argv[6] if len(sys.argv) > 6 else "10/3"]
split = None if len(sys.argv) <= 7 or sys.argv[7] == "None" else sys.argv[7]
s = R.make(case, rise, split, None, True)
log = []
orig = s._energy_rows_two
def rows(zt, zf, h, sig, b, partials=False):
    G, J = orig(zt, zf, h, sig, b, partials)
    if partials:
        log.append((np.max(np.abs(G)), int(np.argmax(np.abs(G))), h.copy(), sig.copy()))
    return G, J
s._energy_rows_two = rows
try:
    s.solve_flow(stability_floor=None, friction_fit=fit, store=False)
    print("converged")
except RuntimeError as e:
    print(e)
n = s._n
for it, (nm, k, h, sig) in enumerate(log):
    if it < 12 or it % 20 == 0 or it > len(log) - 6:
        print("it %3d max|G| %.3e row %s%d" % (it, nm, "c" if k < n else "f", k % n))
nm, k, h, sig = log[-1]
Hp = np.maximum(s.z_f - s.z_t, 0.0)
_, F = s._bands(h - Hp)[:2]
p = s._parts_two(h, sig, Hp, s.b, s._Qn, s._Bn)
print("node  over bank top [m]   F        phi")
for j in range(n):
    print("%3d   %+.4f            %.4f   %.4f" % (j, h[j] - Hp[j], F[j], p["Qf"][j] / s._Qn[j]))
i = s._inn
print("dQ by reach:", np.round(s._q_share[i] * p["Qf"][s._down[i]] - p["Qf"][i], 3))
