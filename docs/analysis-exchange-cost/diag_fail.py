"""Why the light Y (level junction, +0.5 m, fit None, split None, the solver's start) does not converge
with the exchange cost: Newton's residual by iteration and the row that holds it, and at the last state
the reaches' crossing discharge dQ and which terms act.
Run: PYTHONPATH=../../src:../analysis-two-flow:../analysis-creek-backflow python diag_fail.py [terms]"""
import sys, warnings
import numpy as np
warnings.simplefilter("ignore")
import measure as M
terms = tuple(sys.argv[1].split(",")) if len(sys.argv) > 1 else ("head", "route")
s = M.make("level", 0.5, None, None, True)
s._exchange_terms = terms
log = []
orig = s._energy_rows_two
def rows(zt, zf, h, sig, b, partials=False):
    G, J = orig(zt, zf, h, sig, b, partials)
    if partials:
        k = int(np.argmax(np.abs(G)))
        log.append((np.max(np.abs(G)), k, h.copy(), sig.copy()))
    return G, J
s._energy_rows_two = rows
try:
    s.solve_flow(stability_floor=None, friction_fit=None, store=False)
    print("converged")
except RuntimeError as e:
    print(e)
n = s._n
for it, (nm, k, h, sig) in enumerate(log[:60]):
    print("it %3d max|G| %.3e row %s%d" % (it, nm, "c" if k < n else "f", k % n))
nm, k, h, sig = log[-1]
Hp = np.maximum(s.z_f - s.z_t, 0)
p = s._parts_two(h, sig, Hp, s.b, s._Qn, s._Bn)
i = s._inn; i = i[~np.isin(i, s._trib_end)]; dn = s._down[i]; w = s._q_share[i]
Tc, Tf = s._exchange_two(h, sig, Hp, s.b, s._Qn, s._Bn, p, i, dn, w, s._Ldown[i])
dQ = w * p["Qf"][dn] - p["Qf"][i]
for a, d, q, tc, tf in zip(i, dn, dQ, Tc.v, Tf.v):
    print("reach %2d-%2d dQ %+.4e Tc %+.3e Tf %+.3e  y_up %.4f phi_up %.3f" % (
        a, d, q, tc, tf, max(h[a] - Hp[a], 0), p["Qf"][a] / s._Qn[a]))
