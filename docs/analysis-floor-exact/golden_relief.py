"""
test_floodplain_relief.py::test_relief_zero_is_bit_identical_to_4143c3c under the corrected fitted
length: which of its items move, by how much, and (with "write") the new golden for those that move,
tests/golden/relief_zero_exact_length.npz. The items: the gravel river's start and two steps of a
year (no fitted weight: must not move), solve_flow on F_backwater at dx 1000 m (divided, plain and
rough with Debord; its default fit 10/3), and two flows on F_backwater (plain; fit 10/3, no floor).
Run: cd tests && PYTHONPATH=../src:. python ../docs/analysis-floor-exact/golden_relief.py [write]
"""
import os, sys, warnings
import numpy as np
warnings.simplefilter("ignore")
sys.path.insert(0, ".")
import test_floodplain_relief as T
import mixed_regime_cases as M

ref = np.load(os.path.join("golden", "relief_zero_4143c3c.npz"))
two_ref = np.load(os.path.join("golden", "two_F_backwater_split_weight.npz"))["two_F_backwater"]
s = T._gravel(0.0)
s.evolve(nt=2, dt=T.YR)
for k in ("z_f", "z_t", "b", "h"):
    print("gravel2yr_%s  max |now - golden| %.3e m" % (k, np.max(np.abs(getattr(s, k) - ref["gravel2yr_" + k]))))
new = {}
for fp in ("plain", "rough_debord"):
    s, x = M.solver(M.CASES["F_backwater"], 1000.0, fp)
    h = s.solve_flow(store=False)["h"]
    d = h - ref["flow_F_backwater_" + fp]
    i = np.argmax(np.abs(d))
    print("flow_F_backwater_%s  max |now - golden| %.3e m at node %d of %d (golden %.6f, now %.6f)" % (
        fp, abs(d[i]), i, h.size, ref["flow_F_backwater_" + fp][i], h[i]))
    new["flow_F_backwater_" + fp] = h
s, x = M.solver(M.CASES["F_backwater"], 1000.0, "plain")
s.flow_parts = "two"
h = s.solve_flow(stability_floor=None, store=False)["h"]
d = h - two_ref
i = np.argmax(np.abs(d))
print("two_F_backwater  max |now - golden| %.3e m at node %d of %d (golden %.6f, now %.6f)" % (
    abs(d[i]), i, h.size, two_ref[i], h[i]))
new["two_F_backwater"] = h
if len(sys.argv) > 1 and sys.argv[1] == "write":
    np.savez(os.path.join("golden", "relief_zero_exact_length.npz"), **new)
    print("written golden/relief_zero_exact_length.npz")
