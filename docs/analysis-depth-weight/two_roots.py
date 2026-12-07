"""
The light Y at +0.5 m with the modal weights lagged has two fixed points (lag_from_start.out): from the
solver's start and from the build's solution. Printed: the depth over the banks and phi at the creek (5-9)
for each, and the residual of the STATE-DEPENDENT modal rows at each (a fixed point of the lagged passes
holds the rows with the weights of its own state).
Run: PYTHONPATH=../../src:../../tests:../analysis-two-flow:../analysis-split-weight:. python two_roots.py
"""
import warnings
import numpy as np
warnings.simplefilter("ignore")
import y_test as YT
import trial_modal as TM
import lag_from_start as LS

np.set_printoptions(precision=4, linewidth=200)
print(__doc__)
out = []
for start in ("solver's start", "build's solution"):
    net, s = YT.setup("two", 0.5, None, None)
    if start == "build's solution":
        s.split_weight = "fitted"
        o = s.solve_flow(stability_floor=None, friction_fit=10 / 3, store=True)
        h0, sg0 = o["h"].copy(), s._sig.copy()
    else:
        h0, sg0 = s.h.copy(), s._sigma_start(s.h)
    h, sg, ok, passes = LS.lagged(s, h0, sg0, "modal")
    H = s.z_f - s.z_t
    p = s._parts_two(h, sg, np.maximum(H, 0), s.b, s._Qn, s._Bn)
    s._friction_fit, s._outlet_fit = 10 / 3, True
    G = s._energy_rows_two(s.z_t, s.z_f, h, sg, s.b)[0]
    s._friction_fit, s._outlet_fit = None, False
    print("from the %s: converged %s, %d passes" % (start, ok, passes))
    print("  over banks 5-9", (h - H)[5:10])
    print("  phi 5-9       ", (p["Qf"] / s._Qn)[5:10])
    print("  max |G| of the state-dependent modal rows there: %.2e" % np.max(np.abs(G)))
    out.append(h)
print("max |h1 - h2| %.3e m at node %d" % (np.max(np.abs(out[0] - out[1])), np.argmax(np.abs(out[0] - out[1]))))
