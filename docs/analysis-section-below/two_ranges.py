"""
The note's general form E_felt = E(h_L) - integral from h_L upwards of
max(-dE/dh, 0) in a section with two ranges of falling specific energy (in
bank below critical depth, and just over the banks), on the case of
tests/test_fixed_channel_flow.py, TWO_MILD: Froude 0.9 in bank, banks 1.2 h_c,
valley 5,000 m, a water level given at base level 1.05 h_c over the thalweg
(subcritical, in bank). Printed: the bounds and zones of the outlet node's
section (``_fade_table``: 0 not felt, 1 felt in full), and at the level: E(h_L)
[m], the energy felt [m], their difference [m], the depth of the section h_s
[m]; then whether the flow solve without the floor converges from the
normal depth. Run on a solver that has the general (global) form and on one
that has the local form (the integral over the range that holds h_L).

Run: PYTHONPATH=src:tests python docs/analysis-section-below/two_ranges.py <label>
"""
import sys
import warnings

import numpy as np

import mixed_regime_cases as C
import test_fixed_channel_flow as F

print(__doc__)
s, x = C.solver(F.TWO_MILD, 10.0)
o = s._out
H = np.maximum(s.z_f - s.z_t, 0.0)
sec = (H[o:o + 1], s.b[o:o + 1], s._Qn[o:o + 1], s._Bn[o:o + 1])
tab = s._fade_table(*sec)[0]
h_b = float(s.water_level) - (s.z_bl - H[o])
h_s, E_f, E_s = s._felt(np.array([h_b]), *sec)
E_L = s._energy_raw(np.array([h_b]), *sec)[0]
print(sys.argv[1], "bounds [m]", np.round(tab["bounds"], 5), "zones", tab["zone"])
print("%s: h_L %.5f m, bank %.5f m; E(h_L) %.6f m, felt %.6f m, difference %.3e m, h_s %.5f m"
      % (sys.argv[1], h_b, H[o], E_L, E_f[0], E_f[0] - E_L, h_s[0]))
s._energy_floor, s._friction_fit, s._outlet_fit = None, F.FIT, True
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    h, ok = s._flow_only(tol=1e-9, max_iter=200)
print("%s: flow solve without the floor converged: %s" % (sys.argv[1], ok))
# the price of the local form: across the lower bound a of the range above the
# banks (falling specific energy between a and c) the energy felt steps from
# E(a) to E(c)
a, c = tab["bounds"][3], tab["bounds"][4]
for v in (a * (1 - 1e-6), a * (1 + 1e-6)):
    print("%s: offered %.8f m: felt %.6f m (h_s %.5f m)" % (sys.argv[1], v, *[
        q[0] for q in s._felt(np.array([v]), *sec)[1::-1]]))
