"""
Minimal reproduction 1: the junction reach takes part of its friction from the
TRUNK's section.

Case: tributaries sub (Froude 0.5) + sub into a supercritical trunk (Froude
1.3), 4:1 (160 + 40 m3/s in 100 + 100 m; trunk 200 m3/s in 200 m), nodes 100
m apart, floor+fit (_energy_floor 0.1, _friction_fit 10/3, _outlet_fit True).
Reads tributary 2's last node (x = 9,900 m; 0.4 m2/s) and the trunk's first
node (x = 10,000 m).

The solver's row for that node (evolving_channel.py _energy_atoms "step"):
    z_j + E_j - (z_m + E_m) = L (psi S_j + (1 - psi) S_m),  L = 100 m,
S_m the trunk node's friction slope at the trunk's discharge and width.
This script (1) evaluates that row by hand at the solver's answer (it must be
~0), (2) prints its terms, and (3) solves the same row for h_j with the
friction over the gap taken from the tributary's section alone (L S_j(h_j)),
the trunk's energy level kept: a diagnosis, not a change to the solver.

Run: PYTHONPATH=src:tests python docs/analysis-confluence-flow/min_junction_friction.py
"""
import os
import sys

import numpy as np
from scipy.optimize import brentq

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import confluence_cases as N            # noqa: E402

print(__doc__)
print("Provenance:", N.provenance())
for (r1, r2, rm, ratio, dx) in [("sub", "sub", "sup", "4:1", 100.0), ("sub", "sub", "sup", "4:1", 1000.0),
                                ("sub", "sub", "sub", "4:1", 1000.0)]:
    nc = N.NetCase(r1, r2, rm, ratio)
    ref = N.cached_reference(nc)
    s, xs = N.solver(nc, dx)
    (h, ok), _ = N.solve(s, N.OPTIONS["floor+fit"])
    nt = xs[0].size
    j, m = 2 * nt - 1, 2 * nt                      # tributary 2's last node; trunk's first
    H = s.z_f - s.z_t
    sec = s._section(h, H, s.b)
    psi = s._fitted_weight(sec, h)[0]
    L = s._Ldown[j]
    lev = s.z_t + sec["E"]
    row = lev[j] - lev[m] - L * (psi[j] * sec["S"][j] + (1 - psi[j]) * sec["S"][m])
    hr = ref["1_h"][np.searchsorted(ref["1_x"], xs[1][-1] - 1e-6)]
    hm_ref = ref["2_h"][0]
    print("\n%s dx %g converged %s" % (nc.name, dx, ok))
    print("  tributary 2 last node x %g: h solver %.4f, reference %.4f, rel. error %.4f"
          % (xs[1][-1], h[j], hr, abs(h[j] - hr) / hr))
    print("  trunk first node: h solver %.4f (reference %.4f); S_m %.5f; tributary S_j %.5f; "
          "bed slope of tributary %.5f" % (h[m], hm_ref, sec["S"][m], sec["S"][j], nc.tribs[1].Sb))
    print("  row residual by hand %.2e m; L %g m; psi %.4f; friction terms: psi L S_j %.4f m, "
          "(1 - psi) L S_m %.4f m; bed fall over the gap %.4f m"
          % (row, L, psi[j], psi[j] * L * sec["S"][j], (1 - psi[j]) * L * sec["S"][m],
             s.z_t[j] - s.z_t[m]))
    one = np.ones(1)
    q = lambda d: s._section(d * one, H[j:j + 1], s.b[j:j + 1], s._Qn[j:j + 1], s._Bn[j:j + 1])
    f = lambda d: s.z_t[j] + q(d)["E"][0] - lev[m] - L * q(d)["S"][0]
    hc = (s._Qn[j] / s.b[j]) ** (2 / 3) / N.G ** (1 / 3)
    hcf = brentq(f, hc, 20.0)
    print("  same row with the gap's friction from the tributary alone: h %.4f, rel. error against "
          "the reference %.4f" % (hcf, abs(hcf - hr) / hr))
