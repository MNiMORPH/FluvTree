"""
Minimal reproduction 3: an all-subcritical network in which the tributary of
the greater unit discharge is choked at the junction.

Case: sub + sub into sub (normal-flow Froude 0.5 in all three reaches), 4:1:
tributary 1 160 m3/s in 100 m (1.6 m2/s), tributary 2 40 m3/s in 100 m
(0.4 m2/s), trunk 200 m3/s in 200 m (1 m2/s). Control: the same at 1:1
(100 + 100 m3/s in 100 + 100 m; no choke).

Reads: the trunk's specific energy at its first node (normal depth there),
against tributary 1's least (critical) specific energy: where the first is
the smaller, the solver's junction condition (equal energy level, plus
friction over the junction reach) has no subcritical depth at tributary 1's
end. Then the flow solve with the defaults and with floor+fit
(_energy_floor 0.1, _friction_fit 10/3, _outlet_fit True), nodes 10, 100 and
1,000 m apart: converged from both starts, and tributary 1's last three nodes
(depth, Froude number) against the reference (2-m nodes; it holds tributary 1
at critical depth at its end).

Run: PYTHONPATH=src:tests python docs/analysis-confluence-flow/min_choke.py
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import confluence_cases as N            # noqa: E402

print(__doc__)
print("Provenance:", N.provenance())
for ratio in ("4:1", "1:1"):
    nc = N.NetCase("sub", "sub", "sub", ratio)
    ref = N.cached_reference(nc)
    hm = N.hn_of(0.5, 1.0)
    Em = hm + 1.0 / (2 * N.G * hm * hm)
    q1 = nc.tribs[0].Q / nc.tribs[0].b
    hc1 = (q1 * q1 / N.G) ** (1 / 3)
    print("\n%s: trunk specific energy at its first node %.4f m; tributary 1 (q %.1f m2/s) critical "
          "specific energy %.4f m -> %s" % (nc.name, Em, q1, 1.5 * hc1,
                                           "CHOKED" if Em < 1.5 * hc1 else "not choked"))
    print("  reference, tributary 1 last node (x 9998): h %.4f, critical %.4f" % (ref["0_h"][-1], hc1))
    for opt in ("defaults", "floor+fit"):
        for dx in (10.0, 100.0, 1000.0):
            s, xs = N.solver(nc, dx)
            (h, ok), (hb, okb) = N.solve(s, N.OPTIONS[opt])
            nt = xs[0].size
            parts = []
            for j in range(nt - 3, nt):
                hr = ref["0_h"][np.searchsorted(ref["0_x"], xs[0][j] - 1e-6)]
                parts.append("x %g: h %.4f Fr %.2f ref %.4f" % (xs[0][j], h[j], q1 / np.sqrt(N.G * h[j] ** 3), hr))
            print("  %-9s dx %5g converged %-5s %-5s max|hA-hB| %.1e | %s" % (
                opt, dx, ok, okb, np.max(np.abs(h - hb)), "; ".join(parts)))
