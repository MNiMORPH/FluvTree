"""
Minimal reproduction 2: a supercritical tributary that arrives with more
specific energy than the trunk's first node has.

Case: sup + sup into a supercritical trunk (Froude 1.3 everywhere), 1:1
(control: one unit discharge, the network is one reach) and 4:1 (tributary 1
carries 1.6 m2/s, specific energy 0.99 m at its normal depth; the trunk 1 m2/s,
0.72 m), floor+fit (_energy_floor 0.1, _friction_fit 10/3, _outlet_fit True),
nodes 10, 100, 1,000 m apart.

Reads: (1) the trunk's first node against the trunk's own normal depth
(0.3922 m) and the reference (discharge-weighted energy of the arrivals, my
rule; and the momentum rule); (2) tributary 1's last five nodes: depth,
Froude number, energy level z + E, and the change of z + E from each node to
the next (positive: the energy level RISES downstream).

Run: PYTHONPATH=src:tests python docs/analysis-confluence-flow/min_supercritical_arrival.py
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import confluence_cases as N            # noqa: E402

print(__doc__)
print("Provenance:", N.provenance())
for ratio in ("1:1", "4:1"):
    nc = N.NetCase("sup", "sup", "sup", ratio)
    ref = N.cached_reference(nc)
    refm = N.cached_reference(nc, rule="momentum")
    for dx in (10.0, 100.0, 1000.0):
        s, xs = N.solver(nc, dx)
        (h, ok), (hb, okb) = N.solve(s, N.OPTIONS["floor+fit"])
        nt = xs[0].size
        sec = s._section(h, s.z_f - s.z_t, s.b)
        lev = s.z_t + sec["E"]
        q = s._Qn / s.b
        Fr = q / np.sqrt(N.G * h ** 3)
        m = 2 * nt
        print("\n%s dx %g converged %s %s; trunk first node h %.4f (trunk normal %.4f; reference: energy "
              "rule %.4f, momentum rule %.4f)" % (nc.name, dx, ok, okb, h[m], N.hn_of(1.3, 1.0),
                                                   ref["2_h"][0], refm["2_h"][0]))
        idx = list(range(nt - 5, nt)) + [m]
        for a, b_ in zip(idx[:-1], idx[1:]):
            x = xs[0][a - 0]
            print("  t1 x %7.0f  h %.4f  Fr %.3f  z+E %.4f  d(z+E) to next %+.4f  (friction drop at "
                  "normal flow over the step %.4f)" % (x, h[a], Fr[a], lev[a], lev[b_] - lev[a],
                                                       -nc.tribs[0].Sa * s._Ldown[a]))

# (b) Over the matrix: with the trunk steep at its head (sup, sm), floor+fit,
# the trunk's first node against the trunk's own normal depth there, and the
# reference (energy rule) there. Columns: case, dx, h solver, |h - normal| [m],
# h reference.
print("\n(b) trunk's first node where the trunk is steep at its head (sup, sm), floor+fit, every combination")
worst = 0.0
for ratio in ("1:1", "4:1"):
    for r1 in ("sub", "sup", "ms", "sm"):
        for r2 in ("sub", "sup", "ms", "sm"):
            for rm in ("sup", "sm"):
                nc = N.NetCase(r1, r2, rm, ratio)
                ref = N.cached_reference(nc)
                for dx in (10.0, 100.0, 1000.0):
                    s, xs = N.solver(nc, dx)
                    (h, ok), _ = N.solve(s, N.OPTIONS["floor+fit"])
                    hm = h[2 * xs[0].size]
                    worst = max(worst, abs(hm - N.hn_of(1.3, 1.0)))
                    print("  %-16s dx %5g  h %.4f  |h - normal| %.1e  reference %.4f  converged %s"
                          % (nc.name, dx, hm, abs(hm - N.hn_of(1.3, 1.0)), ref["2_h"][0], ok))
print("largest |h - normal| at the trunk's first node: %.2e m" % worst)
