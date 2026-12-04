"""
Depths near the junction: solver (floor+fit: _energy_floor 0.1,
_friction_fit 10/3, _outlet_fit True; start A) against the reference, for the
runs with the largest errors in matrix_results.csv.

Columns: reach (t1, t2 tributaries; m trunk), x [m], h solver [m], h reference
[m] (2-m nodes, at the same x), critical depth hc [m], relative error,
Froude number of the solver's depth (q / sqrt(g h^3)), energy level z + E of
the solver [m] (E = h + q^2 / (2 g h^2), in bank), and the reference's.

Run: PYTHONPATH=src:tests python docs/analysis-confluence-flow/junction_profiles.py [case dx ...]
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import confluence_cases as N            # noqa: E402

RUNS = [("sup", "sup", "sup", "4:1", 10.0), ("sup", "sup", "sup", "4:1", 100.0),
        ("sup", "sup", "sup", "4:1", 1000.0), ("sub", "sub", "sup", "4:1", 10.0),
        ("sub", "sub", "sup", "4:1", 1000.0), ("sup", "sub", "sup", "4:1", 100.0),
        ("sup", "sub", "sup", "4:1", 1000.0), ("sub", "sub", "sub", "4:1", 10.0),
        ("sub", "sup", "sub", "1:1", 10.0)]
if len(sys.argv) > 2:
    a = sys.argv[1:]
    RUNS = [tuple(a[i].split(",")) + (a[i + 1], float(a[i + 2])) for i in range(0, len(a), 3)]

print(__doc__)
print("Provenance:", N.provenance())
for r1, r2, rm, ratio, dx in RUNS:
    nc = N.NetCase(r1, r2, rm, ratio)
    ref = N.cached_reference(nc)
    rows, (ha, hb, xs, s) = N.score(nc, dx, N.OPTIONS["floor+fit"], ref)
    print("\n%s  dx %g  converged %s %s  (tributaries arrive supercritical in the reference: %s)"
          % (nc.name, dx, rows[0]["okA"], rows[0]["okB"], list(ref["arrive"])))
    off = 0
    for k, nm in enumerate(("t1", "t2", "m")):
        n = xs[k].size
        h = ha[off:off + n]
        off += n
        rch = nc.reach(k)
        q = rch.Q / rch.b
        hc = (q * q / N.G) ** (1.0 / 3.0)
        xr, hr = ref["%d_x" % k], ref["%d_h" % k]
        sel = range(n - 4, n) if k < 2 else range(0, 4)
        for j in sel:
            x = xs[k][j]
            hrj = hr[np.searchsorted(xr, x - 1e-6)]
            z = float(nc.zt(k, x))
            E = lambda d: z + d + q * q / (2 * N.G * d * d)
            print("  %-2s x %8.0f  h %.4f  ref %.4f  hc %.4f  err %7.4f  Fr %.3f  z+E %.4f  ref z+E %.4f"
                  % (nm, x, h[j], hrj, hc, abs(h[j] - hrj) / hrj, q / np.sqrt(N.G * h[j] ** 3), E(h[j]), E(hrj)))
