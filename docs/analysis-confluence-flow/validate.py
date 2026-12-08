"""
Validation of the harness: a Y network whose two tributaries are identical
(100 m3/s in 100 m each) and whose trunk has their combined width and discharge
(200 m3/s in 200 m) is, per unit width, one reach of 1 m2/s (no hydraulic
radius: depth for radius; in bank, so the velocity-distribution coefficient
is 1). So it must reproduce (a) the single-reach reference
(tests/mixed_regime_cases.reference, 2-m nodes) and (b) the single-reach
solver (tests/mixed_regime_cases.solver) of the same bed.

Run: PYTHONPATH=src:tests python docs/analysis-confluence-flow/validate.py
"""
import sys
import os
import warnings

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import confluence_cases as N            # noqa: E402
import mixed_regime_cases as C          # noqa: E402

COMBOS = [("sub", "sub", "sub"), ("sup", "sup", "sup"), ("sub", "sub", "sup"),
          ("sup", "sup", "sub"), ("ms", "ms", "sm"), ("sm", "sm", "ms")]


def single_case(nc):
    """The single reach of 20 km with the bed of the network's tributary 1
    above 10 km and of its trunk below (per unit width)."""
    t, m = nc.tribs[0], nc.trunk
    pts = [(0.0, t.Sa), (t.xmid, t.Sb), (m.x0, m.Sa), (m.xmid, m.Sb)]
    slope, last = [], None
    for x, S in pts:
        if S != last:
            slope.append((x, S))
            last = S
    return C.Case("Y_" + nc.name, "single reach equal to the Y network", tuple(slope),
                  b=100.0, Q=100.0)


print(__doc__)
print("Provenance:", N.provenance())
print("Columns: combo = tributary 1 + tributary 2 > trunk regimes (sub Froude 0.5, sup 1.3,")
print("ms 0.5 then 1.3 at the reach's midpoint, sm 1.3 then 0.5); ref_dmax = largest |depth")
print("difference| [m] between the network reference (each tributary and the trunk) and the")
print("single-reach reference at the same x; golden = same against")
print("tests/golden/mixed_regime_reference.npz where that case exists (U_Fr0.5, U_Fr1.3).")
print("solver rows: largest |depth difference| [m] between the network solver (both tributaries")
print("and trunk, start A) and the single-reach solver on the same nodes, options as named,")
print("and whether each converged from the start (normal depth) A; tol 1e-9 m, 200 iterations.\n")

with np.load(os.path.join(os.path.dirname(C.__file__), "golden", "mixed_regime_reference.npz")) as f:
    GOLD = {k: f[k] for k in f.files}

for combo in COMBOS:
    nc = N.NetCase(*combo, ratio="1:1")
    case = single_case(nc)
    rs = C.reference(case)
    rn = N.network_reference(nc)
    d = 0.0
    for k in (0, 1, 2):
        idx = np.searchsorted(rs["x"], rn[k]["x"] - 1e-6)
        d = max(d, float(np.max(np.abs(rs["h"][idx] - rn[k]["h"]))))
    gold = ""
    for name in ("U_Fr0.5", "U_Fr1.3"):
        if combo == {"U_Fr0.5": ("sub",) * 3, "U_Fr1.3": ("sup",) * 3}[name]:
            gd = 0.0
            for k in (0, 1, 2):
                # the golden file holds the 2-m profile at 10-m points (0 to 19,990 m)
                xk = rn[k]["x"]
                keep = np.isin(xk, GOLD["x"])
                idx = np.searchsorted(GOLD["x"], xk[keep] - 1e-6)
                gd = max(gd, float(np.max(np.abs(GOLD["depth_" + name][idx] - rn[k]["h"][keep]))))
            gold = "  golden %s: %.2e" % (name, gd)
    print("%-22s ref_dmax %.2e%s  (single-reach jumps at %s; network %s)" % (
        nc.name, d, gold, list(rs["jumps"]), [list(rn[k]["jumps"]) for k in (0, 1, 2)]))
    for opt in ("floor+fit", "defaults"):
        for dx in (1000.0, 100.0, 10.0):
            s1, x1 = C.solver(case, dx)
            for k, v in N.OPTIONS[opt].items():
                setattr(s1, k, v)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                h1, ok1 = s1._flow_only(tol=1e-9, max_iter=200)
            s, xs = N.solver(nc, dx)
            (ha, oka), _ = N.solve(s, N.OPTIONS[opt])
            nt = xs[0].size
            parts = [ha[:nt], ha[nt:2 * nt], ha[2 * nt:]]
            single = [h1[:nt], h1[:nt], h1[nt:]]
            dd = max(float(np.max(np.abs(p - q))) for p, q in zip(parts, single))
            print("    solver %-9s dx %6g: max|network - single| %.2e  converged network %s single %s"
                  % (opt, dx, dd, oka, ok1))
