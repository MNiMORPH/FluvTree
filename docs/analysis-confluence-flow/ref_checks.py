"""
Checks of the network reference itself.
(a) Spacing: the reference on 2-m nodes against the same method on 1-m nodes,
    largest relative depth difference per reach over all nodes and more than
    100 m from every jump and the junction (100 m: the single-reach suite's
    choice for this check), and over the far nodes of the scoring.
(b) Junction rule: the reference with the solver's energy rule against "stage"
    (equal water surface at the junction) and "momentum" (both tributaries at
    one depth, sum of their specific forces = the trunk's): largest relative
    depth difference per reach, at the tributaries' last node, and how far
    upstream it is above 1e-3.

Run: PYTHONPATH=src:tests python docs/analysis-confluence-flow/ref_checks.py
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import confluence_cases as N            # noqa: E402

print(__doc__)
print("Provenance:", N.provenance())
CASES = [("sub", "sub", "sub"), ("sub", "sup", "sub"), ("sub", "sup", "sup"), ("sup", "sup", "sub"),
         ("sup", "sup", "sup"), ("sub", "sub", "sup"), ("ms", "sub", "sub"), ("sm", "sup", "sub"),
         ("sub", "sub", "sm"), ("sup", "sup", "ms")]
print("(a) spacing. Columns: case; per reach k (0, 1 tributaries; 2 trunk): largest relative")
print("    |h(2 m) - h(1 m)| / h(1 m) over all nodes / over nodes > 100 m from jumps and junction /")
print("    over the scoring's far nodes (> 500 m from junction, slope breaks and jumps).")
for ratio in ("1:1", "4:1"):
    for c in CASES:
        nc = N.NetCase(*c, ratio=ratio)
        a, b = N.network_reference(nc, 2.0), N.network_reference(nc, 1.0)
        parts = []
        for k in (0, 1, 2):
            idx = np.searchsorted(b[k]["x"], a[k]["x"] - 1e-6)
            e = np.abs(a[k]["h"] - b[k]["h"][idx]) / b[k]["h"][idx]
            far = np.abs(a[k]["x"] - N.XJ) > 100.0
            for xj in list(a[k]["jumps"]) + list(b[k]["jumps"]):
                far &= np.abs(a[k]["x"] - xj) > 100.0
            f5 = np.abs(a[k]["x"] - N.XJ) > 500.0
            for xm in nc.marks(k) + list(a[k]["jumps"]) + list(b[k]["jumps"]):
                f5 &= np.abs(a[k]["x"] - xm) > 500.0
            parts.append("k%d %.1e / %.1e / %.1e" % (k, e.max(), e[far].max(), e[f5].max()))
        print("  %-18s %s" % (nc.name, "   ".join(parts)))

print("\n(b) junction rule. Columns: case, rule; per reach: largest relative |h(rule) - h(energy)| /")
print("    h(energy); at each tributary's last node; and the length [m] upstream of the junction over")
print("    which it exceeds 1e-3 (tributaries).")
for ratio in ("1:1", "4:1"):
    for c in CASES:
        nc = N.NetCase(*c, ratio=ratio)
        e = N.network_reference(nc, 2.0, "energy")
        for rule in ("stage", "momentum"):
            o = N.network_reference(nc, 2.0, rule)
            parts = []
            for k in (0, 1, 2):
                d = np.abs(o[k]["h"] - e[k]["h"]) / e[k]["h"]
                s = "k%d max %.1e" % (k, d.max())
                if k < 2:
                    big = np.nonzero(d > 1e-3)[0]
                    s += " end %.1e len %g" % (d[-1], (N.XJ - e[k]["x"][big.min()]) if big.size else 0.0)
                parts.append(s)
            print("  %-18s %-8s %s" % (nc.name, rule, " | ".join(parts)))
