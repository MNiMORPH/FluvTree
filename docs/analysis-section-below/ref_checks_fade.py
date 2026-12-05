"""
The references at the junction where the trunk is shallow (a copy of the
idea of docs/analysis-confluence-flow/ref_checks.py; NOT an outside model:
confluence_cases.network_reference, the HEC-RAS mixed-flow method on 2-m
nodes joined by a stated rule). The stage-rule reference ALREADY takes the
tributary's section at the junction at no less than its critical depth
(confluence_cases._trib_from_trunk: hj = max(h_m, h_c of the tributary)),
which is the fade's ideal form; this prints, for every 4:1 case whose trunk
at its first node is below the 1.6-m2/s tributary's critical depth, the
trunk's depth h_m there, the tributary's critical depth, the depth the stage
rule takes at the junction, and the tributary's last reference node (x =
9,998 m) under that rule and under a pure stage rule without the hold (the
section at h_m itself, felt in full: E(h_m) where the step from it has a
subcritical root, else the tributary held at critical depth). Depths [m].

Run: PYTHONPATH=src:tests python docs/analysis-section-below/ref_checks_fade.py
"""
import itertools
import os
import sys

import numpy as np
from scipy.optimize import brentq

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "analysis-confluence-flow"))
import confluence_cases as N            # noqa: E402

print(__doc__)
REG = ("sub", "sup", "ms", "sm")
sec = N.C.gravel_section()
dxr = 2.0
xt = np.arange(0.0, N.LR - 0.5 * dxr, dxr)
xm = np.arange(N.XJ, N.XB + 0.5 * dxr, dxr)
print("%-16s %8s %8s %8s %12s %12s" % ("case", "h_m", "h_c,t1", "h_j", "t1 end hold", "t1 end pure"))
seen = set()
for r1, r2, rm in itertools.product(REG, REG, REG):
    nc = N.NetCase(r1, r2, rm, "4:1")
    ref = N.cached_reference(nc, "stage")
    hm = float(ref["2_h"][0])
    t = N._Arrays(nc, 0, xt, sec)
    m = N._Arrays(nc, 2, xm, sec)
    if not hm < t.hc or (rm, round(hm, 6)) in seen and r1 == "sub":
        continue
    seen.add((rm, round(hm, 6)))
    hold = N._trib_from_trunk(t, m, hm, "stage", dxr)
    j = t.n - 1
    rhs = m.z[0] + t.E(hm) + 0.5 * t.Sf(hm) * dxr
    f = lambda h: t.z[j] + t.E(h) - 0.5 * t.Sf(h) * dxr - rhs
    pure = brentq(f, t.hc, 60.0, xtol=1e-13) if f(t.hc) < 0 else t.hc
    print("%-16s %8.4f %8.4f %8.4f %12.4f %12.4f" % (nc.name, hm, t.hc, max(hm, t.hc), hold, pure))
