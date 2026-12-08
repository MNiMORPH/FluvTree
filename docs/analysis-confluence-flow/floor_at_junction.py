"""
The floor at the junction: switch-off and margin experiments on the runs
with the largest near-junction errors.

For each run: options (floor mu, fitted weight kappa; _outlet_fit True
throughout); whether both starts converged; tributary 1's and 2's last three
nodes' depths and the trunk's first; largest relative error over all nodes;
and, marked *D, the nodes where the floor lowers the specific energy, by D
[m] (``_floor_drop``, solver after 461c5e3).  mu 0.3 is a margin chosen here to see whether the oscillation
depends on it; not a proposal.

Run: PYTHONPATH=src:tests python docs/analysis-confluence-flow/floor_at_junction.py
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import confluence_cases as N            # noqa: E402

print(__doc__)
print("Provenance:", N.provenance())
VARIANTS = [("floor 0.1 + fit", dict(_energy_floor=0.1, _friction_fit=10 / 3, _outlet_fit=True)),
            ("fit only", dict(_energy_floor=None, _friction_fit=10 / 3, _outlet_fit=True)),
            ("floor 0.1 only", dict(_energy_floor=0.1, _friction_fit=None, _outlet_fit=True)),
            ("floor 0.3 + fit", dict(_energy_floor=0.3, _friction_fit=10 / 3, _outlet_fit=True))]
for c, dx in [(("sup", "sup", "sup", "4:1"), 10.0), (("sub", "sub", "sub", "4:1"), 10.0),
              (("sub", "sub", "sup", "4:1"), 100.0), (("sub", "sup", "sub", "1:1"), 10.0)]:
    nc = N.NetCase(*c)
    ref = N.cached_reference(nc)
    print("\n%s dx %g" % (nc.name, dx))
    for name, opts in VARIANTS:
        rows, (h, hb, xs, s) = N.score(nc, dx, opts, ref)
        nt = xs[0].size
        H = np.maximum(s.z_f - s.z_t, 0.0)
        if opts["_energy_floor"]:              # the floor's drop D of the specific energy at h
            E_raw = s._floor_raw(h, H, s.b)[0]
            Dr = s._floor_drop(h, E_raw, H, s.b, opts["_energy_floor"])[0]
        else:
            Dr = np.zeros_like(h)
        t1, t2 = range(nt - 3, nt), range(2 * nt - 3, 2 * nt)
        fmt = lambda idx: " ".join("%.3f%s" % (h[i], "*%.2f" % Dr[i] if Dr[i] > 1e-9 else "") for i in idx)
        print("  %-16s conv %-5s %-5s | t1 %s | t2 %s | m %.3f | max err %.3f (%s)"
              % (name, rows[0]["okA"], rows[0]["okB"], fmt(t1), fmt(t2), h[2 * nt],
                 max(r["err_all"] for r in rows), ", ".join("%.3f" % r["err_all"] for r in rows)))
print("\n*D : the floor lowers the node's specific energy by D [m]")
