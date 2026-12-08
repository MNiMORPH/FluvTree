"""
The floor's offset anchored at the depth of the part before ("last"; at the
top of its range where that depth lies in one) against the offset zero above
every range (None), on a mobile bed: the gravel confluence of
tests/test_small_discharge.py (two tributaries of 5 km joining a trunk of
5 km, 1-km nodes, slope 0.005, 100 m3/s each, valley 500 m, Xi 0.1),
stability_floor 0.1, friction_fit 10/3, ten steps of 20 yr; and the same with
neither option ("off").
Columns: parts over the ten steps; warnings of a solve that did not converge;
largest |thalweg - thalweg of "off"| and |width - width of "off"| at the end;
nodes whose depth lies under the floor (n < mu) at the end; wall time [s].
Run: PYTHONPATH=src:tests python docs/analysis-floor-mobile-bed/anchor_last_mobile.py
"""
import time
import warnings
import numpy as np
import test_small_discharge as T
from fluvtree.closures.gravel import GravelClosure
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

YR = 3.15576e7
out = {}
print("%-6s %6s %9s %12s %12s %7s %7s" % ("rule", "parts", "unconv", "d thalweg", "d width", "under", "sec"))
for rule in ("off", None, "last"):
    kw = {} if rule == "off" else dict(stability_floor=0.1, friction_fit=10.0 / 3.0)
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        s = EvolvingChannelSolver(T._network(), GravelClosure(D=0.03), Xi=0.1, k_w=4.880e-4, **kw)
        if rule == "last":
            s._floor_anchor_rule = "last"
        t, parts = time.time(), 0
        for _ in range(10):
            s.evolve(1, 20 * YR)
            parts += s.last_substeps
        sec = time.time() - t
    bad = sum("converge" in str(x.message) for x in w)
    out[rule] = (s.z_t.copy(), s.b.copy())
    under = ""
    if rule != "off":
        H = np.maximum(s.z_f - s.z_t, 0.0)
        under = int(s._floor_drop_from_above(s.h, s._floor_raw(s.h, H, s.b)[0], H, s.b, 0.1)[1].sum())
    print("%-6s %6d %9d %12.3e %12.3e %7s %7.1f" % (
        rule, parts, bad, np.max(np.abs(out[rule][0] - out["off"][0])),
        np.max(np.abs(out[rule][1] - out["off"][1])), under, sec), flush=True)
