"""
The light Y (the Beaver Y of tests/test_two_flow.py, cells 100 m), flow alone, with the built modal weight
against the divided channel and the build's form, each with the divided channel's fitted length as built
(decision 5, "exact") and as it was (h / (kappa S), "depth"). Base level at normal flow and raised 0.1,
0.5, 1.0 m; no floor; fit 10/3.
Methods:
  div          divided channel
  two-split    two flows, the build's S_bar form with the split's weight (split_weight="fitted")
  modal        two flows, depth_weight="modal" (lagged), from the solver's start
  modal/div    the same, started from the divided channel's solution (the other discrete solution at
               +0.5 m)
Printed: the depth over the banks at the creek's nodes 5-9, its water surface at node 8 less the divided
channel's (same length), phi at node 9, and the passes of the modal solve.
Run: cd tests && PYTHONPATH=../src:. python ../docs/analysis-depth-weight/y_flow.py
"""
import warnings
import numpy as np
warnings.simplefilter("ignore")
import test_two_flow as T
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as E

print(__doc__)


def solve(method, rise, length):
    net, s = T._beaver_y("two")
    s._fit_length = length
    if rise is not None:
        net.set_water_surface_bl(float(s.z_t[s._out] + s.h[s._out] + rise))
    if method in ("div", "modal/div"):
        s.flow_parts = "divided"
        o = s.solve_flow(stability_floor=None, store=method == "modal/div")
        if method == "div":
            return s, o
        s.flow_parts, s._sig = "two", None
    if method == "two-split":
        s.split_weight = "fitted"
    if method.startswith("modal"):
        s.depth_weight = "modal"
    return s, s.solve_flow(stability_floor=None, store=False)


for rise in (None, 0.1, 0.5, 1.0):
    print("base level %s" % ("normal flow" if rise is None else "+%.1f m" % rise))
    for length in ("exact", "depth"):
        ws_div = None
        for method in ("div", "two-split", "modal", "modal/div"):
            try:
                s, o = solve(method, rise, length)
            except RuntimeError as e:
                print("  %-5s %-10s FAILED %s" % (length, method, str(e)[:50]))
                continue
            H = s.z_f - s.z_t
            if method == "div":
                ws_div = o["water_surface"]
            phi = o.get("floodplain_share", np.full(s._n, np.nan))
            passes = getattr(s, "last_modal_passes", 0) if method.startswith("modal") else 0
            print("  %-5s %-10s over banks 5-9 %s  ws8 - div %+.2f mm  phi9 %.4f  passes %d" % (
                length, method, np.array2string(o["h"][5:10] - H[5:10], precision=4, floatmode="fixed",
                                                suppress_small=False),
                1e3 * (o["water_surface"][8] - ws_div[8]), phi[9], passes))
