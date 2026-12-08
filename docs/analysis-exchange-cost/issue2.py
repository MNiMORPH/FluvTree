"""
Issue #2: the light Y at +0.5 m with the modal depth weight (fit 10/3, energy junction) has two flow
solutions, node 8 over its banks by about 1 cm (the solver's start) or in bank by about 5 mm (the divided
channel's solution as the start). Does the exchange cost remove one? (The script of
docs/analysis-floodplain-row-at-level/issue2.py, its new rows replaced by exchange_cost.)
Printed per terms (off; head; route; both) and start: converged, modal passes, node 8 over its banks [m],
phi at 8 and 9.
Run from this folder: PYTHONPATH=../../src:../../tests python issue2.py
"""
import warnings
import numpy as np
warnings.simplefilter("ignore")
import test_two_flow as T

if __name__ == "__main__":
    print(__doc__)
    for tag, terms in (("off", None), ("head", ("head",)), ("route", ("route",)), ("both", ("head", "route"))):
        for start in ("solver", "divided"):
            net, s = T._beaver_y("two")
            net.set_water_surface_bl(float(s.z_t[s._out] + s.h[s._out] + 0.5))
            H = s.z_f - s.z_t
            if start == "divided":
                s.flow_parts = "divided"
                s.solve_flow(stability_floor=None)
                s.flow_parts, s._sig = "two", None
            s.depth_weight = "modal"
            if terms is not None:
                s.exchange_cost, s._exchange_terms = "dissipative", terms
            try:
                o = s.solve_flow(stability_floor=None, store=False)
            except RuntimeError as e:
                print("  %-5s %-8s FAILED (%s)" % (tag, start, str(e)[:60]))
                continue
            print("  %-5s %-8s passes %2d | node 8 over banks %+.4e m | phi8 %.4f phi9 %.4f" % (
                tag, start, s.last_modal_passes, o["h"][8] - H[8],
                o["floodplain_share"][8], o["floodplain_share"][9]), flush=True)
