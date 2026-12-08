"""
Issue #2: the light Y at +0.5 m with the modal depth weight (fit 10/3, energy junction) has two flow
solutions, node 8 over its banks by 1.0455 cm (the solver's start) or in bank by 5.0615 mm (the divided
channel's solution as the start); tests/test_depth_weight.py pins them. Does the floodplain's row at the
level (here only the outlet's: the energy junction has no level at the creek) remove one?
Printed per rows (old: `_floodplain_level_row = False`; new: True) and start: converged, modal passes,
node 8 over its banks [m], phi at 8 and 9, max |G| of the rows at the solution with the weights held.
Run from this folder: PYTHONPATH=../../src:../../tests python issue2.py
"""
import warnings
import numpy as np
warnings.simplefilter("ignore")
import test_two_flow as T

if __name__ == "__main__":
    print(__doc__)
    for new in (False, True):
        for start in ("solver", "divided"):
            net, s = T._beaver_y("two")
            net.set_water_surface_bl(float(s.z_t[s._out] + s.h[s._out] + 0.5))
            s._floodplain_level_row = new
            H = s.z_f - s.z_t
            if start == "divided":
                s.flow_parts = "divided"
                s.solve_flow(stability_floor=None)
                s.flow_parts, s._sig = "two", None
            s.depth_weight = "modal"
            try:
                o = s.solve_flow(stability_floor=None, store=False)
            except RuntimeError as e:
                print("  %s %-8s FAILED (%s)" % ("new" if new else "old", start, str(e)[:60]))
                continue
            s._friction_fit, s._outlet_fit = 10.0 / 3.0, True
            s._Psi_held = s._modal_weights(o["h"], s._sig_trial, H, s.b)[2]
            G = s._energy_rows_two(s.z_t, s.z_f, o["h"], s._sig_trial, s.b)[0]
            print("  %s %-8s passes %2d | node 8 over banks %+.4e m | phi8 %.4f phi9 %.4f | max|G| %.1e" % (
                "new" if new else "old", start, s.last_modal_passes, o["h"][8] - H[8],
                o["floodplain_share"][8], o["floodplain_share"][9], np.max(np.abs(G))), flush=True)
