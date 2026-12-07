"""
Two flows in the scaled form against the plain form (flow_parts="two"; hydraulics_form "scaled" and
"plain"), solve_flow without the floor, fit None and 10/3: the fixed-channel overbank cases
(tests/mixed_regime_cases.py F_*, plain floodplain and rough+Debord, dx 200 m) and the light Y
(docs/analysis-split-weight/y_test.py: the Beaver Y, base level at normal flow and raised 0.1, 0.5,
1.0 m). Printed: whether each converged, the largest |h_scaled - h_plain| [m] and |phi_s - phi_p|.
Run: PYTHONPATH=../../src:../../tests:../analysis-two-flow python scaled_vs_plain.py
"""
import warnings
import numpy as np
warnings.simplefilter("ignore")
import mixed_regime_cases as C
import beaver_y as BY


def pair(make):
    out = []
    for form in ("plain", "scaled"):
        s = make()
        s.flow_parts, s.hydraulics_form = "two", form
        try:
            out.append(s.solve_flow(stability_floor=None, friction_fit=FIT, store=False))
        except RuntimeError:
            out.append(None)
    return out


print(__doc__)
for FIT in (None, 10 / 3):
    print("friction_fit", FIT)
    for name in [k for k in C.CASES if k.startswith("F_")]:
        for fp in ("plain", "rough_debord"):
            a, b = pair(lambda: C.solver(C.CASES[name], 200.0, fp)[0])
            if a is None or b is None:
                print("  %-18s %-13s plain %s scaled %s" % (name, fp, a is not None, b is not None))
                continue
            print("  %-18s %-13s |dh| %.2e  |dphi| %.2e" % (
                name, fp, np.max(np.abs(a["h"] - b["h"])),
                np.max(np.abs(a["floodplain_share"] - b["floodplain_share"]))))
    for rise in (None, 0.1, 0.5, 1.0):
        def make():
            net, s = BY.build("two")
            if rise is not None:
                net.set_water_surface_bl(float(s.z_t[s._out] + s.h[s._out] + rise))
            return s
        a, b = pair(make)
        if a is None or b is None:
            print("  light Y rise %-5s plain %s scaled %s" % (rise, a is not None, b is not None))
            continue
        print("  light Y rise %-5s |dh| %.2e  |dphi| %.2e" % (
            rise, np.max(np.abs(a["h"] - b["h"])),
            np.max(np.abs(a["floodplain_share"] - b["floodplain_share"]))))
