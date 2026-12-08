"""
The fixed-channel suite (tests/mixed_regime_cases.py: every F_ case, overbank, and the in-bank U_/L_
cases; dx 200 m; plain floodplain and rough + Debord; no floor, the floor per part being refused with
relief) on a floodplain with relief: two flows with the exchange cost (both terms) and without it, and
the divided channel. Per relief, shape and position. Printed: converged (off, on); max |h_on - h_off|;
max |h_on - h_divided|; the largest floodplain share on and off; at the node of largest share the water
surface of each.
Run from this folder: PYTHONPATH=../../src:../../tests python fixed_relief.py
"""
import warnings
import numpy as np
warnings.simplefilter("ignore")
import mixed_regime_cases as C


def solve(name, fp, parts, ex, rel, shape, pos):
    s, x = C.solver(C.CASES[name], 200.0, fp)
    s._floodplain_relief, s._floodplain_shape, s._depression_position = rel, shape, pos
    s.flow_parts = parts
    s.exchange_cost = "dissipative" if ex else None
    try:
        return s.solve_flow(stability_floor=None, friction_fit=None, store=False)
    except (RuntimeError, ValueError) as e:
        return None


if __name__ == "__main__":
    print(__doc__)
    names = sorted(k for k in C.CASES if k.startswith(("F_", "U_", "L_")))
    for rel, shape, pos in ((0.1, "even", 0.0), (0.1, "even", 1.0), (0.2, "even", 0.0),
                            (0.1, "exponential", 0.0), (0.1, "exponential", 1.0),
                            (0.2, "exponential", 0.0)):
        print("\nrelief %.2f %s p %.1f" % (rel, shape, pos), flush=True)
        for fp in ("plain", "rough_debord"):
            for name in names:
                d = solve(name, fp, "divided", False, rel, shape, pos)
                a = solve(name, fp, "two", False, rel, shape, pos)
                b = solve(name, fp, "two", True, rel, shape, pos)
                tag = "  %-22s %-12s" % (name, fp)
                if a is None or b is None:
                    print("%s off %s on %s divided %s" % (tag, "ok" if a else "FAILED",
                                                         "ok" if b else "FAILED", "ok" if d else "FAILED"))
                    continue
                k = int(np.argmax(b["floodplain_share"]))
                txt = "max|on-off| %.3e" % np.max(np.abs(b["h"] - a["h"]))
                if d is not None:
                    txt += " max|on-div| %.3e" % np.max(np.abs(b["h"] - d["h"]))
                txt += " max phi on %.3f off %.3f | node %d ws on %.4f off %.4f div %s" % (
                    b["floodplain_share"].max(), a["floodplain_share"].max(), k, b["water_surface"][k],
                    a["water_surface"][k], "%.4f" % d["water_surface"][k] if d is not None else "-")
                print("%s %s" % (tag, txt), flush=True)
