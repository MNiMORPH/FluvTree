"""
The fixed-channel suite (tests/mixed_regime_cases.py) under two flows with and without the exchange
cost (both terms), against the divided channel: every F_ case (overbank) and the in-bank U_/L_ cases,
dx 200 m, plain floodplain and rough + Debord. Flow alone, no floor (and the floor 0.1 per part where
the unfloored solves fail). Printed: converged; max |h_on - h_off|; max |h_on - h_divided| (in bank:
the identity); the largest floodplain share; at the node of largest share, the water surface
of each (stage at the same discharge: the stage-discharge effect).
Run from this folder: PYTHONPATH=../../src:../../tests python fixed.py
"""
import warnings
import numpy as np
warnings.simplefilter("ignore")
import mixed_regime_cases as C


def solve(name, fp, parts, ex, floor):
    s, x = C.solver(C.CASES[name], 200.0, fp)
    s.flow_parts = parts
    s.exchange_cost = "dissipative" if ex else None
    try:
        return s.solve_flow(stability_floor=floor, friction_fit=None, store=False)
    except (RuntimeError, ValueError) as e:
        return None


if __name__ == "__main__":
    print(__doc__)
    names = sorted(k for k in C.CASES if k.startswith(("F_", "U_", "L_")))
    for fp in ("plain", "rough_debord"):
        for name in names:
            for floor in (None, 0.1):
                d = solve(name, fp, "divided", False, floor)
                a = solve(name, fp, "two", False, floor)
                b = solve(name, fp, "two", True, floor)
                if a is None and b is None and floor is None:
                    continue
                tag = "%-22s %-12s floor %-4s" % (name, fp, floor)
                if a is None or b is None:
                    print("%s off %s on %s" % (tag, "ok" if a else "FAILED", "ok" if b else "FAILED"))
                    break
                k = int(np.argmax(b["floodplain_share"]))
                txt = "max|on-off| %.3e" % np.max(np.abs(b["h"] - a["h"]))
                if d is not None:
                    txt += " max|on-div| %.3e" % np.max(np.abs(b["h"] - d["h"]))
                txt += " max phi on %.3f off %.3f | node %d ws on %.4f off %.4f div %s" % (
                    b["floodplain_share"].max(), a["floodplain_share"].max(), k, b["water_surface"][k],
                    a["water_surface"][k], "%.4f" % d["water_surface"][k] if d is not None else "-")
                print("%s %s" % (tag, txt), flush=True)
                break
