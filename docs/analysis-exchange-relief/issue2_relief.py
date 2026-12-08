"""
Issue #2 on a floodplain with relief: the light Y at +0.5 m, modal depth weight (fit 10/3), energy
junction (docs/analysis-exchange-cost/issue2.py). Without relief and without the cost it has two flow
solutions, node 8 over its banks by about 1 cm (the solver's start) or in bank by about 5 mm (the
divided channel's solution as the start). Per relief, shape, position and cost (off, both terms), from
four starts (the solver's; the divided channel's; the solver's depths times 1.05 and 0.95): converged,
modal passes, node 8's water over its bank top [m], phi at 8 and 9, and the wetted share F at 8.
Run from this folder: PYTHONPATH=../../src:../../tests python issue2_relief.py
"""
import warnings
import numpy as np
warnings.simplefilter("ignore")
import test_two_flow as T


def one(rel, shape, pos, cost, start):
    net, s = T._beaver_y("two")
    net.set_water_surface_bl(float(s.z_t[s._out] + s.h[s._out] + 0.5))
    s._floodplain_relief, s._floodplain_shape, s._depression_position = rel, shape, pos
    H = s.z_f - s.z_t
    if start == "divided":
        s.flow_parts = "divided"
        s.solve_flow(stability_floor=None)
        s.flow_parts, s._sig = "two", None
    elif start in ("h*1.05", "h*0.95"):
        s.h = s.h * (1.05 if start == "h*1.05" else 0.95)
    s.depth_weight = "modal"
    s.exchange_cost = "dissipative" if cost else None
    try:
        o = s.solve_flow(stability_floor=None, store=False)
    except RuntimeError as e:
        return "FAILED (%s)" % str(e)[:50]
    F8 = s._bands(np.array([o["h"][8] - H[8]]))[1][0] if rel > 0 else float(o["h"][8] > H[8])
    return "passes %2d | node 8 over bank top %+.4e m | phi8 %.4f phi9 %.4f | F8 %.4f" % (
        s.last_modal_passes, o["h"][8] - H[8], o["floodplain_share"][8], o["floodplain_share"][9], F8)


if __name__ == "__main__":
    print(__doc__)
    cfgs = [(0.0, "even", 0.0)]
    for shape in ("even", "exponential"):
        for rel in (0.05, 0.1, 0.2):
            for pos in ((0.0, 1.0) if True else (0.0,)):
                cfgs.append((rel, shape, pos))
    for rel, shape, pos in cfgs:
        for cost in (False, True):
            if not cost and pos != 0.0:
                continue                       # without the cost the position does nothing
            print("relief %.2f %-11s p %.1f cost %s" % (rel, shape, pos, "on" if cost else "off"), flush=True)
            for start in ("solver", "divided", "h*1.05", "h*0.95"):
                print("    %-8s %s" % (start, one(rel, shape, pos, cost, start)), flush=True)
