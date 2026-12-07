"""
Step 1: does phi > 1 at the creek's last node (9) persist on 17e5ab0? The light Y of
docs/analysis-two-flow-level-scaled/light_y_level.py (the Beaver Y of docs/analysis-two-flow/beaver_y.py,
Beaver Creek 5.93 m3/s nodes 5-9, the larger tributary 0-4, trunk 10-14), flow_parts "two", no floor,
base level raised 0.5 and 1.0 m above the outlet node's normal water surface. Cases:
  junction level/energy x friction fit 10/3 / None x split_weight None / "fitted" x depth_weight None / "modal"
(split "fitted" with junction "level" is refused by the build; modal acts only with a fit).
Printed per case: converged, iterations; phi along the creek (5-9); Q_c at node 9; the creek's water
surface; the trunk's water surface at node 10.
Run: PYTHONPATH=../../src:../analysis-two-flow python persist.py
"""
import warnings
import numpy as np
warnings.simplefilter("ignore")
import beaver_y as BY


def build(junction, split=None, depth=None):
    net, s = BY.build("divided")
    s = BY.E(net, BY.CL, resume=True, flow_parts="two", junction=junction, **BY.KW)
    s.split_weight = split
    s.depth_weight = depth
    return net, s


def raise_bl(net, s, rise):
    net.set_water_surface_bl(float(s.z_t[s._out] + s.h[s._out] + rise))


CASES = []
for junction in ("level", "energy"):
    for fit in (10 / 3, None):
        for split in (None, "fitted"):
            for depth in (None, "modal"):
                if depth == "modal" and fit is None:
                    continue
                CASES.append((junction, fit, split, depth))

if __name__ == "__main__":
    print(__doc__)
    for rise in (0.5, 1.0):
        print("\nbase level +%.1f m" % rise)
        for junction, fit, split, depth in CASES:
            net, s = build(junction, split, depth)
            raise_bl(net, s, rise)
            tag = "%-6s fit %-4s split %-6s depth %-5s" % (junction, "10/3" if fit else "None", split, depth)
            try:
                o = s.solve_flow(stability_floor=None, friction_fit=fit, store=False)
            except (RuntimeError, ValueError) as e:
                print("  %s FAILED/REFUSED: %s" % (tag, str(e)[:80]))
                continue
            phi = o["floodplain_share"]
            print("  %s it %3d | phi 5-9 %s | Qc9 %+.3f | ws 5-9 %s | ws10 %.4f" % (
                tag, s.last_flow_iterations, np.array2string(phi[5:10], precision=3),
                o["discharge_channel"][9], np.array2string(o["water_surface"][5:10], precision=4),
                o["water_surface"][10]), flush=True)
