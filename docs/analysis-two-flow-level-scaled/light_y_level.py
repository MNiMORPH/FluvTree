"""
The light Y (docs/analysis-split-weight/y_test.py: the Beaver Y of docs/analysis-two-flow/beaver_y.py,
Beaver Creek 5.93 m3/s, nodes 5-9, into the trunk at node 10; width mode "dynamic", held by solve_flow)
with the water level at base level at normal flow and raised 0.1, 0.5 and 1.0 m above the outlet
node's normal water surface. Flow alone (solve_flow, store=False), no floor except where named:
  div-level-floor  divided, junction "level", stability floor 0.1, fit 10/3 (the divided defaults)
  div-level        divided, junction "level", no floor, fit 10/3
  div-energy       divided, junction "energy", no floor, fit 10/3
  two-level        two flows, junction "level", fit 10/3
  two-level-1/2    two flows, junction "level", fit None
  two-energy       two flows, junction "energy", fit 10/3
Printed: converged and Newton iterations (two flows); the creek's water surface at nodes 5-9 and its
rise against the same method at normal flow; the depth over the banks at node 9 and the trunk's first
node 10; phi at node 9.
Run: PYTHONPATH=../../src:../../tests:../analysis-two-flow python light_y_level.py
"""
import warnings
import numpy as np
warnings.simplefilter("ignore")
import beaver_y as BY

RUNS = (("div-level-floor", "divided", "level", 0.1, 10 / 3), ("div-level", "divided", "level", None, 10 / 3),
        ("div-energy", "divided", "energy", None, 10 / 3), ("two-level", "two", "level", None, 10 / 3),
        ("two-level-1/2", "two", "level", None, None), ("two-energy", "two", "energy", None, 10 / 3))


def run(parts, junction, floor, fit, rise, form="plain"):
    net, s = BY.build("divided")
    s = BY.E(net, BY.CL, resume=True, flow_parts=parts, junction=junction, hydraulics_form=form, **BY.KW)
    if rise is not None:
        net.set_water_surface_bl(float(s.z_t[s._out] + s.h[s._out] + rise))
    try:
        o = s.solve_flow(stability_floor=floor, friction_fit=fit, store=False)
    except RuntimeError as e:
        return s, None
    return s, o


if __name__ == "__main__":
    print(__doc__)
    base, ws = {}, {}
    for rise in (None, 0.1, 0.5, 1.0):
        print("\nwater level at base level:", "normal flow" if rise is None else "+%.1f m" % rise)
        for tag, parts, junction, floor, fit in RUNS:
            s, o = run(parts, junction, floor, fit, rise)
            if o is None:
                print("  %-15s FAILED" % tag)
                continue
            H = s.z_f - s.z_t
            w = o["water_surface"][5:10]
            ws[(tag, rise)] = o["water_surface"]
            it = s.last_flow_iterations if parts == "two" else "-"
            line = "  %-15s it %2s | creek ws %s" % (tag, it, np.array2string(w, precision=4))
            if rise is None:
                base[tag] = w
            elif tag in base:
                line += " rise %s" % np.array2string(w - base[tag], precision=4)
            phi = o["floodplain_share"][9] if "floodplain_share" in o else np.nan
            line += " | over banks n9 %.4f n10 %.4f | phi9 %.4f" % (o["h"][9] - H[9], o["h"][10] - H[10], phi)
            print(line, flush=True)
    print("\ntwo-level minus div-level, creek water surface (nodes 5-9) and trunk (10-14) [m]:")
    for rise in (None, 0.1, 0.5, 1.0):
        a, b = ws.get(("div-level", rise)), ws.get(("two-level", rise))
        if a is not None and b is not None:
            print("  %-6s creek %s  trunk %s" % (rise, np.array2string(b[5:10] - a[5:10], precision=4),
                                                np.array2string(b[10:] - a[10:], precision=4)))
    print("\ntwo-level minus two-energy, creek water surface (nodes 5-9) [m]:")
    for rise in (None, 0.1, 0.5, 1.0):
        a, b = ws.get(("two-energy", rise)), ws.get(("two-level", rise))
        if a is not None and b is not None:
            print("  %-6s creek %s" % (rise, np.array2string(b[5:10] - a[5:10], precision=4)))
