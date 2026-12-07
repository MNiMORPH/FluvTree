"""
Step 3: the light Y test at a tributary junction. The Beaver Y of docs/analysis-two-flow/beaver_y.py
(sand, D 0.3 mm; larger tributary 93.63 m3/s at S 0.00088, nodes 0-4; Beaver Creek 5.93 m3/s at S 0.00238,
6 % of the trunk, nodes 5-9; trunk nodes 10-14; cells 100 m; valley 500 m; width mode "dynamic", held by
solve_flow). Water level at base level: normal flow, and raised 0.1, 0.5 and 1.0 m above the outlet
node's normal water surface, so that the trunk's backwater reaches the junction and the flow goes over the
banks there.

Methods (flow alone, solve_flow):
  div-floor   divided channel, stability floor 0.1, friction_fit 10/3 (the defaults)
  div         divided channel, no floor, friction_fit 10/3
  two-1/2     two flows, friction_fit None (psi 1/2 on both rows: the build as it is)
  two-split   two flows, friction_fit None, split_weight "fitted" (psi_h 1/2, psi_s of lambda)
  two-fit     two flows, friction_fit 10/3 (the fitted depth weight, floodplain row mirrored)
  two-fit-split  two flows, friction_fit 10/3, split_weight "fitted"
Printed per method: converged, Newton iterations; phi along each branch (wet nodes); the ALTERNATION of
phi along each branch, max over interior nodes j of min(|d_j|, |d_j+1|) where d_j = phi_j - phi_j-1 and
d_j, d_j+1 have opposite signs (0 if phi is monotone); the creek's water surface (nodes 5-9) and its
rise against normal flow at base level.
Then evolve: 3 steps of 1 yr from normal flow and from the level raised 0.5 m (div-floor, div,
two-1/2, two-split): parts per step, failed solves, channels born and erased.
Run: PYTHONPATH=../../src:../analysis-two-flow python y_test.py [flow|evolve]
"""
import sys, time, warnings
import numpy as np
warnings.simplefilter("ignore")
import beaver_y as BY

BRANCHES = (("trib", slice(0, 5)), ("creek", slice(5, 10)), ("trunk", slice(10, 15)))
FLOW = (("div-floor", "divided", 0.1, 10 / 3, None), ("div", "divided", None, 10 / 3, None),
        ("div-1/2", "divided", None, None, None),
        ("two-1/2", "two", None, None, None), ("two-split", "two", None, None, "fitted"),
        ("two-fit", "two", None, 10 / 3, None), ("two-fit-split", "two", None, 10 / 3, "fitted"))


def alternation(phi):
    d = np.diff(phi)
    flip = d[:-1] * d[1:] < 0
    return float(np.max(np.where(flip, np.minimum(np.abs(d[:-1]), np.abs(d[1:])), 0.0))) if d.size > 1 else 0.0


def setup(parts, rise, floor=None, split=None):
    net, s = BY.build(parts)
    if floor is not None:
        s = BY.E(net, BY.CL, resume=True, flow_parts=parts, stability_floor=floor, **BY.KW)
    s.split_weight = split
    if rise is not None:
        net.set_water_surface_bl(float(s.z_t[s._out] + s.h[s._out] + rise))
    return net, s


def phi_of(s, o):
    if "floodplain_share" in o:
        return o["floodplain_share"]
    H = s.z_f - s.z_t
    W, y, A_c, R_c, K_c, A_f, R_f, K_f = s._flow(o["h"], H, s.b, s._Qn, s._Bn)
    return K_f / (K_c + K_f)


def flow():
    base = {}
    for rise in (None, 0.1, 0.5, 1.0):
        print("\nwater level at base level:", "normal flow" if rise is None else "+%.1f m" % rise)
        for tag, parts, floor, fit, split in FLOW:
            net, s = setup(parts, rise, None, split)
            try:
                o = s.solve_flow(stability_floor=floor, friction_fit=fit, store=False)
            except RuntimeError as e:
                print("  %-13s FAILED: %s" % (tag, str(e)[:90]))
                continue
            it = s.last_flow_iterations if parts == "two" else -1
            H = s.z_f - s.z_t
            phi = phi_of(s, o)
            ws = o["water_surface"]
            print("  %-13s iterations %3s | over banks [m] %s" % (tag, it if it >= 0 else "-",
                  np.array2string(o["h"] - H, precision=3, max_line_width=200)))
            print("  %13s phi %s" % ("", np.array2string(phi, precision=4, max_line_width=200)))
            print("  %13s alternation of phi: %s" % ("", "  ".join(
                "%s %.2e" % (nm, alternation(phi[sl])) for nm, sl in BRANCHES)))
            line = "  %13s creek ws 5-9 %s" % ("", np.array2string(ws[5:10], precision=4))
            if rise is None:
                base[tag] = ws
            elif tag in base:
                line += " | rise %s" % np.array2string(ws[5:10] - base[tag][5:10], precision=4)
            print(line, flush=True)


def evolve():
    runs = (("div-floor", "divided", 0.1, None), ("div", "divided", None, None),
            ("two-1/2", "two", None, None), ("two-split", "two", None, "fitted"))
    for rise in (None, 0.5):
        print("\nevolve, water level at base level:", "normal flow" if rise is None else "+%.1f m" % rise)
        for tag, parts, floor, split in runs:
            net, s = setup(parts, rise, floor, split)
            count = [0, 0]
            newton = s._newton

            def counted(*a, **k):
                r = newton(*a, **k)
                count[0] += 1
                count[1] += int(not r[4])
                return r
            s._newton = counted
            t0, parts_, fails, ev = time.time(), [], [], []
            msg = ""
            for k in range(3):
                c1 = count[1]
                try:
                    s.evolve(1, BY.YR)
                except Exception as e:
                    msg = "step %d FAILED: %s: %s" % (k + 1, type(e).__name__, str(e)[:80])
                    break
                parts_.append(s.last_substeps)
                fails.append(count[1] - c1)
                ev.append((s.last_births, s.last_erased))
            print("  %-10s parts %s failed solves %s born/erased %s %.1f s %s" % (
                tag, parts_, fails, ev, time.time() - t0, msg), flush=True)
            if not msg and parts == "two":
                phi = s._sig * s._geometry_two(s.h, np.maximum(s.z_f - s.z_t, 0), s.b, s._Bn)["K_f"] / s._Qn
                print("  %10s phi at 3 yr %s; alternation %s" % ("", np.array2string(phi, precision=4,
                      max_line_width=200), "  ".join("%s %.2e" % (nm, alternation(phi[sl]))
                                                     for nm, sl in BRANCHES)))


if __name__ == "__main__":
    print(__doc__)
    what = sys.argv[1] if len(sys.argv) > 1 else "flow"
    flow() if what == "flow" else evolve()
