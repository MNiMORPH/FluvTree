"""
Step 4: is the reversal a junction effect or an outlet effect? Beaver Creek ALONE (5.93 m3/s, S 0.00238,
nodes 0-4, cells 100 m, valley 500 m; its normal-flow channel as in beaver_y.build's reach), flow_parts
"two", no floor, friction_fit None, split_weight None and "fitted", with the water level at base level
raised above the outlet node's normal water surface by 0.0 to 1.0 m. At the outlet the channel's row
alone ends on the level (as the level junction's does); the floodplain at the outlet node has only the
row of the reach above it.
Printed: converged, phi along the creek, Q_c at the outlet node, the outlet node's water surface less
the water level given, and the outlet floodplain's energy level less the water level given.
Run: PYTHONPATH=../../src:../analysis-two-flow python outlet_alone.py
"""
import warnings
import numpy as np
warnings.simplefilter("ignore")
import beaver_y as BY
from fluvtree.processes import build_network

Q, S = BY.Q2, BY.S2


def creek(split, rise):
    x = np.arange(5) * BY.DX
    z = S * (5 * BY.DX - x)
    n = build_network([[]], [[]], x=[x], z=[z], Q=[np.full(5, Q)], B=[np.full(5, BY.BV)], S0=S,
                      x_bl=5 * BY.DX, z_bl=0.0, water_surface_bl="normal")
    s = BY.E(n, BY.CL, **BY.KW)
    b, h = float(s.b[2]), float(s.h[2])
    seg = n.segment_ids[0]
    n.set_segment_field(seg, "thalweg", z - h)
    n.set_segment_field(seg, "b", np.full(5, b))
    n.set_segment_field(seg, "h", np.full(5, h))
    s = BY.E(n, BY.CL, resume=True, flow_parts="two", **BY.KW)
    s.split_weight = split
    level = float(s.z_t[s._out] + s.h[s._out] + rise)
    n.set_water_surface_bl(level)
    return s, level


if __name__ == "__main__":
    print(__doc__)
    for split in (None, "fitted"):
        print("\nsplit_weight %s" % split)
        for rise in (0.0, 0.25, 0.5, 0.75, 1.0):
            s, level = creek(split, rise)
            try:
                o = s.solve_flow(stability_floor=None, friction_fit=None, store=False)
            except RuntimeError as e:
                print("  +%.2f m FAILED" % rise)
                continue
            phi = o["floodplain_share"]
            print("  +%.2f m: phi 0-4 %s | Q_c4 %+.3f | ws4 - level %+.4f | floodplain energy 4 - level %+.4f"
                  % (rise, np.array2string(phi, precision=3), o["discharge_channel"][4],
                     o["water_surface"][4] - level, o["energy_head_floodplain"][4] - level), flush=True)


def continuation():
    """Each case from +0.00 to +1.00 m by 0.05, each solve from the one before (solve_flow with
    store=True carries h and sigma), and once from the solver's own start at each level."""
    print("\ncontinuation in the level given (each from the last) and from the solver's start:")
    for tag, split, depth, fit in (("fit None, split None", None, None, None),
                                   ("fit None, split fitted", "fitted", None, None),
                                   ("fit 10/3 (split carried)", None, None, 10 / 3),
                                   ("fit 10/3, depth modal", None, "modal", 10 / 3)):
        print("  %s" % tag)
        s, level0 = creek(split, 0.0)
        s.depth_weight = depth
        for k in range(21):
            rise = 0.05 * k
            s.network.set_water_surface_bl(level0 + rise)
            try:
                o = s.solve_flow(stability_floor=None, friction_fit=fit, store=True)
                cont = "phi4 %7.3f Q_c4 %+8.3f ws4 - level %+.4f" % (
                    o["floodplain_share"][4], o["discharge_channel"][4], o["water_surface"][4] - level0 - rise)
            except RuntimeError:
                cont = "FAILED"
            f, _ = creek(split, rise)
            f.depth_weight = depth
            try:
                o2 = f.solve_flow(stability_floor=None, friction_fit=fit, store=False)
                fresh = "phi4 %7.3f" % o2["floodplain_share"][4]
            except RuntimeError:
                fresh = "FAILED"
            print("    +%.2f m: continued %s | solver's start %s" % (rise, cont, fresh), flush=True)


if __name__ == "__main__":
    continuation()
