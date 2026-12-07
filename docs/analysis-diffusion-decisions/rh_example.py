"""Item 1: where the two caps pick different regimes with the hydraulic radius on.
For each case: the self-formed width b_thr and depth, and, at valley widths B below b_thr,
the flux of each rule. Usage: python rh_example.py <src dir>"""
import sys
sys.path.insert(0, sys.argv[1])
import numpy as np
from fluvtree.closures.sand import SandClosure
from fluvtree.closures.gravel import GravelClosure
cases = [("sand R_h", SandClosure(D=5e-4, n=0.035, tau_crit_bank=6.0, hydraulic_radius=True), 10.0, 2e-4),
         ("sand R_h", SandClosure(D=5e-4, n=0.035, tau_crit_bank=6.0, hydraulic_radius=True), 1000.0, 2e-4),
         ("gravel R_h", GravelClosure(D=0.03, hydraulic_radius=True), 10.0, 3e-3),
         ("gravel R_h", GravelClosure(D=0.03, hydraulic_radius=True), 1000.0, 3e-3)]
for name, c, Q, S in cases:
    b_thr = c.channel_width(Q, S)
    print("%s Q %g S %g: b_thr %.4g m, R* %.4g m, b_wide %.4g m (8 R* = %.4g)" % (
        name, Q, S, b_thr, c.channel_depth(S), b_thr * 0 + c.channel_width.__self__.__class__.channel_width(
            type(c)(**{k: getattr(c, k) for k in ("D",) + (("n", "tau_crit_bank") if "sand" in name else ())}), Q, S),
        8 * c.channel_depth(S)))
    thr = c.sediment_discharge(Q, S)
    for r in (0.99, 0.9, 0.63, 0.3, 0.1, 0.03, 0.01):
        B = r * b_thr
        wall = c.sediment_discharge_fixed_width(Q, S, B)
        h = c.flow_depth_fixed_width(Q, S, B)
        print("   B/b_thr %.2f  B %.4g m  depth %.4g m  Q_s self-formed %.4e  Q_s wall-bound at B %.4e  "
              "capped (max) picks %s" % (r, B, h, thr, wall, "wall" if abs(wall) > abs(thr) else "SELF-FORMED"))
