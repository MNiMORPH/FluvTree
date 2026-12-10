"""The self-formed section at depths above normal depth, as a lake deepens it:
friction slope, width, flow area, velocity, Froude number and sediment flux,
for a gravel and a sand river; and the fixed-width law at the self-formed width
against the self-formed power law.

    PYTHONPATH=src python docs/analysis-backwater-unconfined/section_limits.py
"""
import numpy as np
from fluvtree.closures.gravel import GravelClosure
from fluvtree.closures.sand import SandClosure

g = 9.805
for name, c, Q, S in (("gravel D=30 mm", GravelClosure(D=0.03), 100.0, 0.005),
                      ("sand D=0.5 mm", SandClosure(D=0.5e-3, n=0.035,
                                                    tau_crit_bank=6.0),
                       12000.0, 1.5e-4)):
    h_n = float(c.channel_depth(S))
    print("%s, Q = %g m3/s, S = %g: h S_f = %.6g m, normal depth %.4g m"
          % (name, Q, S, float(c.channel_depth(1.0)), h_n))
    print("  h/h_n      S_f        b [m]     b*h [m2]   u [m/s]   Froude   Q_s [m3/s]")
    for r in (1, 2, 5, 10, 100, 1e4):
        h = r * h_n
        Sf = float(c.friction_slope_self_formed(h))
        b = float(c.channel_width(Q, Sf))
        u = Q / (b * h)
        print("  %7g  %9.3e  %9.4g  %9.4g  %8.4g  %7.4f  %9.4e"
              % (r, Sf, b, b * h, u, u / np.sqrt(g * h),
                 float(c.sediment_discharge(Q, Sf))))
    Ss = np.logspace(-6, -1, 51)
    own = c.sediment_discharge(Q, Ss)
    fixed = c.sediment_discharge_fixed_width(Q, Ss, c.channel_width(Q, Ss))
    print("  fixed-width law at the self-formed width / self-formed law - 1: "
          "largest |.| over S in 1e-6..1e-1 = %.3e" % np.max(np.abs(fixed / own - 1)))
