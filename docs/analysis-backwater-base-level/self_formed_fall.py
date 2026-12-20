"""
A side observation, not part of the change: a self-formed (not wall-bound) sand
reach under backwater with a normal outlet, after base level falls 1 m in
100 yr and is then held, against the same run under normal flow. It uses only
``network.set_z_bl`` between calls, so it runs on main (b1d4be3) as well:

    PYTHONPATH=src python docs/analysis-backwater-base-level/self_formed_fall.py [dt in yr] [tol]
    PYTHONPATH=~/models/FluvTree-release/src python docs/analysis-backwater-base-level/self_formed_fall.py
"""
import sys
import warnings

import numpy as np

from fluvtree.closures.sand import SandClosure
from fluvtree.hydraulics import GraduallyVariedFlow
from fluvtree.processes import build_network
from fluvtree.solvers import FiniteVolumeSolver

YR = 3.15e7
SAND = SandClosure(D=0.5e-3, n=0.035, tau_crit_bank=6.0)
N, dx, S0, Qw, B = 40, 500.0, 1.5e-4, 300.0, 1500.0
X = dx * np.arange(N)
X_BL = dx * N
Z0 = S0 * (X_BL - X)
b = float(SAND.channel_width(Qw, S0))
QS0 = float(SAND.sediment_discharge_fixed_width(Qw, S0, b))
T = 100 * YR
dt_yr = float(sys.argv[1]) if len(sys.argv) > 1 else 5.0
tol = float(sys.argv[2]) if len(sys.argv) > 2 else 1e-6
dt = dt_yr * YR
print("reach: %d nodes, dx %g m, S0 %g, Q %g m3/s, valley %g m, self-formed width "
      "%.1f m, normal depth %.2f m; base level falls 1 m in 100 yr, then held; "
      "dt %g yr, tol %g" % (N, dx, S0, Qw, B, b, float(
          SAND.flow_depth_fixed_width(Qw, S0, b)), dt_yr, tol))
warnings.simplefilter("ignore")
for level in ("normal", None):
    rn = build_network([[]], [[]], [X], [Z0.copy()], [np.full(N, Qw)],
                       [np.full(N, B)], x_bl=X_BL, z_bl=0.0, Q_s_0=QS0)
    s = FiniteVolumeSolver(rn, SAND, hydraulics=None if level is None
                           else GraduallyVariedFlow(level))
    t = 0.0
    marks = [int(round(y / dt_yr)) for y in (100, 200, 500, 1000, 2000)]
    for k in range(marks[-1]):
        t += dt
        rn.set_z_bl(-min(t, T) / T)
        s.evolve(1, dt, tol=tol)
        if k + 1 in marks:
            dz = np.asarray(rn.get_segment_field(0, "z")) - Z0
            more = "" if level is None else "; h head %.2f outlet %.2f m; b head %.1f outlet %.1f m" % (
                rn.get_segment_field(0, "h")[0], rn.get_segment_field(0, "h")[-1],
                rn.get_segment_field(0, "b")[0], rn.get_segment_field(0, "b")[-1])
            print("%-22s t %5d yr: bed change head %+.3f, middle %+.3f, outlet %+.3f m%s"
                  % ("backwater, normal outlet" if level else "normal flow",
                     round(t / YR), dz[0], dz[20], dz[-1], more))
