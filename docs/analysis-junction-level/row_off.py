"""
The quantities the first two tests of tests/test_junction_level.py read,
under both rules: (a) the level rule's row of each tributary's last node,
written out from single sections (psi 1/2, no floor), at the flow solution
(sub+sub>sub 4:1, 1,000-m nodes, solve_flow without floor or fit); (b)
tributary 0's water surface against tributary 0 alone with the water level
of the network's solution at the trunk's first node (sub+sub>sup 4:1,
100-m nodes, solve_flow defaults: floor 0.1, fit 10/3), largest |difference|.

Run: PYTHONPATH=src:tests python docs/analysis-junction-level/row_off.py
"""
import warnings

import numpy as np

import mixed_regime_cases as C
import test_junction_level as TJ
from fluvtree.closures.gravel import GravelClosure
from fluvtree.processes import build_network
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

print(__doc__)
for junction in ("level", "energy"):
    s = TJ._solver("sub", "sub", "sub", 1000.0, junction)
    out = s.solve_flow(stability_floor=None, friction_fit=None)
    row = TJ._row_by_hand(s, s.z_t, s.z_f, out["h"], s.b)
    s = TJ._solver("sub", "sub", "sup", 100.0, junction)
    out = s.solve_flow()
    t, m = s._trib_end[0], s._down[s._trib_end[0]]
    xs, zts, Qs, bs, S = TJ._y("sub", "sub", "sup", 100.0)
    nw = build_network([[]], [[]], x=[xs[0].copy()], z=[zts[0] + C.DEEP],
                       Q=[np.full(xs[0].size, Qs[0])], B=[np.full(xs[0].size, 3.0 * bs[0])],
                       S0=float(S[0]), x_bl=TJ.LR, z_bl=float(s.z_t[m] + C.DEEP), Q_s_0=1.0)
    nw.set_segment_field(0, "b_engineered", np.full(xs[0].size, bs[0]))
    nw.set_segment_field(0, "thalweg", zts[0])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        one = EvolvingChannelSolver(nw, GravelClosure(D=C.D), Xi=0.1, width="fixed", g=C.G,
                                    water_level=float(out["water_surface"][m]))
    alone = one.solve_flow()
    print("junction %-6s (a) level rows by hand %s m   (b) largest |water surface - alone| %.3e m"
          % (junction, ", ".join("%.3e" % v for v in row),
             np.max(np.abs(alone["water_surface"] - out["water_surface"][:t + 1]))))
