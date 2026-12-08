"""The sand backwater at fixed width (analysis-partial-inertia/sand_backwater_options.py:
water level 3 m above the valley floor at base level, 500 yr in 5-yr steps) on
cells of 4,000, 2,000, 1,000 and 500 m, under the defaults, with
`_friction_fit = 10/3`, and with that and `_outlet_fit = True`, which makes the
reach to base level a reach like the others (second order for the flow;
without it that reach takes the outlet node's own friction slope). Printed: the rise of the valley's mean bed at x = 0, 100 and
196 km [m] (nodes common to all four), and the starting depth at 196 km [m].
Run: PYTHONPATH=src:tests python docs/analysis-fixed-channel/sand_outlet_refinement.py"""
import warnings, numpy as np
from test_dynamic_against_base import RIVERS, YR, x_bl, k_w_for_widening_time
from fluvtree.processes import build_network
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
print(__doc__)
r = RIVERS["sand"]; L = x_bl(r)
def network(X, Qs, b=None):
    nw = build_network([[]], [[]], x=[X.copy()], z=[r["S0"] * (L - X)], Q=[np.full(X.size, r["Q"])],
                       B=[np.full(X.size, r["B"])], S0=r["S0"], x_bl=L, z_bl=0.0, Q_s_0=Qs)
    if b is not None: nw.set_segment_field(0, "b_engineered", b)
    return nw
first = EvolvingChannelSolver(network(r["X"], 1e-6), r["c"], Xi=0.1, k_w=k_w_for_widening_time(r, 0.07))
sec = first._section(first.h, first.z_f - first.z_t, first.b); Qs = float((sec["Qc"] + sec["Qf"])[0]); b0 = float(first.b[0])
print("reach %.0f km; supply %.6g m3/s; width %.4f m" % (L / 1e3, Qs, b0))
import os
for fit, OUTLET in ((None, False), (10 / 3, False), (10 / 3, True)):
    for dx in (4000.0, 2000.0, 1000.0, 500.0):
        X = np.arange(0.0, L - 0.5 * dx, dx)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            s = EvolvingChannelSolver(network(X, Qs, np.full(X.size, b0)), r["c"], Xi=0.1, width="fixed", water_level=3.0)
            s._friction_fit, s._outlet_fit = (fit or None), fit is not None and OUTLET
            m0 = (s.b * s.z_t + (s._Bn - s.b) * s.z_f) / s._Bn
            k = [int(np.searchsorted(X, v)) for v in (0.0, 100e3, 196e3)]
            h0 = s._flow_only(tol=1e-9, max_iter=100)[0][k[2]]
            s.evolve(100, 5 * YR)
        m = (s.b * s.z_t + (s._Bn - s.b) * s.z_f) / s._Bn - m0
        print("%-11s dx %5g: rise at 0, 100, 196 km: %.4f %.4f %.4f | flow depth at 196 km at the start %.4f"
              % ("defaults" if fit is None else "fit, outlet" if OUTLET else "fit", dx, m[k[0]], m[k[1]], m[k[2]], h0), flush=True)
