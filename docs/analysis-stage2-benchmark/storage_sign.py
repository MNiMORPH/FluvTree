"""Does a surplus of sediment raise the bed, in the solver's own linearization?

At the start of a run with the supply doubled, the head cell holds a surplus. The
first Newton correction of the reduced system (width on its own equation; solver at
db1a23d) is printed for the head cell against the step length: the change of
thalweg, floodplain, flow depth [m], and the change of width that follows [m]
(from a trial state one millionth of the correction away). A negative thalweg
correction means that, to store more sediment, the linearized system lowers the
bed: the bed's rise releases more sediment from the banks than it stores.
Rivers: gravel and sand of tests/test_dynamic_against_base.py; sand again with
cells of 40 km; each at fast banks (widening time 1e-6 yr) and, for sand, at a
widening time of 100 yr.
"""
import numpy as np
from scipy.sparse.linalg import spsolve
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

sand = RIVERS["sand"]
long_cells = dict(sand); long_cells["X"] = np.arange(0.0, 4000e3 + 1.0, 40e3)
cases = (("gravel, 1-km cells, fast banks", RIVERS["gravel"], 1e-6, None),
         ("sand, 2-km cells, fast banks", sand, 1e-6, None),
         ("sand, 40-km cells, fast banks", long_cells, 1e-6, None),
         ("sand, 2-km cells, T_w = 100 yr, k_n = 0", sand, 100.0, 0.0))
for label, r, years, k_n in cases:
    s = EvolvingChannelSolver(net(r, 2.0), r["c"], Xi=1.0, k_w=k_w_for_widening_time(r, years), k_n=k_n)
    n = s._n
    print(f"\n{label}: head cell b {s.b[0]:.1f} m, h {s.h[0]:.3f} m, backwater length / cell "
          f"{s.h[0] / r['S0'] / (r['X'][1] - r['X'][0]):.2f}")
    print(f"{'dt [yr]':>9} {'surplus [m]':>12} | {'d z_t':>10} {'d z_f':>10} {'d h':>10} {'d b':>10}")
    for dt_yr in (1e-4, 1e-2, 0.05, 0.1, 0.3, 1.0, 10.0, 100.0):
        old = (s.z_t, s.z_f, s.b)
        x = (s.z_t.copy(), s.z_f.copy(), s.h.copy())
        res, b, J = s._reduced(*x, s.b.copy(), old, dt_yr * YR, True)
        step = spsolve(J, -res)
        e = 1e-6
        b2 = s._width(x[2] + e * step[2 * n:], (x[1] + e * step[n:2 * n]) - (x[0] + e * step[:n]), b, s.b, dt_yr * YR)
        print(f"{dt_yr:>9g} {-res[0]:>12.3e} | {step[0]:>10.3e} {step[n]:>10.3e} {step[2 * n]:>10.3e} {(b2[0] - b[0]) / e:>10.3e}")
