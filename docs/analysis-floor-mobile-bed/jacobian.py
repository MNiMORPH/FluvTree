"""
A3. The Jacobian of the coupled system with the stability floor ACTING on a
mobile bed, against central differences of the residuals (the pattern of
tests/test_base_level_fields.py::_jacobian_miss).

Cases: steep_cases.py here, on 10-m nodes over 500 m (51 nodes), supply 1;
the state is the solver's start (normal flow without the floor) with each of
z_t, z_f perturbed by 1e-4 m and h by 1e-4 of itself (seed 0), dt 0.1 yr.
  held-uniform   held width, Froude 1.3 throughout
  held-break     held width, Froude 0.7 above 250 m, 1.3 below
  held-jump      held width, 1.3 above, 0.7 below, a water surface 0.5 m above
                 the outlet node's normal stage
  dyn-uniform    width on its law, cobble, S 0.04 (Froude 1.37)
  dyn-jump       width on its law, 0.04 above, 0.004 below, level 0.5 m
hydraulics_form "plain" and "scaled"; stability_floor 0.1 or none;
friction_fit 10/3.
Columns:
  floored  nodes whose depth lies where n < mu (the floor's D is acting there,
           `_floor_drop`'s second output) / nodes
  miss     largest |J - central difference| over all entries, relative to the
           largest |J| entry (the test's measure)
  e_miss   the same over the energy rows alone, relative to the largest |J|
           entry in those rows
  e_rel    largest |J - c.d.| / (|c.d.| + 1e-3 max|J_energy|) in the energy rows
  where    row kind and node of the largest energy-row miss
Central differences over 1e-6 h of the column's node.
Run: PYTHONPATH=src:tests:docs/analysis-floor-mobile-bed python docs/analysis-floor-mobile-bed/jacobian.py
"""
import sys, warnings
import numpy as np
from test_dynamic_against_base import YR
import steep_cases as SC

warnings.simplefilter("ignore")
CASES = {"held-uniform": ("held", "uniform", None), "held-break": ("held", "break", None),
         "held-jump": ("held", "jump", 0.5), "dyn-uniform": ("dynamic", "uniform", None),
         "dyn-jump": ("dynamic", "jump", 0.5)}


def make(case, form, floor=0.1, fit=10.0 / 3.0):
    kind, shape, level = CASES[case]
    return SC.make(kind, shape, 10.0, 500.0, level=level, hydraulics_form=form,
                   stability_floor=floor, friction_fit=fit)[0]


def miss(s):
    n = s._n
    rng = np.random.default_rng(0)
    zt = s.z_t + 1e-4 * rng.standard_normal(n)
    zf = s.z_f + 1e-4 * rng.standard_normal(n)
    h = s.h * (1.0 + 1e-4 * rng.standard_normal(n))
    b, dt = s.b.copy(), 0.1 * YR

    def residual(x):
        a, c, hh = x[:n], x[n:2 * n], x[2 * n:]
        return s._system(a, c, hh, s._width(hh, c - a, b, b, dt), zt, zf, b, dt, False)[0]

    bw = s._width(h, zf - zt, b, b, dt)
    J = s._system(zt, zf, h, bw, zt, zf, b, dt, True)[2].toarray()
    floored = 0
    if s._energy_floor is not None:
        H = np.maximum(zf - zt, 0.0)
        _, under = s._floor_drop(h, s._floor_raw(h, H, bw)[0], H, bw, s._energy_floor)
        floored = int(under.sum())
    x = np.concatenate([zt, zf, h])
    C = np.zeros_like(J)
    for k in range(3 * n):
        dx = 1e-6 * h[k % n]
        xp, xm = x.copy(), x.copy()
        xp[k] += dx
        xm[k] -= dx
        C[:, k] = (residual(xp) - residual(xm)) / (2.0 * dx)
    Dm = np.abs(C - J)
    e = slice(2 * n, 3 * n)
    Je = np.max(np.abs(J[e]))
    rel = Dm[e] / (np.abs(C[e]) + 1e-3 * Je)
    r, col = np.unravel_index(np.argmax(Dm[e]), Dm[e].shape)
    kinds = ("z_t", "z_f", "h")
    return dict(floored=floored, n=n, miss=Dm.max() / np.abs(J).max(), e_miss=Dm[e].max() / Je,
                e_rel=rel.max(), where="E row %d, col %s %d" % (r, kinds[col // n], col % n),
                J=J, C=C)


if __name__ == "__main__":
    print(__doc__)
    print("%-13s %-7s %-6s %9s %10s %10s %10s  %s" % ("case", "form", "floor", "floored",
                                                      "miss", "e_miss", "e_rel", "where"))
    for case in sys.argv[1:] or CASES:
        for form in ("plain", "scaled"):
            for floor in (0.1, None):
                m = miss(make(case, form, floor))
                print("%-13s %-7s %-6s %4d/%-4d %10.2e %10.2e %10.2e  %s" % (
                    case, form, floor, m["floored"], m["n"], m["miss"], m["e_miss"],
                    m["e_rel"], m["where"]), flush=True)
