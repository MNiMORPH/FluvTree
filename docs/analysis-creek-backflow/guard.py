"""
Step 5 (a measurement for a proposal, nothing in src): does a guard in Newton's line search that refuses
any trial state with Q_c < 0 or Q_f < 0 at a wet node (0 <= phi <= 1) steer the solver's start to the
good root? The guard is applied here by wrapping _energy_rows_two on the instance: a trial with a part
flowing upstream returns non-finite rows, which the line search already refuses.
The start is the solver's (sigma of the divided split, 0 <= phi <= 1).
Cases (no floor): the Y at +1.0 m, fit None, split None, both junctions; the creek alone, split fitted,
fit None, at the levels where the solver's start found phi4 > 1 or < 0 (+0.75, +0.90, +0.95 m) and fit
10/3 (+0.75, +0.90, +1.00 m).
Run: PYTHONPATH=../../src:../analysis-two-flow python guard.py
"""
import warnings
import numpy as np
warnings.simplefilter("ignore")
from rows import prepare
from outlet_alone import creek


def guard(s):
    rows = s._energy_rows_two

    def guarded(zt, zf, h, sig, b, partials=False):
        G, J = rows(zt, zf, h, sig, b, partials)
        p = s._parts_two(h, sig, np.maximum(zf - zt, 0), b, s._Qn, s._Bn)
        wet = s._Qn > 0
        if np.any((p["Qc"][wet] < 0) | (p["Qf"][wet] < 0)):
            G = np.full_like(G, np.nan)
        return G, J
    s._energy_rows_two = guarded


def phi_at(s, h, sig, j):
    p = s._parts_two(h, sig, np.maximum(s.z_f - s.z_t, 0), s.b, s._Qn, s._Bn)
    return p["Qf"][j] / s._Qn[j]


if __name__ == "__main__":
    print(__doc__)
    print("the Y, +1.0 m, fit None, split None:")
    for junction in ("level", "energy"):
        for g in (False, True):
            net, s = prepare(junction, None)
            if g:
                guard(s)
            h0 = s.h.copy()
            h, sig, ok = s._flow_once_two(h0.copy(), s._sigma_start(h0), tol=1e-9, max_iter=200)
            print("  %-6s guard %-5s converged %-5s it %3d phi9 %.4f" % (
                junction, g, ok, s.last_flow_iterations, phi_at(s, h, sig, 9)), flush=True)
    print("the creek alone, solver's start:")
    for tag, split, fit, rises in (("fit None, split fitted", "fitted", None, (0.75, 0.90, 0.95)),
                                   ("fit 10/3", None, 10 / 3, (0.75, 0.90, 1.00))):
        for rise in rises:
            for g in (False, True):
                s, level = creek(split, rise)
                if g:
                    guard(s)
                try:
                    o = s.solve_flow(stability_floor=None, friction_fit=fit, store=False)
                    res = "phi4 %.4f, ws4 - level %+.4f" % (o["floodplain_share"][4], o["water_surface"][4] - level)
                except RuntimeError:
                    res = "FAILED"
                print("  %-22s +%.2f m guard %-5s %s" % (tag, rise, g, res), flush=True)
