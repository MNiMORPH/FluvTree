"""
Jacobians of the flow rows (``_energy_rows``) and of the coupled system
(``_system`` through ``_reduced``, widths on their own law) against central
differences, with junction="level" and the Froude fade (froude_fade_width 0, the
ideal form, and 0.1), in and near the band, with and without the floor
(stability_floor 0.1) and the fitted weight (friction_fit 10/3), in both
hydraulics forms ("plain", "scaled").

States (all off any solution, so that every term is exercised):
  Y4:1  the gravel Y of docs/analysis-confluence-flow (160 + 40 m3/s in 100 m,
        trunk 200 m3/s in 200 m, sub+sub>sup, 1,000-m nodes, width held), at
        the normal depths times 1 + 5 % noise; the trunk's first node depth h_m
        set to a multiple r of tributary 0's critical depth (0.639 m): r 0.6
        (below the band: section below at critical depth), 0.98 and 1.03
        (inside the band of 0.1: x = 1 - Fr^2 = -0.06 and +0.085), 1.5 (above).
  sandY the sand Y of tests/test_dynamic_confluence.py (8,000 + 4,000 m3/s,
        2-km nodes, width following its law), its state of that file's
        Jacobian test, with h_m set to r times tributary 0's critical depth.
Columns: every column for _energy_rows (Y4:1 only); for _system the three
blocks (z_t, z_f, h) of the last two nodes of each tributary and the first
two of the trunk. Printed: largest |J - C| / largest |C| over the rows named
(all rows, the tributaries' last nodes' energy rows, the sediment rows of the
tributaries' last nodes and of the trunk's first node). Steps: 1e-6 of the
depth (energy rows), 1e-5 m or 1e-5 of the depth (coupled).

Run: PYTHONPATH=src:tests python docs/analysis-section-below/jacobians.py
"""
import os
import sys
import warnings

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tests"))
import test_junction_level as TJ          # noqa: E402
import test_dynamic_confluence as T       # noqa: E402
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver   # noqa: E402

print(__doc__)


def miss(J, C, rows):
    scale = np.max(np.abs(C[rows]))
    return np.max(np.abs(J[rows] - C[rows])) / scale if scale > 0 else 0.0


def energy_check(s, h):
    n = s._n
    J = s._energy_rows(s.z_t, s.z_f, h, s.b, True)[1].toarray()
    C = np.zeros_like(J)
    for k in range(n):
        e = 1e-6 * h[k]
        hp, hm = h.copy(), h.copy()
        hp[k] += e
        hm[k] -= e
        C[:, k] = (s._energy_rows(s.z_t, s.z_f, hp, s.b)[0]
                   - s._energy_rows(s.z_t, s.z_f, hm, s.b)[0]) / (2 * e)
    return miss(J, C, slice(0, n)), miss(J, C, s._trib_end)


def system_check(s, x, dt, cols_nodes):
    n = s._n
    old = (s.z_t, s.z_f, s.b)
    s._closed_fixed = np.zeros(n, bool)
    res, b, J = s._reduced(x[:n], x[n:2 * n], x[2 * n:], s.b.copy(), old, dt, True)
    J = J.toarray()
    cols = [blk * n + c for blk in range(3) for c in cols_nodes]
    C = np.zeros((3 * n, len(cols)))
    for q, k in enumerate(cols):
        e = 1e-5 * (1.0 if k < 2 * n else x[k])
        y, z = x.copy(), x.copy()
        y[k] += e
        z[k] -= e
        C[:, q] = (s._reduced(y[:n], y[n:2 * n], y[2 * n:], b, old, dt, False)[0]
                   - s._reduced(z[:n], z[n:2 * n], z[2 * n:], b, old, dt, False)[0]) / (2 * e)
    Jc = J[:, cols]
    t, m = s._trib_end, s._down[s._trib_end[0]]
    sed = np.concatenate([t, [m], n + t, [n + m]])
    return miss(Jc, C, slice(None)), miss(Jc, C, 2 * n + t), miss(Jc, C, sed)


OPTS = {"none": {}, "floor": dict(stability_floor=0.1), "fit": dict(friction_fit=10.0 / 3.0),
        "floor+fit": dict(stability_floor=0.1, friction_fit=10.0 / 3.0)}
worst = 0.0
for form in ("plain", "scaled"):
    for delta in (0.0, 0.1):
        for oname, opt in OPTS.items():
            for r in (0.6, 0.98, 1.03, 1.5):
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    s = TJ._solver("sub", "sub", "sup", 1000.0, "level", hydraulics_form=form,
                                   froude_fade_width=delta, **opt)
                n, t = s._n, s._trib_end
                m = s._down[t[0]]
                hc = s._critical_depth(s._Qn[t[0]], s.b[t[0]])
                h = s.h * (1.0 + 0.05 * np.random.default_rng(0).standard_normal(n))
                h[m] = r * hc
                e_all, e_t = energy_check(s, h)
                x = np.concatenate([s.z_t, s.z_f, h])
                cols = [t[0] - 1, t[0], t[1] - 1, t[1], m, m + 1]
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    c_all, c_t, c_sed = system_check(s, x, 0.5 * T.YR, cols)
                worst = max(worst, e_all, e_t, c_all, c_t, c_sed)
                print("Y4:1  %-6s delta %.1f %-9s r %.2f | energy rows all %.1e ends %.1e | "
                      "system all %.1e ends %.1e sediment %.1e"
                      % (form, delta, oname, r, e_all, e_t, c_all, c_t, c_sed), flush=True)
            for r in (0.9, 0.98, 1.5):
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    s = EvolvingChannelSolver(T._network(8000.0, 4000.0), T.SAND, Xi=0.1,
                                              k_w=T._k_w(1e-2), junction="level",
                                              hydraulics_form=form, froude_fade_width=delta, **opt)
                n, NT = s._n, T.NT
                t = s._trib_end
                m = s._down[t[0]]
                eta = 1.1 + 0.05 * np.sin(0.7 * np.arange(n))
                h = 0.93 * s.h
                hc = s._critical_depth(s._Qn[t[0]], s.b[t[0]])
                h[m] = r * hc
                x = np.concatenate([s.z_t, s.z_t + eta * h, h])
                cols = [NT - 2, NT - 1, 2 * NT - 2, 2 * NT - 1, 2 * NT, 2 * NT + 1]
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    c_all, c_t, c_sed = system_check(s, x, 0.5 * T.YR, cols)
                worst = max(worst, c_all, c_t, c_sed)
                print("sandY %-6s delta %.1f %-9s r %.2f | system all %.1e ends %.1e sediment %.1e"
                      % (form, delta, oname, r, c_all, c_t, c_sed), flush=True)
print("largest miss of all lines: %.1e" % worst)
