"""
Item 2: the Jacobians with junction="level" against central differences of
the residuals.

(a) Flow alone, ``_energy_rows``: the confluence harness's Y (fixed width,
    depth for radius), 4:1, nodes 1,000 m apart (every column) and 10 m
    apart (the columns of the last three nodes of each tributary and the
    first three of the trunk), at a state off the solution (depths times
    1 + 0.05 N(0, 1), seed 0). Step 1e-6 of the depth.
(b) Coupled system, ``_system``: the same networks and state, and the
    thalweg and floodplain moved by 0.02 N(0, 1) m (the floodplain as
    thalweg plus bank height times 1 + 0.02 N(0, 1)); on 10-m nodes the
    thalweg's and the depth's moves are 1/100 of these, so that no energy
    line rises between two nodes (where it does, ``_system`` has no faces
    and returns no Jacobian), and about the solved flow (``_flow_only``,
    junction="level") rather than the start; the same columns as in (a) (z_t,
    z_f: step 1e-5 m; h: 1e-6 of the depth). Width held (width="fixed").
(c) Coupled system with the width following (the dynamic sand Y of
    tests/test_dynamic_confluence.py, 8,000 + 4,000 m3/s, banks of widening
    time 0.01 yr, the state set as in its Jacobian test: banks 1.1 + 0.05
    sin(0.7 i) times the depth, depth 0.93 of the start), every column, by
    ``_reduced`` as that test does.
Cases: sub+sub>sub (all subcritical), sup+sub>sub (tributary 1
supercritical, Froude 1.3) and sub+sub>sup (trunk supercritical: the section
below tributary 1, 1.6 m2/s at the trunk's depth, is supercritical), each
with no option, fitted weight alone, floor alone, floor and fit. Number:
largest |J - central difference| over the energy rows, divided by the
largest |J| in those rows; and the same over the two tributaries' last rows
alone. "floored": at how many of the two sections below the tributaries the
floor acts at that state. "without": the junction rows' miss with the
derivatives of ``_junction_rows`` set to zero (the check reads them).

Run: PYTHONPATH=src:tests python docs/analysis-junction-level/jacobians.py
"""
import os
import sys
import warnings

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import level_cases as LC                # noqa: E402

N = LC.N
OPTS = {"none": dict(_energy_floor=None, _friction_fit=None),
        "fit": dict(_energy_floor=None, _friction_fit=10.0 / 3.0),
        "floor": dict(_energy_floor=0.1, _friction_fit=None),
        "floor+fit": dict(_energy_floor=0.1, _friction_fit=10.0 / 3.0)}

print(__doc__)
print("Provenance:", N.provenance())


def miss(J, F, rows):
    return np.max(np.abs(J[rows] - F[rows])) / np.max(np.abs(J[rows]))


def columns(s):
    if s._n < 100:
        return np.arange(s._n)
    t, m = s._trib_end, s._down[s._trib_end][0]
    return np.concatenate([t - 2, t - 1, t, [m, m + 1, m + 2]])


def flow_only(s):
    n = s._n
    rng = np.random.default_rng(0)
    h = s.h * (1.0 + 0.05 * rng.standard_normal(n))
    zt, zf, b = s.z_t, s.z_f, s.b
    J = s._energy_rows(zt, zf, h, b, True)[1].toarray()
    F = J.copy()
    for k in columns(s):
        e = 1e-6 * h[k]
        hp, hm = h.copy(), h.copy()
        hp[k] += e
        hm[k] -= e
        F[:, k] = (s._energy_rows(zt, zf, hp, b)[0] - s._energy_rows(zt, zf, hm, b)[0]) / (2 * e)
    return J, F


def coupled(s, x, old, dt, b0):
    n = s._n
    s._closed_fixed = np.zeros(n, bool)

    def red(y, jac):
        return s._reduced(y[:n], y[n:2 * n], y[2 * n:], b0, old, dt, jac)
    res, b, J = red(x, True)
    if J is None:                       # no faces at this state: no Jacobian
        return None, None
    J = J.toarray()
    F = J.copy()
    for k in np.concatenate([c + columns(s) for c in (0, n, 2 * n)]):
        e = 1e-5 if k < 2 * n else 1e-6 * x[k]
        y, z = x.copy(), x.copy()
        y[k] += e
        z[k] -= e
        F[:, k] = (red(y, False)[0] - red(z, False)[0]) / (2 * e)
    return J, F


def floored(s, h):
    H = np.maximum(s.z_f - s.z_t, 0.0)
    hv = s._junction_below(h, s.z_f - s.z_t, s.b)[0]
    return int(s._floor_drop(hv, s._floor_raw(hv, H, s.b)[0], H, s.b, 0.1)[1][s._trib_end].sum())


def without(s, run):
    """``run`` with the derivatives of the junction terms set to zero."""
    real = type(s)._junction_rows

    def bare(self, *a, **k):
        t, part, der = real(self, *a, **k)
        return t, part, None if der is None else {key: 0.0 * v for key, v in der.items()}
    type(s)._junction_rows = bare
    try:
        return run()
    finally:
        type(s)._junction_rows = real


def one(s, o):
    for k, v in o.items():
        setattr(s, k, v)
    s._outlet_fit = o["_friction_fit"] is not None
    n, t = s._n, s._trib_end
    J, F = flow_only(s)
    rng = np.random.default_rng(0)
    h = s.h * (1.0 + 0.05 * rng.standard_normal(n))
    c = min(1.0, float(s._Ldown.min()) / 1000.0)  # on short cells, smaller: no energy rising
    zt = s.z_t + 0.02 * c * rng.standard_normal(n)
    zf = zt + (s.z_f - s.z_t) * (1.0 + 0.02 * rng.standard_normal(n))
    base, ok = s._flow_only(max_iter=200) if c < 1.0 else (s.h, True)
    h = base * (1.0 + 0.05 * c * (h / s.h - 1.0) / 0.05)
    x = np.concatenate([zt, zf, h])
    J2, F2 = coupled(s, x, (zt, zf, s.b), 0.1 * 3.15576e7, s.b.copy())
    rows = 2 * n + np.arange(n)
    if J2 is None:
        sec = s._section(h, zf - zt, s.b)
        S_face = s._face_slope(zt, sec)
        refused = "; _system refuses the state: face slopes <= 0 below nodes %s (%s)" % (
            list(s._inn[S_face <= 0]), ", ".join("%.2e" % v for v in S_face[S_face <= 0]))
        return (miss(J, F, slice(0, n)), miss(J, F, t), np.nan, np.nan,
                floored(s, h) if o["_energy_floor"] else 0, refused)
    return (miss(J, F, slice(0, n)), miss(J, F, t), miss(J2, F2, rows), miss(J2, F2, 2 * n + t),
            floored(s, h) if o["_energy_floor"] else 0, "")


for case, dx in ((("sub", "sub", "sub"), 1000.0), (("sup", "sub", "sub"), 1000.0),
                 (("sub", "sub", "sup"), 1000.0), (("sub", "sub", "sub"), 10.0),
                 (("sup", "sub", "sub"), 10.0), (("sub", "sub", "sup"), 10.0)):
    nc = N.NetCase(*case, ratio="4:1")
    for name, o in OPTS.items():
        s, xs = LC.solver(nc, dx, "level")
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            a_all, a_t, b_all, b_t, fl, note = one(s, o)
            bare = without(s, lambda: one(s, o))
        print("%-16s dx %5g %-9s (a) energy rows %.1e, junction rows %.1e (without %.1e)   "
              "(b) energy rows %.1e, junction rows %.1e (without %.1e); floored %d%s"
              % (nc.name, dx, name, a_all, a_t, bare[1], b_all, b_t, bare[3], fl, note), flush=True)

# (c) the width following
sys.path.insert(0, os.path.join(LC.HERE, "..", "..", "tests"))
import test_dynamic_confluence as T     # noqa: E402
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver  # noqa: E402
for name, o in OPTS.items():
    rn = T._network(8000.0, 4000.0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = EvolvingChannelSolver(rn, T.SAND, Xi=0.1, k_w=T._k_w(1e-2), junction="level",
                                  stability_floor=o["_energy_floor"],
                                  friction_fit=o["_friction_fit"])
        n, dt = s._n, 0.5 * T.YR
        eta = 1.1 + 0.05 * np.sin(0.7 * np.arange(n))
        h = 0.93 * s.h
        x = np.concatenate([s.z_t, s.z_t + eta * h, h])
        J, F = coupled(s, x, (s.z_t, s.z_f, s.b), dt, s.b.copy())
        Jw, Fw = without(s, lambda: coupled(s, x, (s.z_t, s.z_f, s.b), dt, s.b.copy()))
        b1 = s._width(h, x[n:2 * n] - x[:n], s.b.copy(), s.b, dt)
    rows, t = 2 * n + np.arange(n), s._trib_end
    print("sand Y 8000+4000 %-9s (c) energy rows %.1e, junction rows %.1e (without %.1e); widths "
          "moved: min |b/b0 - 1| %.1e" % (name, miss(J, F, rows), miss(J, F, 2 * n + t),
                                          miss(Jw, Fw, 2 * n + t),
                                          np.min(np.abs(b1 / s.b - 1))), flush=True)
