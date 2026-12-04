"""
Shared set-up for the checks of the equal-water-level junction rule
(``junction="level"``). It reuses the confluence harness
(docs/analysis-confluence-flow/confluence_cases.py, not edited): the same Y
network, nodes and options, with the junction rule as the solver's
constructor argument.

Run the scripts of this directory from the worktree root with
PYTHONPATH=src:tests.
"""
import os
import sys
import warnings

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "analysis-confluence-flow"))
import confluence_cases as N            # noqa: E402

LEVEL_OPTIONS = N.OPTIONS               # "floor+fit" and "defaults", as the harness sets them


def solver(nc, dx, junction="energy"):
    """``confluence_cases.solver`` with the junction rule ``junction``: the
    same network, built the same way."""
    from fluvtree.closures.gravel import GravelClosure
    from fluvtree.processes import build_network
    from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
    xt = np.arange(0.0, N.LR - 0.5 * dx, dx)
    xm = np.arange(N.XJ, N.XB - 0.5 * dx, dx)
    xs = [xt, xt.copy(), xm]
    zts = [nc.zt(k, xs[k]) for k in range(3)]
    Q = [np.full(xs[k].size, nc.reach(k).Q) for k in range(3)]
    b = [np.full(xs[k].size, nc.reach(k).b) for k in range(3)]
    nw = build_network([[], [], [0, 1]], [[2], [2], []], x=[v.copy() for v in xs],
                       z=[zts[k] + N.DEEP for k in range(3)], Q=Q,
                       B=[3.0 * v for v in b], S0=float(nc.trunk.Sb), x_bl=N.XB, z_bl=N.DEEP,
                       Q_s_0=1.0)
    for k in range(3):
        nw.set_segment_field(k, "b_engineered", b[k])
        nw.set_segment_field(k, "thalweg", zts[k])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = EvolvingChannelSolver(nw, GravelClosure(D=N.D), Xi=0.1, width="fixed", g=N.G,
                                  water_level="normal", junction=junction)
    return s, xs


def score(nc, dx, opts, refs, junction="energy"):
    """``confluence_cases.score`` with the junction rule ``junction``, one
    solve scored against each reference of the dict ``refs`` (the same
    scoring: far nodes more than 500 m from the junction, the reach's slope
    break and every jump of that reference in that reach). Returns
    {reference name: rows}."""
    s, xs = solver(nc, dx, junction)
    (ha, oka), (hb, okb) = N.solve(s, opts)
    out = {}
    for name, ref in refs.items():
        rows, off = [], 0
        for k in range(3):
            n = xs[k].size
            sl = slice(off, off + n)
            off += n
            xr, hr = ref["%d_x" % k], ref["%d_h" % k]
            idx = np.searchsorted(xr, xs[k] - 1e-6)
            assert np.allclose(xr[idx], xs[k])
            h_ref = hr[idx]
            err = np.abs(ha[sl] - h_ref) / h_ref
            far = np.ones(n, bool)
            for xm in nc.marks(k) + list(ref["%d_jumps" % k]):
                far &= np.abs(xs[k] - xm) > 500.0
            rows.append(dict(reach=k, okA=bool(oka), okB=bool(okb),
                             dAB=float(np.max(np.abs(ha[sl] - hb[sl]))),
                             err_all=float(err.max()),
                             err_far=float(err[far].max()) if far.any() else np.nan,
                             where_all=float(xs[k][np.argmax(err)]), nfar=int(far.sum())))
        out[name] = rows
    return out, (ha, hb, xs, s)


REF_DIR = os.path.join(HERE, "refs")


def cached_reference(nc, rule="energy", dxr=2.0):
    """``confluence_cases.cached_reference``, kept in this directory's refs/
    (the harness's own refs/ is read where it has the file, not written)."""
    name = "%s__%s__%g.npz" % (nc.name.replace(">", "-").replace(":", "x").replace("+", "p"),
                               rule, dxr)
    theirs = os.path.join(N.REF_DIR, name)
    if os.path.exists(theirs):
        fn = theirs
    else:
        os.makedirs(REF_DIR, exist_ok=True)
        fn = os.path.join(REF_DIR, name)
        if not os.path.exists(fn):
            np.savez(fn, **N.flat_reference(nc, dxr, rule))
    with np.load(fn) as f:
        return {k: f[k] for k in f.files}
