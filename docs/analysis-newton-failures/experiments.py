"""
Experiments on the solves that failed, from the snapshots of newtonlog.py
(a deep copy of the solver at the entry of each failed solve).

    python docs/analysis-newton-failures/experiments.py OUT_DIR CASE [sid ...]

For each snapshot, each on a fresh copy, with the solver's own `_newton`:
  base     the solve again, as it was (must fail as logged: the instrument)
  iters    max_iter 500 (the stopping rule)
  part     the longest part that converges: halvings of the part, then a
           bisection in log(part) to 2 %, as a fraction of the part
  fill     the march's own forecast for the part (0.98 H0 / fill rate at the
           cells that fill), as a fraction of the part, and the first part
           length at which some held bank height would reach zero if it fell at
           the rate of the failed iterate (H0 / (H0 - H_end) * part)
  close    the cell pinned at a bank height of zero (the node of the last
           iteration's refused trials) held as having no channel, same part
  jac      the Jacobian of `_reduced` at the start and at the failed iterate
           against central differences of the residual (width solved at each),
           the worst column, by block and node
"""
import copy
import os
import pickle
import sys
import warnings

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import newtonlog  # noqa: E402,F401  (paths, the solver)

import numpy as np                                             # noqa: E402

from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as ECS  # noqa: E402

YR = 3.15576e7
TOL, MAX_ITER = 1e-6, 50


def solve(snap, dt, max_iter=MAX_ITER, closed_extra=None):
    s = copy.deepcopy(snap)
    if closed_extra is not None:
        cf = s._closed_fixed.copy()
        cf[closed_extra] = True
        s._closed_fixed = cf
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        zt, zf, h, b, ok, norm = ECS._newton(s, dt, TOL, max_iter)
    return s, (zt, zf, h, b), bool(ok), float(norm), s.last_iterations


def longest_part(snap, dt):
    hi_fail, lo_ok = dt, None
    f = 1.0
    for k in range(1, 21):
        f = 2.0 ** -k
        if solve(snap, f * dt)[2]:
            lo_ok = f
            break
        hi_fail = f * dt
    if lo_ok is None:
        return None
    lo, hi = np.log(lo_ok * dt), np.log(hi_fail)
    while hi - lo > 0.02:
        mid = 0.5 * (lo + hi)
        if solve(snap, np.exp(mid))[2]:
            lo = mid
        else:
            hi = mid
    return np.exp(lo) / dt


def jac_check(s, state, dt):
    """Columns of the analytic Jacobian (in z_t, z_f, h; sigma in two flows)
    against central differences of the residual with the width solved."""
    zt, zf, h, b = state
    old = (s.z_t, s.z_f, s.b)
    n = s._n
    two = s.flow_parts == "two"
    with warnings.catch_warnings(), np.errstate(all="ignore"):
        warnings.simplefilter("ignore")
        res, b0, J = s._reduced(zt, zf, h, b.copy(), old, dt, True)
        if res is None:
            return None
        J = J.toarray()
        ncol = J.shape[1]
        worst = []
        for c in range(ncol):
            blk, j = divmod(c, n)
            x = [zt.copy(), zf.copy(), h.copy()]
            if blk < 3:
                ref = x[blk][j]
                eps = 1e-6 * max(abs(ref) if blk == 2 else 1.0, 1e-3)
            else:
                sig0 = s._sig_now.copy()
                eps = 1e-6 * max(abs(sig0[j]), 1e-3)
            rs = []
            for sgn in (1, -1):
                if blk < 3:
                    y = [a.copy() for a in x]
                    y[blk][j] += sgn * eps
                    r = s._reduced(y[0], y[1], y[2], b0.copy(), old, dt, False)[0]
                else:
                    s._sig_now = sig0.copy()
                    s._sig_now[j] += sgn * eps
                    r = s._reduced(zt, zf, h, b0.copy(), old, dt, False)[0]
                    s._sig_now = sig0
                rs.append(r)
            if rs[0] is None or rs[1] is None:
                continue
            fd = (rs[0] - rs[1]) / (2 * eps)
            err = np.abs(fd - J[:, c])
            scale = np.maximum(np.abs(fd).max(), 1e-12)
            k = int(np.argmax(err))
            cf = s._closed_fixed
            worst.append((err[k] / scale, ("zt", "zf", "h", "sig")[blk], j,
                          ("R_t", "R_f", "G", "Gf")[k // n], k % n, J[k, c], fd[k],
                          "closed" if (cf is not None and cf[j]) else "open",
                          float((zf - zt)[j]), float(h[j] - (zf - zt)[j])))
    worst.sort(reverse=True)
    return worst[:4]


def main():
    out, name = sys.argv[1], sys.argv[2]
    only = [int(a) for a in sys.argv[3:]]
    snaps = pickle.load(open(os.path.join(out, name + ".snaps.pkl"), "rb"))
    log = {r["sid"]: r for r in pickle.load(open(os.path.join(out, name + ".log.pkl"), "rb"))}
    rows = []
    for sid, snap in snaps:
        if only and sid not in only:
            continue
        rec = log[sid]
        dt = rec["dt"]
        s, st, ok, norm, its = solve(snap, dt)
        line = dict(sid=sid, dt_yr=dt / YR, base_ok=ok, base_norm=norm, logged_norm=rec["norm"])
        # the node pinned at a bank height of zero, if the last trials were refused for it
        pinned = None
        if rec["iters"]:
            negs = [t for t in rec["iters"][-1]["trials"] if t[0] == "neg"]
            if negs and negs[-1][3]:
                for kind, nodes in negs[-1][3]:
                    if kind == "H":
                        pinned = nodes[0]
        line["pinned"] = pinned
        H0 = snap.z_f - snap.z_t
        Hend = st[1] - st[0]
        if pinned is not None:
            line["H0_pinned"] = float(H0[pinned])
            line["Hend_pinned"] = float(Hend[pinned])
            drop = H0[pinned] - Hend[pinned]
            line["frac_pinned_rate"] = float(H0[pinned] / drop) if drop > 0 else np.inf
        fr = snap._fill_rate
        if fr is not None:
            fills = ~snap._closed & (fr > 0)
            line["frac_march_forecast"] = (float(0.98 * np.min(H0[fills] / fr[fills]) / dt)
                                           if fills.any() else np.inf)
        r2 = solve(snap, dt, max_iter=500)
        line["iters500_ok"], line["iters500_its"], line["iters500_norm"] = r2[2], r2[4], r2[3]
        line["part_frac"] = longest_part(snap, dt)
        if pinned is not None:
            r3 = solve(snap, dt, closed_extra=pinned)
            line["close_ok"], line["close_its"], line["close_norm"] = r3[2], r3[4], r3[3]
        s0, st0 = solve(snap, dt, max_iter=0)[:2]        # anchors and split as at the start
        line["jac_start"] = jac_check(s0, st0, dt)
        line["jac_end"] = jac_check(s, st, dt)
        rows.append(line)
        print(line, flush=True)
        with open(os.path.join(out, name + ".exp.pkl"), "wb") as f:
            pickle.dump(rows, f)


if __name__ == "__main__":
    main()
