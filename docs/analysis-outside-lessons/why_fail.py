"""Why the solves of the gravel fill case fail under the defaults (standard
step, law face): at each failed solve, what stopped the line search at the last
iterate. Classes, read at the full Newton step (damp 1) and at the shortest
(damp 2^-29) of the iteration that found no better state:
  bank   an open channel's bank height at or below zero (which cells)
  depth  a depth at or below zero
  none   the trial state is refused (no residual)
  worse  a residual exists and is not smaller
  iters  the iteration count ran out with the residual still falling
Arguments: transport law; budget [s]; years
Run: PYTHONPATH=../../src python why_fail.py wong_parker_tapered 200 20"""
import os, sys, time, warnings
import numpy as np
from scipy.sparse.linalg import spsolve
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.closures.gravel import GravelClosure
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

law, budget, years = sys.argv[1], float(sys.argv[2]), int(sys.argv[3])
r = RIVERS["gravel"]
s = EvolvingChannelSolver(net(r, 2.0), GravelClosure(D=0.03, transport_law=law), Xi=0.01,
                          k_w=k_w_for_widening_time(r, 0.07),
                          bank_taper_exponent=float(os.environ["BANK"]) if os.environ.get("BANK") else None)
sec0 = s._section(s.h, s.z_f - s.z_t, s.b)
s._supply = np.where(s._supply > 0, 2.0 * (sec0["Qc"] + sec0["Qf"]), 0.0)
log = []
jac = []
stash = []
yr = 0


def classify(zt, zf, h, b, step, old, dt, norm, damp):
    n = s._n
    zt2, zf2, h2 = zt + damp * step[:n], zf + damp * step[n:2 * n], h + damp * step[2 * n:]
    if not np.all(h2 > 0):
        return "depth", np.flatnonzero(h2 <= 0)
    low = (zf2 - zt2 <= 0) & ~s._closed_fixed
    if low.any():
        return "bank", np.flatnonzero(low)
    res2 = s._reduced(zt2, zf2, h2, b, old, dt, False)[0]
    if res2 is None or not np.all(np.isfinite(res2)):
        return "none", np.array([], int)
    return "worse", np.array([int(np.argmax(np.abs(res2))) % n])


def fd_check(item):
    """The Jacobian the solver built against one-sided differences of its residual."""
    yr_, dt, zt, zf, h, b, old, closed, res, J = item
    n = s._n
    s._closed_fixed = closed
    J = J.toarray()
    x = np.concatenate([zt, zf, h])
    if os.environ.get("PURE"):
        # is the residual a function of the state alone
        ra = s._reduced(zt, zf, h, b, old, dt, False)
        rb = s._reduced(zt, zf, h, b, old, dt, True)
        rc = s._reduced(zt, zf, h, ra[1], old, dt, False)
        for name, rr in (("again, no Jacobian", ra), ("again, with Jacobian", rb), ("from the width it returned", rc)):
            i = int(np.argmax(np.abs(rr[0] - res)))
            print("    residual %s: differs from the solver's by at most %.3e m (row %d of %d cells); width differs by %.3e m"
                  % (name, abs(rr[0][i] - res[i]), i, n, float(np.max(np.abs(rr[1] - b)))))
        res = ra[0]
    worst = []
    # cells standing exactly bankfull (the untouched start) are left out: the
    # width law has a corner there, and the two sides differ
    corner = np.abs(h - (zf - zt)) < 1e-9 * h
    print("    cells exactly bankfull, left out of the columns: %d of %d" % (corner.sum(), n))
    for c in range(3 * n):
        if corner[c % n]:
            continue
        d = 1e-7 * max(1.0, abs(x[c])) if c >= 2 * n else 1e-7
        x2 = x.copy(); x2[c] += d
        r2 = s._reduced(x2[:n], x2[n:2 * n], x2[2 * n:], b, old, dt, False)[0]
        if r2 is None:
            continue
        col = (r2 - res) / d
        i = int(np.argmax(np.abs(col - J[:, c])))
        worst.append((abs(col[i] - J[i, c]), i, c, col[i], J[i, c]))
    worst.sort(reverse=True)
    if os.environ.get("SECTION"):
        # the section's partials (the width following) against central differences
        j = worst[0][1] % n
        H = zf - zt
        s0, dd = s._section_with_partials(h, H, b, old[2], dt)
        print("    cell %d: h %.4f, H %.4f, b %.3f (before the part %.3f), B %.1f" % (j, h[j], H[j], b[j], old[2][j], s._Bn[j]))
        for name in ("h", "H"):
            for e in (1e-4, 1e-6):
                dh = e * h
                hp, hm = (h + dh, h - dh) if name == "h" else (h, h)
                Hp, Hm = (H, H) if name == "h" else (H + dh, H - dh)
                bp, bm = s._width(hp, Hp, b, old[2], dt), s._width(hm, Hm, b, old[2], dt)
                sp, sm = s._section(hp, Hp, bp), s._section(hm, Hm, bm)
                print("      d/d%s, central %.0e: " % (name, e) + "; ".join(
                    "%s %+.4e (built %+.4e)" % (k, ((bp - bm) if k == "b" else (sp[k] - sm[k]))[j] / (2 * dh[j]), dd[name][k][j])
                    for k in ("b", "Rc", "S_channel", "W", "S_floodplain", "E", "S", "share")))
    if os.environ.get("SCAN"):
        # one cell's width and section against its bank height, to either side
        j = int(os.environ["SCAN"])
        H = zf - zt
        print("    cell %d: h %.6f, H %.6f, b %.6f (before the part %.6f), least width %.6f, B %.1f; closed %d"
              % (j, h[j], H[j], b[j], old[2][j], s._least_width(H)[j], s._Bn[j], closed[j]))
        for name in ("H", "h"):
            for e in (-1e-3, -1e-5, -1e-7, 1e-7, 1e-5, 1e-3):
                h1, H1 = h.copy(), H.copy()
                (H1 if name == "H" else h1)[j] += e
                b1 = s._width(h1, H1, b, old[2], dt)
                s1 = s._section(h1, H1, b1); s0 = s._section(h, H, b)
                print("      %s %+.0e: db/d%s %+.5e, dE %+.5e, dS %+.5e, dQc %+.5e, dQf %+.5e" % (
                    name, e, name, (b1 - b)[j] / e, (s1["E"] - s0["E"])[j] / e, (s1["S"] - s0["S"])[j] / e,
                    (s1["Qc"] - s0["Qc"])[j] / e, (s1["Qf"] - s0["Qf"])[j] / e))
    if os.environ.get("ROW"):
        # one row in full, by central differences of two sizes
        i = worst[0][1]
        def F(u):
            return s._reduced(u[:n].copy(), u[n:2 * n].copy(), u[2 * n:].copy(), b, old, dt, False)[0]
        print("    row %d in full (columns with an entry): column, built, central differences 1e-5, 1e-7" % i)
        for c in range(3 * n):
            v = []
            for d in (1e-5, 1e-7):
                up, um = x.copy(), x.copy(); up[c] += d; um[c] -= d
                v.append((F(up)[i] - F(um)[i]) / (2 * d))
            if abs(J[i, c]) > 1e-9 or max(abs(a) for a in v) > 1e-6:
                print("      %s %3d  %+.6e  %+.6e  %+.6e" % (("z_t", "z_f", "h")[c // n], c % n, J[i, c], *v))
    names = ("thalweg", "floodplain", "energy"), ("z_t", "z_f", "h")
    print("yr %d part %.3e yr; cells with no channel: %s; bank heights of cells 0 to 3: %s"
          % (yr_, dt / YR, np.flatnonzero(closed), np.round((zf - zt)[:4], 4)))
    for w in worst[:8]:
        print("    row %s %d, column %s %d: by differences %+.6e, built %+.6e"
              % (names[0][w[1] // n], w[1] % n, names[1][w[2] // n], w[2] % n, w[3], w[4]))


def newton(dt, tol, max_iter):
    n = s._n
    zt, zf, h = s.z_t.copy(), s.z_f.copy(), s.h.copy()
    old = (s.z_t, s.z_f, s.b)
    res, b, J = s._reduced(zt, zf, h, s.b.copy(), old, dt, True)
    s.last_iterations = 0
    if res is None:
        log.append((yr, dt / YR, 0, "start refused", "", [])); return zt, zf, h, s.b.copy(), False, np.inf
    norm = np.max(np.abs(res))
    s._F_accepted = s._last_F.copy(); s._last_net_ok = s._last_net.copy()
    why = None
    for k in range(int(max_iter)):
        if norm < tol:
            break
        step = spsolve(J, -res)
        if not np.all(np.isfinite(step)):
            why = (k, "step not finite", "", []); break
        damp, improved = 1.0, False
        for _ in range(30):
            zt2, zf2, h2 = zt + damp * step[:n], zf + damp * step[n:2 * n], h + damp * step[2 * n:]
            if np.all(h2 > 0) and np.all((zf2 - zt2)[~s._closed_fixed] > 0):
                res2, b2, _ = s._reduced(zt2, zf2, h2, b, old, dt, False)
                if res2 is not None and np.all(np.isfinite(res2)) and np.max(np.abs(res2)) < norm:
                    improved = True; break
            damp *= 0.5
        if not improved:
            full = classify(zt, zf, h, b, step, old, dt, norm, 1.0)
            tiny = classify(zt, zf, h, b, step, old, dt, norm, 2.0 ** -29)
            why = (k, full[0], tiny[0], list(full[1][:6]))
            if os.environ.get("SIDES"):
                # the residual's slope along the step, to either side of the state
                # (a corner on the path shows as two different slopes), and the
                # cells' distance from bankfull
                Hn = zf - zt
                rows_ = []
                for e in (1e-6, -1e-6, 1e-8, -1e-8):
                    r2 = s._reduced(zt + e * step[:n], zf + e * step[n:2 * n], h + e * step[2 * n:],
                                    b, old, dt, False)[0]
                    rows_.append(None if r2 is None else (r2 - res) / e)
                if all(r is not None for r in rows_):
                    gapk = np.abs(rows_[0] - rows_[1])
                    top = np.argsort(gapk)[::-1][:4]
                    print("  yr %d part %.3e it %d: slope of the residual along the step, rows with the largest "
                          "difference between the two sides" % (yr, dt / YR, k))
                    for i_ in top:
                        j_ = i_ % n
                        print("    %s %d: Newton's own -res %+.3e; forward %+.3e (1e-8: %+.3e); backward %+.3e (1e-8: %+.3e); "
                              "cell: h - H %+.3e m, H %.4f, step of h - H %+.3e, closed %d"
                              % (("thalweg", "floodplain", "energy")[i_ // n], j_, -res[i_], rows_[0][i_], rows_[2][i_],
                                 rows_[1][i_], rows_[3][i_], h[j_] - Hn[j_], Hn[j_],
                                 step[2 * n + j_] - step[n + j_] + step[j_], s._closed_fixed[j_]))
            if os.environ.get("JAC"):
                if len(stash) < int(os.environ["JAC"]):       # at once: the solver's state is that of this solve
                    stash.append(yr)
                    fd_check((yr, dt, zt.copy(), zf.copy(), h.copy(), b.copy(), old,
                              s._closed_fixed.copy(), res.copy(), J.copy()))
                # is the step a Newton step: along it the residual should be
                # (1 - e) times the present one, to first order in e
                for e in (1e-3, 1e-5, 1e-7):
                    r2 = s._reduced(zt + e * step[:n], zf + e * step[n:2 * n], h + e * step[2 * n:],
                                    b, old, dt, False)[0]
                    if r2 is None:
                        jac.append((yr, dt / YR, e, None)); continue
                    miss = (r2 - (1.0 - e) * res) / e
                    i = int(np.argmax(np.abs(miss)))
                    jac.append((yr, dt / YR, e, float(np.max(np.abs(r2))) / norm - 1.0,
                                float(np.abs(miss[i])), norm, ("thalweg", "floodplain", "energy")[i // n], i % n,
                                float(np.max(np.abs(step[:n]))), float(np.max(np.abs(step[2 * n:])))))
            break
        zt, zf, h = zt2, zf2, h2
        res, b, J = s._reduced(zt, zf, h, b2, old, dt, True)
        if res is None:
            log.append((yr, dt / YR, k, "width has no value", "", [])); return zt, zf, h, b2, False, np.inf
        norm = np.max(np.abs(res))
        s._F_accepted = s._last_F.copy(); s._last_net_ok = s._last_net.copy()
        s.last_iterations = k + 1
    ok = norm < tol
    if not ok:
        if why is None:
            why = (int(max_iter), "iters", "", [int(np.argmax(np.abs(res))) % n])
        Hopen = np.where(s._closed_fixed, np.inf, s.z_f - s.z_t)
        log.append((yr, dt / YR, why[0], why[1], why[2], why[3], float(norm),
                    int(np.argmin(Hopen)), float(np.min(Hopen)), int(s._closed_fixed.sum())))
    return zt, zf, h, b, ok, norm


s._newton = newton
warnings.simplefilter("ignore")
t0 = time.time()
print("law %s, defaults: energy form %s, face rule %s, kappa %g" % (law, s._energy_form, s._face_rule, s._face_kappa))
print("columns: year being taken; part length [yr]; iteration at which it stopped; class at the full step; "
      "class at the shortest; cells (of the full-step class); residual [m]; open cell of least bank height, "
      "that height [m] at the start of the part; cells with no channel")
while yr < years and time.time() - t0 < budget:
    yr += 1
    s.evolve(1, YR)
for row in log:
    print("  yr %3d part %.3e it %2d %-18s %-6s cells %-14s res %.2e least open bank: cell %d %.4f m; closed %d"
          % (row[0], row[1], row[2], row[3], row[4], row[5], *row[6:]) if len(row) > 6 else "  %s" % (row,))
if jac:
    print("the Newton step tested at each solve that found no better state. Columns: year; part [yr]; fraction e "
          "of the step taken; change of the residual norm over its size (-e for a Newton step); largest "
          "|res(x + e p) - (1 - e) res| / e [m] (falls with e for an exact Jacobian and a smooth residual); "
          "residual norm [m]; row and cell of that largest miss; largest step of thalweg and of depth [m]")
    for row in jac:
        print("  yr %3d part %.3e e %.0e " % row[:3] + ("refused" if row[3] is None else
              "dnorm/norm %+.2e miss %.2e (norm %.2e) at %s %d; step zt %.2e h %.2e" % row[3:]))
from collections import Counter
print("reached %d yr in %.0f s; failed solves %d; by class (full step, shortest): %s"
      % (yr, time.time() - t0, len(log), dict(Counter((x[3], x[4]) for x in log))))
