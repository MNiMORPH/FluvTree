"""Why does a solve fail?  The run of ../analysis-stage3-closing/fill_steepen_reopen.py
(gravel test river, supply doubled, Xi = 0.01, 1-yr target step halved on a failed
solve), with Newton's iteration of the solver repeated here line for line so that
each failed solve can be described.  (AW, 2026-11-28: "Diagnose all of the laws
... find a reason why the numerics failed on one versus the other ... the Newton
solver and parts of the numerics, and or ... the actual computed fluxes.")

Arguments: law (a transport_law of GravelClosure, with ":m" for the taper exponent;
or gamma7.49 etc. of ../analysis-threshold-literature/laws.py), wall-time budget [s],
most failed solves to record.

The instrument is checked first: for the first 40 solves its result must equal the
solver's own `_newton` bit for bit.

For every failed solve: time, step, how it ended, iterations, the residual norm
[m], and where the largest residual is: the equation (cell = whole-cell sediment
balance, fp = floodplain balance or bank at one grain, energy) and the cell.
How a solve can end:
  refused_start   the start state has an energy line that rises downstream, or a
                  cell with no width inside the valley
  no_descent      no shortening of the Newton step (30 halvings) lowers the residual
  refused_step    after an accepted step, an energy line rising or no width
  max_iter        50 iterations without reaching 1e-6 m
  nonfinite       the linear solve returned a non-finite step
Switches (the 'active set'): per cell, bank at one grain (closed), width at its
lower bound 2 max(H, D) (floor), water over the floodplain (wet).  For each failed
solve: the number of distinct active sets among its iterates, whether the last one
had been left and come back to (cycle), and, for no_descent, how many cells'
switches the full Newton step would flip and which.
For the first 3 failures of each kind: the solver's Jacobian against differences
of the residual at the last iterate (largest mismatch over the largest entry), its
condition number, and whether a Newton step with the differenced Jacobian finds
descent where the solver's did not.
"""
import sys, time, copy, types, collections
import numpy as np
from scipy.sparse.linalg import spsolve
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-threshold-literature')
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.closures.gravel import GravelClosure
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

law, budget, most = sys.argv[1], float(sys.argv[2]), int(sys.argv[3])
Xi, target, t_end, tol, max_iter = 0.01, 1.0, 2000.0, 1e-6, 50
r = RIVERS["gravel"]
if law.startswith("gamma"):
    import laws
    c = copy.copy(r["c"]); LAW = laws.by_name(law)
    c._unit_sediment_discharge = types.MethodType(
        lambda self, R_h, S: (self.R * self.g) ** 0.5 * self.D ** 1.5
        * LAW(R_h * S / (self.R * self.D), phi=self.phi, tc=self.tau_star_c), c)
else:
    name, _, m = law.partition(":")
    c = GravelClosure(D=r["c"].D, transport_law=name, **({"taper_exponent": float(m)} if m else {}))
s = EvolvingChannelSolver(net(r, 2.0), c, Xi=Xi, k_w=k_w_for_widening_time(r, float(__import__("os").environ.get("T_W", 1e-6))))
s._floodplain_relief = float(__import__("os").environ.get("FP_RELIEF", 0.0))
print("environment: widening time T_W = %s yr; floodplain relief FP_RELIEF = %g m; seed %.4f m by %.3f m" % (
    __import__("os").environ.get("T_W", "1e-6"), s._floodplain_relief, s._seed_height, s._seed_aspect * s._seed_height))
sec0 = s._section(s.h, s.z_f - s.z_t, s.b)
s._supply = np.where(s._supply > 0, 2.0 * (sec0["Qc"] + sec0["Qf"]), 0.0)
n, D = s._n, c.D
print(__doc__)
print("solver: git", __import__("subprocess").check_output(
    ["git", "-C", "/home/awickert/models/FluvTree-backwater", "rev-parse", "--short", "HEAD"]).decode().strip())
print(f"law {law}; supply {s._supply.sum():.6g} m3/s; budget {budget:g} s; at most {most} failed solves recorded\n")
BLOCK = ("cell", "fp", "energy")


def active(zt, zf, h, b, res):
    H = zf - zt
    closed = res[n:2 * n] == H - s._seed_height
    floor = b == s._least_width(H)
    wet = h > np.maximum(H, 0.0)
    return closed, floor, wet


def sig(a):
    return b"".join(np.packbits(x).tobytes() for x in a)


def newton(dt, record):
    """The solver's _newton, with the reason for a failure and the iterates."""
    zt, zf, h = s.z_t.copy(), s.z_f.copy(), s.h.copy()
    old = (s.z_t, s.z_f, s.b)
    res, b, J = s._reduced(zt, zf, h, s.b.copy(), old, dt, True)
    info = dict(reason=None, its=0, sigs=[], flips=None)
    if res is None:
        info["reason"] = "refused_start"
        return zt, zf, h, s.b.copy(), False, np.inf, info
    norm = np.max(np.abs(res))
    if record: info["sigs"].append(sig(active(zt, zf, h, b, res)))
    for k in range(max_iter):
        if norm < tol:
            break
        step = spsolve(J, -res)
        if not np.all(np.isfinite(step)):
            info["reason"] = "nonfinite"; break
        damp, improved = 1.0, False
        full = None
        for _ in range(30):
            zt2, zf2, h2 = (zt + damp * step[:n], zf + damp * step[n:2 * n], h + damp * step[2 * n:])
            if np.all(h2 > 0):
                res2, b2, _ = s._reduced(zt2, zf2, h2, b, old, dt, False)
                if damp == 1.0 and record and res2 is not None:
                    full = active(zt2, zf2, h2, b2, res2)
                if res2 is not None and np.all(np.isfinite(res2)) and np.max(np.abs(res2)) < norm:
                    improved = True
                    break
            damp *= 0.5
        if not improved:
            info["reason"] = "no_descent"
            if record:
                now = active(zt, zf, h, b, res)
                info["flips"] = None if full is None else [np.flatnonzero(x != y) for x, y in zip(now, full)]
            break
        zt, zf, h = zt2, zf2, h2
        res, b, J = s._reduced(zt, zf, h, b2, old, dt, True)
        if res is None:
            info["reason"] = "refused_step"; info["its"] = k + 1
            return zt, zf, h, b2, False, np.inf, info
        norm = np.max(np.abs(res))
        info["its"] = k + 1
        if record: info["sigs"].append(sig(active(zt, zf, h, b, res)))
    ok = norm < tol
    if not ok and info["reason"] is None:
        info["reason"] = "max_iter"
    info.update(zt=zt, zf=zf, h=h, b=b, res=res, J=J, old=old)
    return zt, zf, h, b, ok, norm, info


def jacobian_check(info, dt):
    zt, zf, h, b, res, J, old = (info[k] for k in ("zt", "zf", "h", "b", "res", "J", "old"))
    x = np.concatenate([zt, zf, h]); Jd = np.zeros((3 * n, 3 * n)); bad_cols = 0
    for k in range(3 * n):
        e = 1e-7 * max(abs(x[k]), 1e-3) if k >= 2 * n else 1e-7
        x1 = x.copy(); x1[k] += e
        r1 = s._reduced(x1[:n], x1[n:2 * n], x1[2 * n:], b, old, dt, False)[0]
        if r1 is None: bad_cols += 1; continue
        Jd[:, k] = (r1 - res) / e
    Ja = J.toarray(); diff = np.abs(Ja - Jd)
    k = np.unravel_index(np.argmax(diff), diff.shape)
    out = "Jacobian: largest mismatch %.2e (row %s %d, column %s %d; solver %.3e, differences %.3e) against largest entry %.2e; condition %.1e" % (
        diff[k], BLOCK[k[0] // n], k[0] % n, ("z_t", "z_f", "h")[k[1] // n], k[1] % n, Ja[k], Jd[k], np.abs(Ja).max(), np.linalg.cond(Ja))
    try:
        step = np.linalg.solve(Jd, -res); norm = np.max(np.abs(res)); damp, best = 1.0, None
        for _ in range(30):
            x2 = x + damp * step
            if np.all(x2[2 * n:] > 0):
                r2 = s._reduced(x2[:n], x2[n:2 * n], x2[2 * n:], b, old, dt, False)[0]
                if r2 is not None and np.max(np.abs(r2)) < norm:
                    best = (damp, np.max(np.abs(r2))); break
            damp *= 0.5
        out += "; step with the differenced Jacobian: " + ("no descent either" if best is None else "descent at damping %.3g to %.2e m" % best)
    except np.linalg.LinAlgError:
        out += "; differenced Jacobian singular"
    return out + ("; %d columns not differenced (refused states)" % bad_cols if bad_cols else "")


def cell_state(info, k):
    zt, zf, h, b = (info[x] for x in ("zt", "zf", "h", "b"))
    H = zf - zt; Hp = np.maximum(H, 0.0)
    W, y, A_c, R_c, K_c, A_f, R_f, K_f = s._flow(h, Hp, b, s._Qn, s._Bn)
    S = (s._Qn / (K_c + K_f)) ** 2
    tc = c.tau_star_c * c.R * D
    out = []
    for j in (k - 1, k, k + 1):
        if 0 <= j < n:
            out.append("%d: H/D %.3g, H/h %.3f, b %.1f%s, tau_c*/c %.3f, tau_fp*/c %s" % (
                j, H[j] / D, H[j] / h[j], b[j], " (floor)" if b[j] == s._least_width(H[j:j + 1])[0] else "",
                R_c[j] * S[j] / tc, "%.3f" % (R_f[j] * S[j] / tc) if y[j] > 0 else "dry"))
    return " | ".join(out)


t, dt, t0 = 0.0, target, time.time()
steps = fails = solves = 0
count = collections.Counter(); where = collections.Counter(); blocks = collections.Counter()
checked = collections.Counter(); cyc = collections.Counter(); nsig = []; flipk = collections.Counter()
its_ok = []; first_fail = None; fail_t = []
status = "reached the end"
print("failed solves:")
while t < t_end * (1 - 1e-12):
    if time.time() - t0 > budget: status = "wall-time budget spent"; break
    if solves < 40:                                     # the instrument against the solver
        ref = s._newton(dt * YR, tol, max_iter)
    zt, zf, h, b, ok, norm, info = newton(dt * YR, fails < most)
    if solves < 40:
        same = all(np.array_equal(x, y) for x, y in zip(ref[:4], (zt, zf, h, b))) and ref[4] == ok and (ref[5] == norm or (np.isinf(ref[5]) and np.isinf(norm)))
        assert same, "the instrument does not reproduce the solver's _newton"
    solves += 1
    if not ok:
        fails += 1; count[info["reason"]] += 1; fail_t.append(t)
        if first_fail is None: first_fail = t
        if fails <= most:
            line = "t %.4f dt %.2e %-13s its %2d norm %.2e" % (t, dt, info["reason"], info["its"], norm)
            if "res" in info and info["res"] is not None:
                k = int(np.argmax(np.abs(info["res"]))); blocks[BLOCK[k // n]] += 1; where[k % n] += 1
                sg = info["sigs"]; nd = len(set(sg)); nsig.append(nd)
                cycle = len(sg) > 2 and sg[-1] in sg[:-2] and any(x != sg[-1] for x in sg[sg.index(sg[-1]):])
                cyc[cycle] += 1
                line += "; largest in %s of cell %d; active sets %d in %d iterates%s" % (BLOCK[k // n], k % n, nd, len(sg), ", cycle" if cycle else "")
                if info["flips"] is not None:
                    fl = info["flips"]
                    for nm, x in zip(("closed", "floor", "wet"), fl):
                        if x.size: flipk[nm] += 1
                    line += "; full step flips closed %s floor %s wet %s" % tuple(str(x[:6].tolist()) for x in fl)
                    if not any(x.size for x in fl): flipk["none"] += 1
                print(line); print("     " + cell_state(info, k % n))
                if checked[info["reason"]] < 3:
                    checked[info["reason"]] += 1
                    print("     " + jacobian_check(info, dt * YR))
            else:
                print(line)
            sys.stdout.flush()
        dt *= 0.5
        if dt < target / 2 ** 20:
            status = "no step down to %.2e yr converges" % dt; break
        continue
    its_ok.append(info["its"])
    s.z_t, s.z_f, s.h, s.b = zt, zf, h, b
    s._finish_step(); t += dt; steps += 1
    dt = min(2.0 * dt, target, t_end - t) if t < t_end else dt
H = s.z_f - s.z_t
print(f"\n{status} at {t:.3f} yr after {steps} steps and {fails} failed solves, {time.time() - t0:.0f} s")
print("first failed solve at t = %s yr; failed solves by quarter of the time reached: %s" % (
    "none" if first_fail is None else "%.3f" % first_fail,
    np.histogram(fail_t, bins=np.linspace(0, max(t, 1e-9), 5))[0].tolist() if fail_t else []))
print("how they ended:", dict(count))
print("largest residual in:", dict(blocks), "; cells:", dict(sorted(where.items())))
print("distinct active sets per failed solve: median %s, most %s; cycles: %s" % (
    np.median(nsig) if nsig else "-", max(nsig) if nsig else "-", dict(cyc)))
print("no_descent: the full step flips a switch of kind:", dict(flipk))
print("iterations of the solves that converged: median %.0f, 90th percentile %.0f, most %d" % (
    np.median(its_ok), np.percentile(its_ok, 90), max(its_ok)))
print("final state: cells with bank at the seed's %d; with width at its floor %d; with water over the bank top %d of %d" % (
    int((H <= s._seed_height * (1 + 1e-6)).sum()), int((s.b == s._least_width(H)).sum()), int((s.h > np.maximum(H, 0)).sum()), n))
