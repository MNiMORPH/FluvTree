"""Is a failed solve hard in the flow or in the morphodynamics?
Gravel fill case (tapered transport, Xi = 0.01, banks 0.07 yr, supply doubled,
width as a relaxation, no seed; solver as committed), relief from the command
line, through evolve in steps of a year. Every call of the solver's Newton
iteration is watched. For a failed one:
  - the length of the part [yr], the iterations it took, the residual it ended
    with [m], and the row (whole cell, floodplain, energy) and cell of the largest
    residual at the state it ended in;
  - FLOW ALONE, two tests with the bed and the widths held fixed, Newton on the
    depths only, the Jacobian of the energy rows by differences, from the depths
    at the start of the part: (a) on the bed at the start of the part; (b) on the
    bed and widths of the failed solve's last iterate. Reported: converged or
    not, and iterations (limit 60, same tolerance as the solver).
At the end: counts of failed and converged solves; failed solves by row; the
lengths of the parts that failed; how the flow-alone tests came out.
Arguments: relief [m]; wall-time budget [s]; most failures to test (the rest are
only counted).
Run: WIDTH_RELAXED=1 PYTHONPATH=../../src python flow_or_morpho_probe.py 0.1 200 25"""
import sys, time, warnings
import numpy as np
from scipy.sparse.linalg import spsolve
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.closures.gravel import GravelClosure
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
relief, budget, most = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3])
r = RIVERS["gravel"]; c = GravelClosure(D=0.03, transport_law="wong_parker_tapered")
s = EvolvingChannelSolver(net(r, 2.0), c, Xi=0.01, k_w=k_w_for_widening_time(r, 0.07))
s._floodplain_relief = relief; s._width_relaxed = True
sec0 = s._section(s.h, s.z_f - s.z_t, s.b)
s._supply = np.where(s._supply > 0, 2.0 * (sec0["Qc"] + sec0["Qf"]), 0.0)
print(__doc__); print("relief %g m; width relaxed %s" % (relief, s._width_relaxed))
n = s._n; ROW = ("whole cell", "floodplain", "energy"); TOL = [None]
log = dict(ok=0, fail=0, rows={}, parts=[], its_ok=[], a=[], b=[])
clock = [0.0]

def energy(zt, zf, h, b, old, dt):
    res = s._system(zt, zf, h, b, *old, dt, False)[0]
    return None if res is None else res[2 * n:]

def flow_alone(zt, zf, b, h0, old, dt, tol):
    h = h0.copy(); r0 = energy(zt, zf, h, b, old, dt)
    if r0 is None: return False, 0, np.inf
    for k in range(60):
        if np.max(np.abs(r0)) < tol: return True, k, np.max(np.abs(r0))
        J = np.zeros((n, n))
        for j in range(n):
            e = 1e-7 * h[j]; h1 = h.copy(); h1[j] += e
            r1 = energy(zt, zf, h1, b, old, dt)
            if r1 is None: return False, k, np.max(np.abs(r0))
            J[:, j] = (r1 - r0) / e
        step = np.linalg.solve(J, -r0); damp = 1.0; done = False
        for _ in range(30):
            h2 = h + damp * step
            if np.all(h2 > 0):
                r2 = energy(zt, zf, h2, b, old, dt)
                if r2 is not None and np.max(np.abs(r2)) < np.max(np.abs(r0)):
                    h, r0, done = h2, r2, True; break
            damp *= 0.5
        if not done: return False, k, np.max(np.abs(r0))
    return np.max(np.abs(r0)) < tol, 60, np.max(np.abs(r0))

inner = s._newton
def watched(dt, tol, max_iter):
    old = (s.z_t.copy(), s.z_f.copy(), s.b.copy()); h0 = s.h.copy()
    zt, zf, h, b, ok, norm = inner(dt, tol, max_iter)
    if ok:
        log["ok"] += 1; log["its_ok"].append(s.last_iterations); return zt, zf, h, b, ok, norm
    log["fail"] += 1; log["parts"].append(dt / YR)
    res = s._system(zt, zf, h, b, *old, dt, False)[0]
    where = "refused state" if res is None or not np.all(np.isfinite(res)) else "%s of cell %d" % (
        ROW[int(np.argmax(np.abs(res))) // n], int(np.argmax(np.abs(res))) % n)
    key = where.split(" of ")[0]; log["rows"][key] = log["rows"].get(key, 0) + 1
    line = "fail at %.4f yr: part %.2e yr, %d iterations, residual %.2e m, largest in %s" % (clock[0], dt / YR, s.last_iterations, norm, where)
    if log["fail"] <= most:
        keepF, keepN = s._F_accepted, getattr(s, "_last_net_ok", None)
        A = flow_alone(old[0], old[1], old[2], h0, old, dt, tol)
        Bt = flow_alone(zt, zf, b, h0, old, dt, tol)
        s._F_accepted = keepF
        if keepN is not None: s._last_net_ok = keepN
        log["a"].append(A[0]); log["b"].append(Bt[0])
        line += "; flow alone on the bed at the start: %s in %d its (%.1e m); on the failed iterate's bed: %s in %d its (%.1e m)" % (
            "converged" if A[0] else "FAILED", A[1], A[2], "converged" if Bt[0] else "FAILED", Bt[1], Bt[2])
    print(line, flush=True)
    return zt, zf, h, b, ok, norm
s._newton = watched
t0 = time.time(); yr = 0
warnings.simplefilter("ignore")
while yr < 2000 and time.time() - t0 < budget:
    clock[0] = yr; s.evolve(nt=1, dt=YR); yr += 1
p = np.array(log["parts"])
print("\nstopped at %d yr after %.0f s" % (yr, time.time() - t0))
print("solves converged: %d (iterations: median %d, largest %d); solves failed: %d" % (log["ok"], np.median(log["its_ok"]), max(log["its_ok"]), log["fail"]))
print("failed solves by row of the largest residual:", log["rows"])
if p.size:
    print("lengths of the parts that failed [yr]: median %.2e, smallest %.2e, largest %.2e; shorter than 1e-3 yr: %d of %d" % (np.median(p), p.min(), p.max(), int((p < 1e-3).sum()), p.size))
print("flow alone, bed at the start of the part: converged in %d of %d tested" % (sum(log["a"]), len(log["a"])))
print("flow alone, bed of the failed iterate: converged in %d of %d tested" % (sum(log["b"]), len(log["b"])))
