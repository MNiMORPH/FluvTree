"""One backward-Euler step of length T through the collapse of the head channel,
reached by continuation in the step's length. Same case as fill_through_probe.py
(no relief, first step after the supply doubles); every cell keeps its channel.
The step of length T is solved from the state at the start; where Newton fails
from the starting state as its first guess, the same step is solved for a shorter
length (T/4, T/16, ...) FROM THE SAME STARTING STATE, and each solution is the
first guess for the next longer one, up to T. The result is the one-step
backward-Euler solution for T, not a sum of short steps.
Printed: the lengths solved, in order, with converged or not and iterations; the
solves in all; then bank height and change of mean elevation of cells 0 to 3
against the solver's own stepping (reference, many parts).
Run: PYTHONPATH=../../src python step_continuation_probe.py 1 5 25"""
import sys, warnings
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-gravel-threshold')
from fill_through_probe import make, mean, YR
warnings.simplefilter("ignore")

def solve_from(s, guess, dt):
    """The solver's Newton iteration for a step dt from the solver's state, with
    ``guess`` (z_t, z_f, h, b) as the first iterate."""
    keep = (s.z_t, s.z_f, s.h, s.b)
    old = (keep[0], keep[1], keep[3])
    n = s._n; zt, zf, h, b = (g.copy() for g in guess)
    from scipy.sparse.linalg import spsolve
    res, b, J = s._reduced(zt, zf, h, b, old, dt, True)
    if res is None: return guess, False, 0
    norm = np.max(np.abs(res))
    for k in range(50):
        if norm < 1e-6: return (zt, zf, h, b), True, k
        step = spsolve(J, -res); damp, good = 1.0, False
        if not np.all(np.isfinite(step)): break
        for _ in range(30):
            z1, z2, h2 = zt + damp * step[:n], zf + damp * step[n:2*n], h + damp * step[2*n:]
            if np.all(h2 > 0) and np.all(z2 - z1 > 0):
                r2, b2, _ = s._reduced(z1, z2, h2, b, old, dt, False)
                if r2 is not None and np.all(np.isfinite(r2)) and np.max(np.abs(r2)) < norm:
                    good = True; break
            damp *= 0.5
        if not good: break
        zt, zf, h = z1, z2, h2
        res, b, J = s._reduced(zt, zf, h, b2, old, dt, True)
        if res is None: break
        norm = np.max(np.abs(res))
    return (zt, zf, h, b), norm < 1e-6, k + 1

if __name__ == "__main__":
    print(__doc__)
    for T in [float(a) for a in sys.argv[1:]]:
        a = make(); m0 = mean(a).copy(); parts = 0
        for _ in range(int(T)):
            a.evolve(nt=1, dt=YR); parts += a.last_substeps
        s = make(); s._closed = np.zeros(s._n, bool); s._closed_fixed = s._closed.copy()
        start = (s.z_t, s.z_f, s.h, s.b)
        # downwards until a length converges from the starting state
        k, log, total = 0, [], 0
        while True:
            g, ok, its = solve_from(s, start, T * YR / 4 ** k); total += 1
            log.append("%.3g yr %s (%d)" % (T / 4 ** k, "ok" if ok else "FAILED", its))
            if ok or k > 12: break
            k += 1
        # upwards, each solution the first guess of the next; a failed length is tried by halves
        length, done = T / 4 ** k, ok
        while done and length < T * (1 - 1e-12):
            factor = 4.0
            while True:
                nxt = min(length * factor, T)
                g2, ok, its = solve_from(s, g, nxt * YR); total += 1
                log.append("%.3g yr %s (%d)" % (nxt, "ok" if ok else "FAILED", its))
                if ok: g, length = g2, nxt; break
                factor = 1 + (factor - 1) / 2
                if factor < 1.01: done = False; break
        print("\n==== T = %g yr: %s; %d solves (reference: %d parts)" % (T, "reached" if done and length >= T * (1 - 1e-12) else "NOT reached", total, parts))
        print("   " + ", ".join(log))
        zt, zf, h, b = g
        mc = (b * zt + (s._Bn - b) * zf) / s._Bn
        print("   bank height, cells 0 to 3 [m]: reference %s | one step %s" % (" ".join("%.3f" % x for x in (a.z_f - a.z_t)[:4]), " ".join("%.3f" % x for x in (zf - zt)[:4])))
        print("   change of mean elevation [m]:   reference %s | one step %s" % (" ".join("%+.3f" % x for x in (mean(a) - m0)[:4]), " ".join("%+.3f" % x for x in (mc - m0)[:4])))
