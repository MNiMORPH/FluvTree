"""Can one step go through the filling of a channel?
Gravel fill case (tapered transport, Xi = 0.01, banks 0.07 yr, supply doubled,
width as a relaxation, no seed, no cross-valley relief), the first step.
A. Reference: the solver's own stepping to the time T (it shortens its parts).
B. One step of T with every cell keeping its channel (as the solver first tries).
C. One step of T in which the cells forecast to fill within T have no channel at
   the end of the step: they are solved as one surface from the start (thalweg and
   floodplain at their mean, which holds the bed material), the others as before.
   The forecast: bank height over the rate at which the bank falls at the start,
   that rate from one backward-Euler solve of a thousandth of a year.
For B and C: converged or not, iterations. For A and C: the mean elevation over
the valley of cells 0 to 3 less its starting value [m] (what the bed-material
balance fixes), the bank height, and for C the floodplain balance F of each cell
without a channel (F < 0: the balance would cut a channel; F >= 0: none is right).
Run: PYTHONPATH=../../src python fill_through_probe.py 1 5 25"""
import sys, warnings, copy
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.closures.gravel import GravelClosure
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
warnings.simplefilter("ignore")
def make():
    r = RIVERS["gravel"]; c = GravelClosure(D=0.03, transport_law="wong_parker_tapered")
    s = EvolvingChannelSolver(net(r, 2.0), c, Xi=0.01, k_w=k_w_for_widening_time(r, 0.07))
    s._width_relaxed = True
    sec0 = s._section(s.h, s.z_f - s.z_t, s.b)
    s._supply = np.where(s._supply > 0, 2.0 * (sec0["Qc"] + sec0["Qf"]), 0.0)
    return s
mean = lambda s: (s.b * s.z_t + (s._Bn - s.b) * s.z_f) / s._Bn
if __name__ == "__main__":
    print(__doc__)
    for T in [float(a) for a in sys.argv[1:]]:
        print("\n==== one step of %g yr" % T)
        a = make(); m0 = mean(a).copy(); parts = 0
        for _ in range(int(T)):
            a.evolve(nt=1, dt=YR); parts += a.last_substeps
        print("A. reference: %d parts; cells without a channel: %s" % (parts, np.flatnonzero(a._closed).tolist()))
        b = make(); b._closed = np.zeros(b._n, bool); b._closed_fixed = b._closed.copy()
        out = b._newton(T * YR, 1e-6, 50)
        print("B. all channels kept: %s, %d iterations, residual %.1e m" % ("converged" if out[4] else "FAILED", b.last_iterations, out[5]))
        c = make(); c._closed = np.zeros(c._n, bool); c._closed_fixed = c._closed.copy()
        H0 = c.z_f - c.z_t
        small = c._newton(1e-3 * YR, 1e-6, 50); assert small[4]
        rate = (H0 - (small[1] - small[0])) / 1e-3                      # bank fall [m/yr]
        with np.errstate(divide="ignore"):
            t_fill = np.where(rate > 0, H0 / np.where(rate > 0, rate, 1.0), np.inf)
        fills = t_fill < T
        print("C. forecast time to fill [yr], cells 0 to 3: %s; solved without a channel: %s" % (
            " ".join("%.3g" % x for x in t_fill[:4]), np.flatnonzero(fills).tolist()))
        m = mean(c); surface = c.z_t + c.h
        c.z_t, c.z_f = np.where(fills, m, c.z_t), np.where(fills, m, c.z_f)
        c.h = np.where(fills, np.maximum(surface - m, 1e-3), c.h)
        c._closed = fills.copy(); c._closed_fixed = fills.copy()
        zt, zf, h, bb, ok, norm = c._newton(T * YR, 1e-6, 50)
        print("   %s, %d iterations, residual %.1e m; floodplain balance F of the cells without a channel [m]: %s" % (
            "converged" if ok else "FAILED", c.last_iterations, norm, " ".join("%+.3e" % x for x in c._F_accepted[fills])))
        c.z_t, c.z_f, c.h, c.b = zt, zf, h, bb
        print("   change of mean elevation, cells 0 to 3 [m]: reference %s | one step %s" % (
            " ".join("%+.4f" % x for x in (mean(a) - m0)[:4]), " ".join("%+.4f" % x for x in (mean(c) - m0)[:4])))
        print("   bank height, cells 0 to 3 [m]: reference %s | one step %s" % (
            " ".join("%.3f" % x for x in (a.z_f - a.z_t)[:4]), " ".join("%.3f" % x for x in (c.z_f - c.z_t)[:4])))
