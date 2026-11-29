"""One run of the dynamic-channel solver with its defaults (no seed, bed material
divided by capacity, width as a relaxation, flat floodplain, no blend) on a test
river of tests/test_dynamic_against_base.py, supply = factor x the load of the
solver's own initial channel.

Arguments: river (gravel | sand); Xi; widening time of the banks [yr]; supply
factor; step [yr]; years; wall-time budget [s].
gravel: D 0.03 m, Q 100 m3/s, valley 500 m, slope 0.005, 101 nodes at 1 km, the
tapered Wong and Parker law. sand: D 0.5 mm, n 0.035, bank threshold 6 Pa,
Q 12,000 m3/s, valley 20 km, slope 1.5e-4, 101 nodes at 2 km (Engelund-Hansen).

Printed at ten times through the run and at the end: years reached; wall time and
MODEL YEARS PER WALL SECOND so far; parts of steps; solves not converged;
channels erased and formed; cells without a channel; the budget (change of stored
bed material against the sum over parts of (supply - outflow) x time, as a
fraction of the change); the head's rise (valley mean) [m]; outflow over supply;
range of width [m] and of bank height [m] over the cells that have a channel.
Run: PYTHONPATH=../../src python run_river.py sand 0.1 0.07 2 1 2000 270"""
import sys, time, warnings
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, x_bl, k_w_for_widening_time
from fluvtree.processes import build_network
from fluvtree.closures.gravel import GravelClosure
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
name, Xi, Tw, factor, dt_yr, years, wall = sys.argv[1], *[float(a) for a in sys.argv[2:8]]
r = RIVERS[name]
c = GravelClosure(D=0.03, transport_law="wong_parker_tapered") if name == "gravel" else r["c"]
X = r["X"]
def network(Qs):
    return build_network([[]], [[]], x=[X.copy()], z=[r["S0"] * (x_bl(r) - X)], Q=[np.full(X.size, r["Q"])],
                         B=[np.full(X.size, r["B"])], S0=r["S0"], x_bl=x_bl(r), z_bl=0.0, Q_s_0=Qs)
k_w = k_w_for_widening_time(r, Tw)
first = EvolvingChannelSolver(network(1e-3), c, Xi=Xi, k_w=k_w)
sec = first._section(first.h, first.z_f - first.z_t, first.b)
Qs = factor * float((sec["Qc"] + sec["Qf"])[0])
s = EvolvingChannelSolver(network(Qs), c, Xi=Xi, k_w=k_w)
print(__doc__)
print("river %s; Xi %g; widening time %g yr; supply %g x initial load = %.6g m3/s; step %g yr; partition %s; width relaxed %s; blend %s; relief %g" % (
    name, Xi, Tw, factor, Qs, dt_yr, s.sediment_partition, s._width_relaxed, s.channel_blend, s._floodplain_relief))
print("initial channel: width %.2f m, bank height %.3f m, depth %.3f m" % (s.b[0], (s.z_f - s.z_t)[0], s.h[0]))
mean = lambda: (s.b * s.z_t + (s._Bn - s.b) * s.z_f) / s._Bn
m0, v0 = mean().copy(), s.stored_volume()
budget = [0.0]; fin = s._finish_step
def finished():
    fin(); sup, out = s.boundary_fluxes(); budget[0] += s.last_substep_lengths[-1] * (sup - out)
s._finish_step = finished
nt = int(round(years / dt_yr)); marks = set(int(round(nt * k / 10.0)) for k in range(1, 11))
parts = erased = born = unconv = 0; t0 = time.time()
def report(k, tag):
    H = s.z_f - s.z_t; op = ~s._closed if s._closed is not None else np.ones(s._n, bool)
    dv = s.stored_volume() - v0; sup, out = s.boundary_fluxes(); el = time.time() - t0
    print("%s %7.1f yr | %5.0f s, %7.2f yr/s | parts %d (%d steps) | not converged %d | erased %d formed %d | no channel: %s | budget %.1e | head rise %.3f m | out/supply %.4f | width %.1f..%.1f m | bank %.3f..%.3f m" % (
        tag, k * dt_yr, el, k * dt_yr / max(el, 1e-9), parts, k, unconv, erased, born,
        np.flatnonzero(~op).tolist() if (~op).sum() <= 12 else "%d cells" % (~op).sum(),
        abs(dv - budget[0]) / max(abs(dv), 1e-30), mean()[0] - m0[0], out / sup,
        s.b[op].min() if op.any() else np.nan, s.b[op].max() if op.any() else np.nan,
        H[op].min() if op.any() else np.nan, H[op].max() if op.any() else np.nan), flush=True)
k = 0
with warnings.catch_warnings(record=True) as w:
    warnings.simplefilter("always")
    while k < nt and time.time() - t0 < wall:
        s.evolve(1, dt_yr * YR); k += 1
        parts += s.last_substeps; erased += s.last_erased; born += s.last_births
        unconv = sum("did not converge" in str(x.message) for x in w)
        if k in marks: report(k, "at ")
report(k, "END" if k == nt else "BUDGET SPENT")
