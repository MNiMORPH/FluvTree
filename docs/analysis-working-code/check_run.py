"""Two checks of the dynamic-channel solver as it stands by default (no seed,
bed material divided by capacity, no blend, flat floodplain), on the gravel test
river with its supply doubled, 2,000 yr.

Inputs: the gravel river of tests/test_dynamic_against_base.py (D 0.03 m, Q 100
m3/s, valley 500 m, slope 0.005, 101 nodes at 1 km); supply = 2 x the load of the
initial channel (the network's own doubled supply for case A; for case B twice
the tapered law's load of the solver's initial section, as in the filling runs).

Case A, the comparison the model was built to meet: Xi = 1, banks of widening
time 1e-6 yr, Wong and Parker's law (sharp), steps of 25 yr. Against
FiniteVolumeSolver (one elevation, the closure's equilibrium width, backward
Euler), same network and steps.
Case B, the filling case: Xi = 0.01, banks of widening time 0.07 yr, the tapered
law, width as a relaxation, steps of 1 yr. Against FiniteVolumeSolver with the
same closure and the same supply [m3/s].

For each case:
 1. BUDGET over the whole run: the change of the stored bed material [m3]
    against the sum over every part of every step of (supply - outflow at the
    end of the part) x the part's length; their difference as an equivalent
    thickness over the valley floor of the whole reach [m].
 2. AGAINST THE BASE MODEL at the end: the valley-mean elevation of the dynamic
    model (channel bed and floodplain weighted by their widths) less the base
    model's bed: at the head, and the largest difference over the nodes [m]; the
    rise of the head in each [m]; outflow over supply in each.
Also: parts of steps taken, solves that did not converge, channels erased and
formed, cells without a channel at the end, wall time.
Run: PYTHONPATH=../../src python check_run.py A   (or B)"""
import sys, time, warnings
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.closures.gravel import GravelClosure
from fluvtree.solvers import FiniteVolumeSolver
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
case = sys.argv[1]
r = RIVERS["gravel"]
if case == "A":
    c, Xi, Tw, dt_yr, nt, relaxed = r["c"], 1.0, 1e-6, 25.0, 80, False
else:
    c, Xi, Tw, dt_yr, nt, relaxed = GravelClosure(D=0.03, transport_law="wong_parker_tapered"), 0.01, 0.07, 1.0, 2000, True
rn, rb = net(r, 2.0), net(r, 2.0)
s = EvolvingChannelSolver(rn, c, Xi=Xi, k_w=k_w_for_widening_time(r, Tw)); s._width_relaxed = relaxed
fv = FiniteVolumeSolver(rb, c)
if case == "B":
    sec0 = s._section(s.h, s.z_f - s.z_t, s.b)
    s._supply = np.where(s._supply > 0, 2.0 * (sec0["Qc"] + sec0["Qf"]), 0.0)
print(__doc__)
print("case %s: transport law %s; Xi %g; widening time %g yr; step %g yr x %d; width %s; partition %s; blend %s; relief %g m" % (
    case, c.transport_law, Xi, Tw, dt_yr, nt, "relaxed" if relaxed else "root", s.sediment_partition, s.channel_blend, s._floodplain_relief))
print("supply of the dynamic model %.6f m3/s" % s._supply.sum())
mean = lambda: (s.b * s.z_t + (s._Bn - s.b) * s.z_f) / s._Bn
m0, v0 = mean().copy(), s.stored_volume()
budget = [0.0]; fin = s._finish_step
def finished():
    fin(); sup, out = s.boundary_fluxes(); budget[0] += s.last_substep_lengths[-1] * (sup - out)
s._finish_step = finished
parts = erased = born = 0; t0 = time.time()
with warnings.catch_warnings(record=True) as w:
    warnings.simplefilter("always")
    for k in range(nt):
        s.evolve(1, dt_yr * YR); parts += s.last_substeps; erased += s.last_erased; born += s.last_births
    unconverged = sum("did not converge" in str(x.message) for x in w)
wall = time.time() - t0
zb0 = rb.get_segment_field(0, "z").copy()
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    try:
        if case == "B":      # the same supply [m3/s] as the dynamic model
            fv_sup = getattr(fv, "_supply", None)
        for k in range(nt):
            fv._zold2 = None; fv.evolve(nt=1, dt=dt_yr * YR, step_control=False)
        zb = rb.get_segment_field(0, "z"); base_ok = True
    except Exception as e:
        base_ok = False; print("base model failed: %r" % e)
dv = s.stored_volume() - v0; area = (1 - s.lambda_p) * np.sum(s._Bn * s._Lcell)
sup, out = s.boundary_fluxes()
print("\nparts of steps %d for %d steps; solves not converged %d; channels erased %d, formed %d; cells without a channel at the end: %s; wall %.0f s" % (
    parts, nt, unconverged, erased, born, np.flatnonzero(s._closed).tolist() if s._closed is not None else [], wall))
print("1. BUDGET: stored bed material changed by %.6e m3; sum of (supply - outflow) x time %.6e m3; difference %.3e m3 = %.3e m over the valley floor; relative %.2e" % (
    dv, budget[0], dv - budget[0], (dv - budget[0]) / area, abs(dv - budget[0]) / abs(dv)))
print("   outflow over supply at the end, dynamic: %.4f" % (out / sup))
if base_ok:
    m = mean()
    print("2. AGAINST THE BASE MODEL: valley-mean elevation less base bed: at the head %+.3f m; largest over the nodes %.3f m (node %d)" % (
        m[0] - zb[0], np.max(np.abs(m - zb)), int(np.argmax(np.abs(m - zb)))))
    print("   rise of the head: dynamic (valley mean) %.3f m; base %.3f m" % (m[0] - m0[0], zb[0] - zb0[0]))
    print("   dynamic floodplain less base bed at the head: %+.3f m; bank height at nodes 0, 10, 50, 100: %s m" % (
        s.z_f[0] - zb[0], " ".join("%.3f" % x for x in (s.z_f - s.z_t)[[0, 10, 50, 100]])))
