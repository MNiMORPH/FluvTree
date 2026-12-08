"""A first look at a backwater in the dynamic solver as it stands (defaults; flow
solved after edits). Test river with the water level at base level held `rise` m
above the valley floor there (normal flow has it at the floor: bankfull); supply
at the initial channel's own load (steady but for the backwater).
Arguments: river (sand: Xi 0.1; gravel: tapered law, Xi 0.01; banks 0.07 yr);
rise [m]; step [yr]; years; wall budget [s].
Printed at five times and the end: years; wall s; parts; solves not converged;
erased, formed, flow-only solves; cells without a channel; budget error over
throughput; at the outlet node and 10 nodes above it: bank height, depth, width,
share of the water over the floodplain, friction slope over the bed slope at the
start; the smallest energy slope between two nodes over that bed slope.
Environment BANK_TAPER: exponent of the taper of bank retreat below the banks'
threshold (bank_taper_exponent); unset: none, the banks do not retreat below it.
Run: PYTHONPATH=../../src python backwater_look.py sand 3 5 500 120"""
import sys, time, warnings
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, x_bl, k_w_for_widening_time
from fluvtree.processes import build_network
from fluvtree.closures.gravel import GravelClosure
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
name, rise, dt_yr, years, wall = sys.argv[1], *[float(a) for a in sys.argv[2:6]]
r = RIVERS[name]; c = GravelClosure(D=0.03, transport_law="wong_parker_tapered") if name == "gravel" else r["c"]
Xi = 0.01 if name == "gravel" else 0.1; X = r["X"]
def network(Qs):
    return build_network([[]], [[]], x=[X.copy()], z=[r["S0"] * (x_bl(r) - X)], Q=[np.full(X.size, r["Q"])],
                         B=[np.full(X.size, r["B"])], S0=r["S0"], x_bl=x_bl(r), z_bl=0.0, Q_s_0=Qs)
k_w = k_w_for_widening_time(r, 0.07)
first = EvolvingChannelSolver(network(1e-6), c, Xi=Xi, k_w=k_w)
sec = first._section(first.h, first.z_f - first.z_t, first.b); Qs = float((sec["Qc"] + sec["Qf"])[0])
import os
taper = float(os.environ.get("BANK_TAPER", 0)) or None
s = EvolvingChannelSolver(network(Qs), c, Xi=Xi, k_w=k_w, water_level=rise, bank_taper_exponent=taper)
print("bank taper exponent: %s" % taper)
print(__doc__); print("river %s; water level at base level %.2f m above the valley floor there; bankfull depth %.3f m; supply %.6g m3/s; step %g yr" % (name, rise, s.h[0], Qs, dt_yr))
def outflow():
    q = s._section(s.h, s.z_f - s.z_t, s.b); return float(q["Qc"][s._out] + q["Qf"][s._out])
budget = [0.0]; fin = s._finish_step
def finished():
    fin(); budget[0] += s.last_substep_lengths[-1] * (s._supply.sum() - outflow())
s._finish_step = finished
v0 = s.stored_volume(); nt = int(round(years / dt_yr)); marks = set(int(round(nt * k / 5.0)) for k in range(1, 6))
parts = er = bo = fs = unc = 0; t0 = time.time(); k = 0; o = s._out
def report(tag):
    H = s.z_f - s.z_t; q = s._section(s.h, H, s.b); Sf = s._face_slope(s.z_t, q)
    cl = np.flatnonzero(s._closed) if s._closed is not None else []
    print("%s %5.0f yr | %4.0f s | parts %d (%d steps) | not converged %d | erased %d formed %d flow solves %d | no channel: %s | budget/throughput %.1e | outlet: bank %.3f depth %.3f width %.1f phi %.2f S_f/S0 %.3f | 10 above: bank %.3f depth %.3f width %.1f phi %.2f S_f/S0 %.3f | least energy slope / S0 %.4f" % (
        tag, k * dt_yr, time.time() - t0, parts, k, unc, er, bo, fs, list(map(int, cl)) if len(cl) <= 8 else "%d cells" % len(cl),
        abs(s.stored_volume() - v0 - budget[0]) / (s._supply.sum() * max(k, 1) * dt_yr * YR),
        H[o], s.h[o], s.b[o], q["phi"][o], q["S"][o] / r["S0"], H[o - 10], s.h[o - 10], s.b[o - 10], q["phi"][o - 10], q["S"][o - 10] / r["S0"], Sf.min() / r["S0"]), flush=True)
try:
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        while k < nt and time.time() - t0 < wall:
            s.evolve(1, dt_yr * YR); k += 1; parts += s.last_substeps; er += s.last_erased; bo += s.last_births; fs += s.last_flow_solves
            unc = sum("did not converge" in str(x.message) for x in w)
            if k in marks: report("at ")
    report("END" if k == nt else "BUDGET SPENT")
except Exception as e:
    print("STOPPED at step %d: %r" % (k + 1, e)); report("last state")
