"""The sand backwater with the channel width held (width="fixed"), beside the
same case with a dynamic width, under three settings of the solver.

Case (as bw5 and bw025 of analysis-energy-forms/forms_matrix.py): the sand
river (D 0.5 mm, Q 12,000 m3/s, valley 20 km, slope 1.5e-4, 101 nodes at 2 km),
Xi 0.1, water level 3 m above the valley floor at base level, supply the
initial channel's load. Fixed: the width of the dynamic model's initial
channel, held. Dynamic: banks that respond in 0.07 yr.
Settings: default = centered energy slope with face sections; mean = standard
step with the law face at kappa 1 (the two cells beside the face); three =
standard step with the law face at kappa 0 (three cells).
Columns: whole steps finished, in years, of the years asked (wall budget
100 s, by an alarm that stops a step in progress); parts (solves
that went through); solves not converged at the shortest part; outlet bank
height [m]; aggradation of the valley mean bed at the outlet and at the head
[m]; alternation of the bank height and of the drop of the energy line, each
max |x[k] - (x[k-1] + x[k+1]) / 2| over the mean of |x|.
Run: PYTHONPATH=../../src:../../tests python backwater_fixed_width.py"""
import signal, sys, time, warnings
import numpy as np
from test_dynamic_against_base import RIVERS, YR, x_bl, k_w_for_widening_time
from fluvtree.processes import build_network
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
print(__doc__)
r = RIVERS["sand"]; X = r["X"]
def network(Qs, b=None):
    nw = build_network([[]], [[]], x=[X.copy()], z=[r["S0"] * (x_bl(r) - X)], Q=[np.full(X.size, r["Q"])],
                       B=[np.full(X.size, r["B"])], S0=r["S0"], x_bl=x_bl(r), z_bl=0.0, Q_s_0=Qs)
    if b is not None:
        nw.set_segment_field(0, "b_engineered", b)
    return nw
class Budget(Exception):
    pass
def stop(*a):
    raise Budget()
signal.signal(signal.SIGALRM, stop)
def alt(x):
    return float(np.max(np.abs(x[1:-1] - 0.5 * (x[:-2] + x[2:]))) / np.mean(np.abs(x)))
k_w = k_w_for_widening_time(r, 0.07)
first = EvolvingChannelSolver(network(1e-6), r["c"], Xi=0.1, k_w=k_w)
sec = first._section(first.h, first.z_f - first.z_t, first.b); Qs = float((sec["Qc"] + sec["Qf"])[0])
print("\nsupply %.6g m3/s; width held at %.4f m" % (Qs, first.b[0]))
print("\nwidth   | setting | step [yr] | reached      | parts | not conv. | outlet bank | aggraded outlet, head | alternation bank, energy drop | wall")
for dt_yr, years in ((5.0, 500.0), (0.25, 20.0)):
    for width in ("fixed", "dynamic"):
        for setting, (form, rule, kappa) in (("default", ("centered", "section", 0.0)),
                                             ("mean", ("step", "law", 1.0)), ("three", ("step", "law", 0.0))):
            t0 = time.time()
            with warnings.catch_warnings(record=True) as wl:
                warnings.simplefilter("always")
                try:
                    if width == "fixed":
                        s = EvolvingChannelSolver(network(Qs, first.b.copy()), r["c"], Xi=0.1, width="fixed", water_level=3.0)
                    else:
                        s = EvolvingChannelSolver(network(Qs), r["c"], Xi=0.1, k_w=k_w, water_level=3.0)
                    s._energy_form, s._face_rule, s._face_kappa = form, rule, kappa
                    m0 = (s.b * s.z_t + (s._Bn - s.b) * s.z_f) / s._Bn
                    parts = k = 0; nt = int(round(years / dt_yr)); note = ""
                    signal.alarm(100)
                    while k < nt:
                        s.evolve(1, dt_yr * YR); parts += s.last_substeps; k += 1
                    signal.alarm(0)
                except Budget:
                    note = " (budget; last part %.3g yr)" % (s.last_substep_lengths[-1] / YR if s.last_substep_lengths else np.nan)
                except Exception as e:
                    signal.alarm(0)
                    note = " STOPPED %r" % (e,)
            unc = sum("did not converge" in str(x.message) for x in wl)
            m = (s.b * s.z_t + (s._Bn - s.b) * s.z_f) / s._Bn
            q = s._section(s.h, s.z_f - s.z_t, s.b); lev = s.z_t + q["E"]
            print("%-7s | %-7s | %-9g | %6.2f of %-3g | %5d | %9d | %11.4f | %8.4f, %8.4f | %.4f, %.4f | %.0f s%s" % (
                width, setting, dt_yr, k * dt_yr, years, parts, unc, (s.z_f - s.z_t)[s._out], (m - m0)[s._out], (m - m0)[0],
                alt(s.z_f - s.z_t), alt(lev[:-1] - lev[1:]), time.time() - t0, note), flush=True)
