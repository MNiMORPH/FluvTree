"""Sand beds (plan T6): the sand backwater of analysis-fixed-width/backwater_fixed_width.py
(D 0.5 mm, 12,000 m3/s, valley 20 km, slope 1.5e-4, 101 nodes at 2 km, Xi 0.1,
water level 3 m above the valley floor at base level, supply the initial
channel's load), 500 yr in steps of 5 yr, width held and dynamic (banks that
respond in 0.07 yr), under the solver's defaults and with the trial options
`_friction_fit = 10/3`, `_inertia_fade = (10, 1)`, and both.
Columns: years reached (100-s limit); parts of steps; outlet bank height [m];
rise of the valley's mean bed at the outlet and at the head [m]; the largest
difference of the mean bed from the run under the defaults [m]; the range of
the fitted weight over the reaches at the end; wall time.
Run: PYTHONPATH=src:tests python docs/analysis-partial-inertia/sand_backwater_options.py"""
import signal, time, warnings
import numpy as np
from test_dynamic_against_base import RIVERS, YR, x_bl, k_w_for_widening_time
from fluvtree.processes import build_network
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
print(__doc__)
r = RIVERS["sand"]; X = r["X"]
def network(Qs, b=None):
    nw = build_network([[]], [[]], x=[X.copy()], z=[r["S0"] * (x_bl(r) - X)], Q=[np.full(X.size, r["Q"])],
                       B=[np.full(X.size, r["B"])], S0=r["S0"], x_bl=x_bl(r), z_bl=0.0, Q_s_0=Qs)
    if b is not None: nw.set_segment_field(0, "b_engineered", b)
    return nw
class Budget(Exception): pass
def stop(*a): raise Budget()
signal.signal(signal.SIGALRM, stop)
k_w = k_w_for_widening_time(r, 0.07)
first = EvolvingChannelSolver(network(1e-6), r["c"], Xi=0.1, k_w=k_w)
sec = first._section(first.h, first.z_f - first.z_t, first.b); Qs = float((sec["Qc"] + sec["Qf"])[0])
for width in ("fixed", "dynamic"):
    base = None
    for label, opt in (("defaults", {}), ("fit", dict(_friction_fit=10 / 3)), ("fade", dict(_inertia_fade=(10.0, 1.0))),
                       ("both", dict(_friction_fit=10 / 3, _inertia_fade=(10.0, 1.0)))):
        t0 = time.time(); note = ""
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            if width == "fixed":
                s = EvolvingChannelSolver(network(Qs, first.b.copy()), r["c"], Xi=0.1, width="fixed", water_level=3.0)
            else:
                s = EvolvingChannelSolver(network(Qs), r["c"], Xi=0.1, k_w=k_w, water_level=3.0)
            for k, v in opt.items():
                assert hasattr(s, k); setattr(s, k, v)
            m0 = (s.b * s.z_t + (s._Bn - s.b) * s.z_f) / s._Bn
            parts = yr = 0
            signal.alarm(100)
            try:
                while yr < 500:
                    s.evolve(1, 5 * YR); parts += s.last_substeps; yr += 5
            except Budget: note = " (time limit)"
            signal.alarm(0)
        m = (s.b * s.z_t + (s._Bn - s.b) * s.z_f) / s._Bn
        if base is None: base = m
        w = ""
        if s._friction_fit is not None:
            psi = s._fitted_weight(s._section(s.h, s.z_f - s.z_t, s.b), s.h)[0][:-1]
            w = "%.3f to %.3f" % (psi.min(), psi.max())
        print("%-7s | %-8s | %3d yr | parts %4d | outlet bank %.4f | rise outlet %.4f head %.4f | from defaults %.4f | weight %-14s | %3.0f s%s"
              % (width, label, yr, parts, (s.z_f - s.z_t)[-1], (m - m0)[-1], (m - m0)[0], np.max(np.abs(m - base)), w or "0.5", time.time() - t0, note), flush=True)
