"""Fixed width, flow in bank at the start: the gravel river of the tests at three
bed slopes (Froude number 0.68, 1.08, 1.37), width = the closure's own at that
slope, supply 0.8 and 0.5 of the load at the initial slope (incision), as
analysis-fixed-width/supercritical_flow.py; here with the velocity head fading
towards critical flow (trial `_inertia_fade` = m of 1 - Fr^m; None: the solver
as it is), against the finite-volume solver with normal flow.
Run from the repository root: PYTHONPATH=src python docs/analysis-partial-inertia/supercritical_fade.py"""
FORMS = (None, 10.0, 4.0, 2.0)
import sys, time, signal, warnings, numpy as np
sys.path.insert(0, "tests")
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
from fluvtree.solvers.finite_volume import FiniteVolumeSolver
from test_dynamic_against_base import RIVERS, YR, net
class Late(Exception): pass
def late(*a): raise Late
signal.signal(signal.SIGALRM, late)
print("columns: S0 bed slope; Fr = V / sqrt(g h) of the starting flow; supply factor; m of the fading (None: none);")
print("  yr = model years reached of 50 (1-yr steps, 60-s limit); parts = sum of parts; warn = solves accepted unconverged;")
print("  dz head, dz mid = change of thalweg at cell 0 and cell 50 [m]; FV = same from FiniteVolumeSolver (normal flow)")
for S0 in (0.005, 0.02, 0.04):
    r = dict(RIVERS["gravel"]); r["S0"] = S0; r["B"] = 5.0 * float(r["c"].channel_width(r["Q"], S0))
    b = float(r["c"].channel_width(r["Q"], S0))
    for factor in (0.8, 0.5):
        nw = net(r, factor); nw.set_segment_field(0, "b_engineered", np.full(r["X"].size, b))
        fv = FiniteVolumeSolver(nw, r["c"]); z0 = np.asarray(nw.get_segment_field(0, "z")).copy()
        with warnings.catch_warnings():
            warnings.simplefilter("ignore"); fv.evolve(50, YR)
        dzfv = np.asarray(nw.get_segment_field(0, "z")) - z0
        for form in FORMS:
            nw = net(r, factor); nw.set_segment_field(0, "b_engineered", np.full(r["X"].size, b))
            s = EvolvingChannelSolver(nw, r["c"], Xi=0.1, width="fixed"); s._inertia_fade = form
            Fr = (r["Q"] / (b * s.h[0])) / np.sqrt(9.805 * s.h[0]); zt0 = s.z_t.copy()
            yr = parts = 0; nwarn = 0; note = ""
            signal.alarm(30)
            try:
                for _ in range(50):
                    with warnings.catch_warnings(record=True) as w:
                        warnings.simplefilter("always"); s.evolve(1, YR)
                    yr += 1; parts += s.last_substeps; nwarn += len(w)
            except Late: note = "TIME LIMIT"
            except Exception as e: note = type(e).__name__ + ": " + str(e)[:60]
            signal.alarm(0)
            d = s.z_t - zt0
            print("S0 %.3f b %6.1f h %.3f Fr %.2f | x%.1f m %-5s yr %2d parts %6d warn %4d | dz head %8.4f mid %8.4f | FV %8.4f %8.4f %s" % (
                S0, b, s.h[0] if yr == 0 else float('nan'), Fr, factor, form, yr, parts, nwarn, d[0], d[50], dzfv[0], dzfv[50], note), flush=True)
