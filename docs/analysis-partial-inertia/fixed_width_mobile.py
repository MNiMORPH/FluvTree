"""Mobile bed at fixed width (plan T6): the gravel river of the tests at three bed
slopes (Froude number 0.68, 1.08, 1.37), width = the closure's own at that slope,
flow in bank at the start, supply 0.8, 0.5 and 2 times the load at the initial
slope, as supercritical_fade.py; with the fading of the velocity head
(`_inertia_fade = (10, 1)`), the fitted friction weight (`_friction_fit = 10/3`),
both, or neither, against the finite-volume solver with normal flow (FV).
Run from the repository root: PYTHONPATH=src python docs/analysis-partial-inertia/fixed_width_mobile.py <S0> <factor>
Columns: S0 bed slope; Fr = V / sqrt(g h) of the starting flow; supply factor;
options; yr = model years reached of 50 (1-yr steps, 60-s limit); parts = sum of
parts of steps; warn = warnings raised; dz head, dz mid = change of thalweg at
cell 0 and cell 50 [m]; FV = the same from FiniteVolumeSolver."""
import sys, signal, warnings, numpy as np
sys.path.insert(0, "tests")
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
from fluvtree.solvers.finite_volume import FiniteVolumeSolver
from test_dynamic_against_base import RIVERS, YR, net
class Late(Exception): pass
def late(*a): raise Late
signal.signal(signal.SIGALRM, late)
S0, factor = float(sys.argv[1]), float(sys.argv[2])
OPTS = (("neither", {}), ("fade", dict(_inertia_fade=(10.0, 1.0))), ("fit", dict(_friction_fit=10 / 3)),
        ("both", dict(_inertia_fade=(10.0, 1.0), _friction_fit=10 / 3)))
r = dict(RIVERS["gravel"]); r["S0"] = S0; b = float(r["c"].channel_width(r["Q"], S0)); r["B"] = 5.0 * b
nw = net(r, factor); nw.set_segment_field(0, "b_engineered", np.full(r["X"].size, b))
fv = FiniteVolumeSolver(nw, r["c"]); z0 = np.asarray(nw.get_segment_field(0, "z")).copy()
with warnings.catch_warnings():
    warnings.simplefilter("ignore"); fv.evolve(50, YR)
dzfv = np.asarray(nw.get_segment_field(0, "z")) - z0
for label, opt in OPTS:
    nw = net(r, factor); nw.set_segment_field(0, "b_engineered", np.full(r["X"].size, b))
    s = EvolvingChannelSolver(nw, r["c"], Xi=0.1, width="fixed")
    for k, v in opt.items():
        assert hasattr(s, k); setattr(s, k, v)
    Fr = (r["Q"] / (b * s.h[0])) / np.sqrt(9.805 * s.h[0]); zt0 = s.z_t.copy()
    yr = parts = nwarn = 0; note = ""
    signal.alarm(60)
    try:
        for _ in range(50):
            with warnings.catch_warnings(record=True) as w:
                warnings.simplefilter("always"); s.evolve(1, YR)
            yr += 1; parts += s.last_substeps; nwarn += len(w)
    except Late: note = "TIME LIMIT"
    except Exception as e: note = type(e).__name__ + ": " + str(e)[:70]
    signal.alarm(0)
    d = s.z_t - zt0
    print("S0 %.3f Fr %.2f | x%.1f %-7s yr %2d parts %5d warn %3d | dz head %8.4f mid %8.4f | FV %8.4f %8.4f %s" % (
        S0, Fr, factor, label, yr, parts, nwarn, d[0], d[50], dzfv[0], dzfv[50], note), flush=True)
