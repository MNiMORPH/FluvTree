"""Item 4: how the steps of tests/test_gravel_width_modes.py converge. For each run: steps
Picard converged, steps retaken by Newton and their end (converged, or the warning), and
p_eff = d ln Q_s / d ln S on the final faces (Picard's lagged conductance contracts by
-(p_eff - 1)). Run from the repository root."""
import sys, warnings
sys.path.insert(0, "src"); sys.path.insert(0, "tests")
import numpy as np
import test_gravel_width_modes as t
from fluvtree.processes import build_network
from fluvtree.solvers.diffusion import DiffusionSolver
for mode, widest in (("capped", 3.0), ("valley", 1.0)):
    B = np.linspace(widest, 0.3, t.X.size) * t.B_THR
    rn = build_network([[]], [[]], x=[t.X.copy()], z=[1.5 * t.S * (t.X_BL - t.X)],
                       Q=[np.full(t.X.size, t.Q)], B=[B], x_bl=t.X_BL, z_bl=0.0, Q_s_0=t.QS0)
    sv = DiffusionSolver(rn, t.G, width_mode=mode)
    calls = {"newton": 0}
    orig = sv._newton_step
    def counted(*a, **k):
        calls["newton"] += 1
        return orig(*a, **k)
    sv._newton_step = counted
    msgs = []
    for _ in range(40):
        with warnings.catch_warnings(record=True) as wl:
            warnings.simplefilter("always")
            sv.evolve(nt=1, dt=t.DT, tol=1e-8, max_iter=500)
        msgs += [str(w.message) for w in wl]
    fs = sv.face_state()
    eps = 1e-6
    pe = np.log(sv._face_flux_law(fs["Q"], fs["S"] * (1 + eps), fs["B_valley"])
                / sv._face_flux_law(fs["Q"], fs["S"] * (1 - eps), fs["B_valley"])) / np.log((1 + eps) / (1 - eps))
    print("%s: 40 steps, Newton retakes %d, warnings %d %s" % (mode, calls["newton"], len(msgs), sorted(set(m[:95] for m in msgs))))
    print("    p_eff on the final faces: self-formed %s, wall-bound min %.3f max %.3f" % (
        np.unique(np.round(pe[~fs["wall_bound"]], 4)), pe[fs["wall_bound"]].min(), pe[fs["wall_bound"]].max()))
