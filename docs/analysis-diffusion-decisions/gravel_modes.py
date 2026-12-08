"""Item 4: gravel (GravelClosure, Wong-Parker) in DiffusionSolver width modes "valley"
and "capped" on a 20-km reach (41 nodes, Q 100 m3/s, supply = the self-formed flux at
S 2e-3, start at 1.5 S) whose valley narrows linearly between two multiples of the
self-formed width b_thr. 200 steps of 50 yr, tol 1e-10. Per run: warnings by kind, NaN,
the per-step budget with the step weights, wall-bound faces, export / supply, and the
slope against the slope at which each face's own law passes the supply.
Usage: python gravel_modes.py <src dir> [iteration]"""
import sys, warnings
sys.path.insert(0, sys.argv[1])
import numpy as np
from scipy.optimize import brentq
from fluvtree.processes import build_network
from fluvtree.solvers.diffusion import DiffusionSolver
from fluvtree.closures.gravel import GravelClosure
it = sys.argv[2] if len(sys.argv) > 2 else "auto"
G = GravelClosure(D=0.03)
Q, S = 100.0, 2e-3
X = np.arange(0.0, 20e3 + 1, 500.0); XBL = X[-1] + 500.0
b_thr = G.channel_width(Q, S)
QS0 = G.sediment_discharge(Q, S)
YR = 3.15576e7; DT = 50 * YR
print("b_thr %.4g m at S %g; supply %.6e m3/s; iteration %s" % (b_thr, S, QS0, it))
for mode in ("valley", "capped"):
    for lo, hi in ((1.0, 0.3), (3.0, 0.3)):
        B = np.linspace(lo, hi, X.size) * b_thr
        rn = build_network([[]], [[]], x=[X.copy()], z=[1.5 * S * (XBL - X)], Q=[np.full(X.size, Q)],
                           B=[B.copy()], x_bl=XBL, z_bl=0.0, Q_s_0=QS0)
        sv = DiffusionSolver(rn, G, width_mode=mode)
        A = (1 - G.lambda_p) * sv._node_area
        out = sv._fd[sv._fu >= 0] < 0
        zm = zn = rn.get_segment_field(0, "z").copy()
        worst, kinds, first_bad = 0.0, {}, None
        for k in range(200):
            with warnings.catch_warnings(record=True) as wl:
                warnings.simplefilter("always")
                sv.evolve(nt=1, dt=DT, tol=1e-10, max_iter=500, iteration=it)
            for w_ in wl:
                key = "%s: %s" % (w_.category.__name__, str(w_.message).split(" in ")[0][:40])
                kinds[key] = kinds.get(key, 0) + 1
                if first_bad is None:
                    first_bad = k
            z1 = rn.get_segment_field(0, "z").copy(); w = sv.step_weights
            ex = float(np.sum(sv.face_state()["Q_s"][out]))
            lhs = np.sum(A * (w["a"] * z1 - w["b"] * zn + w["c"] * zm))
            err = abs(lhs - DT * (QS0 - ex)) / (DT * QS0)
            worst = err if not np.isfinite(err) else max(worst, err)
            zm, zn = zn, z1
            if not np.all(np.isfinite(z1)):
                break
        fs = sv.face_state()
        wb = fs["wall_bound"]
        msg = "%-6s B/b_thr %.1f->%.1f: steps %d, NaN %s, first warning at step %s" % (
            mode, lo, hi, k + 1, not np.all(np.isfinite(z1)), first_bad)
        if np.all(np.isfinite(z1)):
            S_inv = np.array([brentq(lambda s: float(sv._face_flux_law(q, s, bv)) - QS0, 1e-7, 1.0)
                              for q, bv in zip(fs["Q"], fs["B_valley"])])
            sw = int(np.argmax(wb)) if wb.any() else -1
            msg += ("\n       budget error max %.3e of supply; wall-bound faces %d of %d (first %d); "
                    "export/supply %.10f; max |S/S_inv - 1| %.3e" % (
                        worst, int(wb.sum()), wb.size, sw, ex / QS0, np.max(np.abs(fs["S"] / S_inv - 1))))
            if mode == "capped":
                bt = G.channel_width(fs["Q"], fs["S"])
                msg += ("\n       wall_bound == (b_thr >= B) on every face: %s; b_thr/B either side of the "
                        "first wall-bound face: %s" % (np.array_equal(wb, bt >= fs["B_valley"]),
                                                       np.round(bt[max(sw - 1, 0):sw + 1] / fs["B_valley"][max(sw - 1, 0):sw + 1], 4)))
        print(msg)
        for key, n in kinds.items():
            print("       %4d x %s" % (n, key))
