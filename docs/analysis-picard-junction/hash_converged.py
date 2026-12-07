"""SHA-256 of the final bed after runs on which Picard converges, to check that a solver change leaves them
bit-identical. Each run: the two-tributary confluence of tests/test_network_width_modes.py (under-steep start), 5 steps
of 3e10 s (Euler, then BDF2), in one configuration; prints the hash and whether any RuntimeWarning was raised."""
import hashlib, sys, warnings
import numpy as np
from fluvtree.processes import build_network
from fluvtree.solvers.diffusion import DiffusionSolver
from fluvtree.closures.sand import SandClosure

C = SandClosure(D=0.5e-3, n=0.035, tau_crit_bank=6.0)
QT, QM, BT, BM, S_EQ = 6000.0, 12000.0, 1500.0, 3000.0, 1.5e-4
XT = np.arange(0.0, 60e3 + 1.0, 2e3); XM = np.arange(61e3, 200e3 + 1.0, 2e3); X_BL = XM[-1] + 2e3


def net(width_mode, floor, taper):
    zm = 0.6 * S_EQ * (X_BL - XM); zt = zm[0] + 0.6 * S_EQ * (XM[0] - XT)
    rn = build_network([[], [], [0, 1]], [[2], [2], []], x=[XT.copy(), XT.copy(), XM.copy()],
                       z=[zt.copy(), zt.copy(), zm.copy()], Q=[np.full(XT.size, QT)] * 2 + [np.full(XM.size, QM)],
                       B=[np.full(XT.size, BT)] * 2 + [np.full(XM.size, BM)], S0=S_EQ, x_bl=X_BL, z_bl=0.0)
    if floor:
        rn.set_segment_field(0, "z_floor", zt - 1000.0); rn.set_segment_field(1, "z_floor", zt - 1000.0)
        rn.set_segment_field(2, "z_floor", zm - 0.5)
    return rn, DiffusionSolver(rn, C, width_mode=width_mode, floor_scale=taper)


CASES = [("self-formed stencil", None, False, None, dict(niter=5)),
         ("self-formed stencil tol", None, False, None, dict(tol=1e-9, max_iter=300)),
         ("capped tol", "capped", False, None, dict(tol=1e-9, max_iter=300)),
         ("capped niter", "capped", False, None, dict(niter=8)),
         ("valley tol", "valley", False, None, dict(tol=1e-9, max_iter=300)),
         ("capped taper tol", "capped", True, 1.0, dict(tol=1e-9, max_iter=300)),
         ("capped active set tol", "capped", True, None, dict(tol=1e-9, max_iter=300))]
for name, wm, fl, taper, kw in CASES:
    rn, sv = net(wm, fl, taper)
    with warnings.catch_warnings(record=True) as W:
        warnings.simplefilter("always")
        for _ in range(5):
            sv.evolve(nt=1, dt=3e10, **kw)
    z = np.concatenate([rn.get_segment_field(s, "z") for s in (0, 1, 2)])
    nw = sum(issubclass(w.category, RuntimeWarning) for w in W)
    print(f"{name:26s} {hashlib.sha256(z.tobytes()).hexdigest()[:16]}  RuntimeWarnings {nw}")

# Runs whose steps Newton retakes (auto) or takes (newton): the synthetic hanging junction of
# tests/test_hanging_junction.py, 4 steps (Euler, then BDF2).
sys.path.insert(0, __file__.rsplit('/docs/', 1)[0] + '/tests')
import test_hanging_junction as T
for it in ("auto", "newton"):
    for dt_yr in (1.0, 10.0):
        rn, sv = T._network()
        with warnings.catch_warnings(record=True) as W:
            warnings.simplefilter("always")
            for _ in range(4):
                sv.evolve(nt=1, dt=dt_yr * T.YR, tol=1e-6, max_iter=100, iteration=it)
        z = T._flat(rn)
        nw = sum(issubclass(w.category, RuntimeWarning) for w in W)
        print(f"junction {it} dt {dt_yr:g} yr".ljust(26) + f" {hashlib.sha256(z.tobytes()).hexdigest()[:16]}  RuntimeWarnings {nw}"
              f"  min(z - floor) {np.min(z - sv._read_floor()):+.3f}")
