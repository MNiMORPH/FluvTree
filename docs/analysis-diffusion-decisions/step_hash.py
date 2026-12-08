"""Items 2 and 3: sha256 (first 16 hex) of z after DiffusionSolver runs whose step ratios
stay within 1 + sqrt(2): uniform steps, and steps that double and halve (ratios 2 and
0.5), with no width mode, capped, valley, and capped on a tapered floor that is reached.
Usage: python step_hash.py <src dir>"""
import hashlib, sys, warnings
sys.path.insert(0, sys.argv[1]); warnings.simplefilter("ignore")
import numpy as np
from fluvtree.processes import build_network
from fluvtree.solvers.diffusion import DiffusionSolver
from fluvtree.closures.sand import SandClosure
from fluvtree.closures.gravel import GravelClosure
YR = 3.15576e7
def h(a):
    return hashlib.sha256(np.ascontiguousarray(a, float).tobytes()).hexdigest()[:16]
def conf(S, Q, B, **kw):
    xa = np.linspace(0, 20e3, 21); xb = np.linspace(0, 15e3, 16); xm = np.linspace(21e3, 60e3, 40)
    z = lambda x: S * (61e3 - x)
    return build_network([[], [], [0, 1]], [[2], [2], []], x=[xa, xb, xm],
        z=[z(xa), z(xb) + 3, z(xm)], Q=[np.full(21, Q), np.full(16, Q/2), np.full(40, 1.5*Q)],
        B=[np.full(21, B), np.full(16, 0.5*B), np.linspace(B, 0.4*B, 40)], x_bl=61e3, z_bl=0.0, **kw)
sand = SandClosure(D=5e-4, n=0.035, tau_crit_bank=6.0)
steps = {"uniform": [20.0] * 12, "double-halve": [20, 40, 80, 40, 20, 40, 80, 160, 80, 40, 20, 20]}
for name, C, S, Q, mode, floor in (
        ("sand default", sand, 2e-4, 3000., None, None),
        ("gravel default", GravelClosure(D=0.03), 2e-3, 300., None, None),
        ("sand capped", sand, 2e-4, 3000., "capped", None),
        ("sand valley", sand, 2e-4, 3000., "valley", None),
        ("sand capped taper", sand, 2e-4, 3000., "capped", 0.5)):
    for sname, st in steps.items():
        rn = conf(S, Q, 2000., S0=[S, 1.3 * S], Q_s_0=0.0 if floor else None)
        if floor:
            for s in rn.segment_ids:
                rn.set_segment_field(s, "z_floor", rn.get_segment_field(s, "z") - floor)
        sv = DiffusionSolver(rn, C, width_mode=mode, floor_scale=1.0 if floor else None)
        for d in st:
            sv.evolve(nt=1, dt=d * YR, tol=1e-8, max_iter=300)
        print("%-18s %-12s %s" % (name, sname, h(np.concatenate([rn.get_segment_field(s, "z")
                                                                 for s in rn.segment_ids]))))
