"""Hash width-mode runs (valley, capped, active-set floor, tapered floor, S0 heads and
a network Q_s_0) on a confluence network. Usage: python width_hash.py <src dir>"""
import hashlib, sys, os, warnings
sys.path.insert(0, sys.argv[1]); warnings.simplefilter("ignore")
import numpy as np
import fluvtree
from fluvtree.processes import build_network
from fluvtree.solvers.diffusion import DiffusionSolver
from fluvtree.closures.sand import SandClosure
print("fluvtree from", os.path.dirname(fluvtree.__file__))
def h(arrs):
    m = hashlib.sha256()
    for a in arrs: m.update(np.ascontiguousarray(a, float).tobytes())
    return m.hexdigest()[:16]
def conf(S, Q, B, **kw):
    xa = np.linspace(0, 20e3, 21); xb = np.linspace(0, 15e3, 16); xm = np.linspace(21e3, 60e3, 40)
    z = lambda x: S * (61e3 - x)
    rn = build_network([[], [], [0, 1]], [[2], [2], []], x=[xa, xb, xm],
        z=[z(xa), z(xb) + 3, z(xm)], Q=[np.full(21, Q), np.full(16, Q/2), np.full(40, 1.5*Q)],
        B=[np.full(21, B), np.full(16, 0.5*B), np.linspace(B, 0.4*B, 40)], x_bl=61e3, z_bl=0.0, **kw)
    return rn, z
YRs = 3.15576e7
C = SandClosure(D=5e-4, n=0.035, tau_crit_bank=6.0)
for mode in ("valley", "capped"):
    for floor in (None, "active", 2.0):
        for head in ("S0", "Qs0"):
            kw = dict(S0=[2e-4, 2.6e-4]) if head == "S0" else dict(S0=[2e-4, 2.6e-4], Q_s_0=0.3)
            rn, z = conf(2e-4, 3000., 2000., **kw)
            if floor is not None:
                for s in rn.segment_ids:
                    zz = rn.get_segment_field(s, "z")
                    rn.set_segment_field(s, "z_floor", zz - (0.5 if s == 2 else 30.0))
            sv = DiffusionSolver(rn, C, width_mode=mode,
                                 floor_scale=floor if isinstance(floor, float) else None)
            sv.evolve(nt=10, dt=20*YRs, tol=1e-7)
            print("%-6s floor=%-6s head=%-3s" % (mode, floor, head),
                  h([rn.get_segment_field(s, "z") for s in rn.segment_ids]))
