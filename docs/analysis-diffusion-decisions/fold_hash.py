"""Item 1 (the fold): sha256 (first 16 hex) of z after runs of both solvers that go
through the valley-wall cap, and the z arrays saved to an .npz for comparison.

DiffusionSolver: the 12 width-mode runs of ../analysis-valley-merge/width_hash.py (the
Mississippi configuration: sand, hydraulic_radius False), the same 12 with
hydraulic_radius True, and gravel capped / valley on a narrowing reach.
FiniteVolumeSolver: the SandBed default (as in default_hash.py), sand and gravel on a
confluence whose valley narrows to 1 % (self-formed and wall-bound faces), sand with the
hydraulic radius there, an imposed width, and backwater (GraduallyVariedFlow).
Usage: python fold_hash.py <src dir> <out.npz>"""
import hashlib, sys, warnings
sys.path.insert(0, sys.argv[1]); warnings.simplefilter("ignore")
import numpy as np
from fluvtree.processes import build_network
from fluvtree.processes.alluvial import SandBed
from fluvtree.solvers.diffusion import DiffusionSolver
from fluvtree.solvers.finite_volume import FiniteVolumeSolver
from fluvtree.hydraulics import GraduallyVariedFlow
from fluvtree.closures.sand import SandClosure
from fluvtree.closures.gravel import GravelClosure
YRs = 3.15576e7
out = {}
def h(a):
    return hashlib.sha256(np.ascontiguousarray(a, float).tobytes()).hexdigest()[:16]
def record(name, rn):
    z = np.concatenate([rn.get_segment_field(s, "z") for s in rn.segment_ids])
    out[name] = z
    print("%-44s %s" % (name, h(z)))
def conf(S, Q, B, narrow=0.4, **kw):
    xa = np.linspace(0, 20e3, 21); xb = np.linspace(0, 15e3, 16); xm = np.linspace(21e3, 60e3, 40)
    z = lambda x: S * (61e3 - x)
    return build_network([[], [], [0, 1]], [[2], [2], []], x=[xa, xb, xm],
        z=[z(xa), z(xb) + 3, z(xm)], Q=[np.full(21, Q), np.full(16, Q/2), np.full(40, 1.5*Q)],
        B=[np.full(21, B), np.full(16, 0.5*B), np.linspace(B, narrow*B, 40)], x_bl=61e3, z_bl=0.0, **kw)

sand = SandClosure(D=5e-4, n=0.035, tau_crit_bank=6.0)
sand_rh = SandClosure(D=5e-4, n=0.035, tau_crit_bank=6.0, hydraulic_radius=True)
gravel = GravelClosure(D=0.03)
# --- DiffusionSolver: width_hash.py's 12, then with the hydraulic radius
for tag, C in (("", sand), (" R_h", sand_rh)):
    for mode in ("valley", "capped"):
        for floor in (None, "active", 2.0):
            for head in ("S0", "Qs0"):
                kw = dict(S0=[2e-4, 2.6e-4]) if head == "S0" else dict(S0=[2e-4, 2.6e-4], Q_s_0=0.3)
                rn = conf(2e-4, 3000., 2000., **kw)
                if floor is not None:
                    for s in rn.segment_ids:
                        zz = rn.get_segment_field(s, "z")
                        rn.set_segment_field(s, "z_floor", zz - (0.5 if s == 2 else 30.0))
                sv = DiffusionSolver(rn, C, width_mode=mode,
                                     floor_scale=floor if isinstance(floor, float) else None)
                sv.evolve(nt=10, dt=20*YRs, tol=1e-7)
                record("diff%s %s floor=%s head=%s" % (tag, mode, floor, head), rn)
# a narrow valley (to 1 %) with the hydraulic radius: where the two caps differ
for C, tag in ((sand, "sand"), (sand_rh, "sand R_h"), (gravel, "gravel")):
    for mode in ("valley", "capped"):
        S = 2e-3 if C is gravel else 2e-4
        Q = 300. if C is gravel else 3000.
        rn = conf(S, Q, 3 * C.channel_width(Q, S), narrow=0.01, S0=[S, 1.3 * S])
        sv = DiffusionSolver(rn, C, width_mode=mode)
        sv.evolve(nt=10, dt=20*YRs, tol=1e-7, max_iter=300)
        record("diff narrow %s %s" % (tag, mode), rn)
# --- FiniteVolumeSolver
rn = conf(2e-4, 1000., 1500., narrow=1.0, S0=[2e-4, 2.6e-4])
SandBed(rn, D=5e-4, n=0.035, tau_crit_bank=6.0).step(50*YRs, nt=5)
record("FV SandBed default", rn)
for C, tag in ((sand, "sand"), (sand_rh, "sand R_h"), (gravel, "gravel")):
    S = 2e-3 if C is gravel else 2e-4
    Q = 300. if C is gravel else 3000.
    rn = conf(S, Q, 3 * C.channel_width(Q, S), narrow=0.01, S0=[S, 1.3 * S])
    sv = FiniteVolumeSolver(rn, C)
    sv.evolve(nt=10, dt=20*YRs, tol=1e-7)
    record("FV narrow %s" % tag, rn)
rn = conf(2e-4, 3000., 2000., S0=[2e-4, 2.6e-4])
for s in rn.segment_ids:
    n = len(rn.get_segment_field(s, "z"))
    rn.set_segment_field(s, "b_engineered", np.where(np.arange(n) % 3 == 0, 150.0, np.nan))
FiniteVolumeSolver(rn, sand).evolve(nt=10, dt=20*YRs, tol=1e-7)
record("FV imposed width", rn)
x = np.arange(0.0, 100e3 + 1.0, 2e3); xbl = x[-1] + 2e3
rn = build_network([[]], [[]], x=[x], z=[2e-4 * (xbl - x)], Q=[np.full(x.size, 3000.)],
                   B=[np.linspace(4000., 300., x.size)], x_bl=xbl, z_bl=0.0, Q_s_0=0.5)
FiniteVolumeSolver(rn, sand, hydraulics=GraduallyVariedFlow(water_level=25.0)).evolve(nt=5, dt=20*YRs)
record("FV backwater", rn)
np.savez(sys.argv[2], **out)
