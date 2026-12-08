"""Hash default runs: DiffusionSolver (sand, gravel; confluence network), SandBed
process at its defaults (FiniteVolumeSolver), and the evolving channel (sand river).
Usage: python default_hash.py <src dir> <FluvTree tree for docs/analysis-stage2-benchmark>"""
import hashlib, sys, os, warnings
sys.path.insert(0, sys.argv[1])
sys.path.insert(1, os.path.join(sys.argv[2], "docs", "analysis-stage2-benchmark"))
warnings.simplefilter("ignore")
import numpy as np
import fluvtree
from fluvtree.processes import build_network
from fluvtree.solvers.diffusion import DiffusionSolver
from fluvtree.closures.sand import SandClosure
from fluvtree.closures.gravel import GravelClosure
from fluvtree.processes.alluvial import SandBed
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
from rivers import RIVERS, YR, x_bl, k_w_for_widening_time
print("fluvtree from", os.path.dirname(fluvtree.__file__))
def h(arrs):
    m = hashlib.sha256()
    for a in arrs: m.update(np.ascontiguousarray(a, float).tobytes())
    return m.hexdigest()[:16]
def conf(S, Q, Bw):
    xa = np.linspace(0, 20e3, 21); xb = np.linspace(0, 15e3, 16); xm = np.linspace(21e3, 60e3, 40)
    z = lambda x: S * (61e3 - x)
    return build_network([[], [], [0, 1]], [[2], [2], []], x=[xa, xb, xm],
        z=[z(xa), z(xb) + 3, z(xm)], Q=[np.full(21, Q), np.full(16, Q/2), np.full(40, 1.5*Q)],
        B=[np.full(21, Bw), np.full(16, Bw), np.full(40, Bw)], S0=[S, 1.3*S], x_bl=61e3, z_bl=0.0)
YRs = 3.15576e7
for name, C, S, Q in (("sand", SandClosure(D=5e-4, n=0.035, tau_crit_bank=6.0), 2e-4, 1000.),
                      ("gravel", GravelClosure(D=0.03), 2e-3, 100.)):
    rn = conf(S, Q, 1500.)
    sv = DiffusionSolver(rn, C)
    sv.evolve(nt=20, dt=50*YRs, tol=1e-6)
    print("diffusion default %-6s" % name, h([rn.get_segment_field(s, "z") for s in rn.segment_ids]))
rn = conf(2e-4, 1000., 1500.)
p = SandBed(rn, D=5e-4, n=0.035, tau_crit_bank=6.0)
p.step(50*YRs, nt=5)
print("SandBed default (FV)    ", h([rn.get_segment_field(s, "z") for s in rn.segment_ids]))
r = RIVERS["sand"]; X = r["X"]
net = build_network([[]], [[]], x=[X.copy()], z=[r["S0"] * (x_bl(r) - X)],
    Q=[np.full(X.size, r["Q"])], B=[np.full(X.size, r["B"])],
    x_bl=x_bl(r), z_bl=0.0, water_surface_bl="normal", Q_s_0=0.05)
s = EvolvingChannelSolver(net, r["c"], Xi=0.1, k_w=k_w_for_widening_time(r, 0.07))
for _ in range(10): s.evolve(1, YR)
print("evolving channel sand   ", h([s.z_t, s.z_f, s.b]))
