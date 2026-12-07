"""Time and compare the loop and numpy face assemblies on the Minnesota-Mississippi +
St. Croix + Moose Lake-Kettle network (MississippiTerraces network_outlets_net.json,
1,917 nodes, 5 segments), width_mode capped, tapered floor H = 1 m, S0 = 1e-4 heads.
Usage: python time_faces.py <src> <net.json> <nt>"""
import sys, time, hashlib, warnings
sys.path.insert(0, sys.argv[1]); sys.path.insert(1, '/home/awickert/.claude/skills/river-valley-network/scripts')
warnings.simplefilter("ignore")
import numpy as np
from assemble_network import to_fluvtree
from fluvtree.solvers.diffusion import DiffusionSolver
from fluvtree.closures.sand import SandClosure
YR = 3.15576e7; nt = int(sys.argv[3])
C = SandClosure(D=5e-4, n=0.035, tau_crit_bank=6.0)
out = {}
for which in ("loop", "numpy"):
    rn = to_fluvtree(sys.argv[2], S0=1e-4)
    sv = DiffusionSolver(rn, C, width_mode="capped", floor_scale=1.0)
    if which == "loop":
        sv._assemble_faces = sv._assemble_faces_loop
    calls = [0, 0.0]
    f = sv._assemble_faces
    def timed(*a, **k):
        t0 = time.perf_counter(); r = f(*a, **k); calls[1] += time.perf_counter() - t0; calls[0] += 1; return r
    sv._assemble_faces = timed
    t0 = time.perf_counter()
    sv.evolve(nt=nt, dt=5 * YR, tol=1e-5)
    wall = time.perf_counter() - t0
    z = np.concatenate([rn.get_segment_field(s, "z") for s in rn.segment_ids])
    out[which] = z
    print("%-5s n=%d  evolve %d x 5 yr: %.2f s wall, %d assemblies, %.2f ms each, z sha256 %s"
          % (which, sv._n, nt, wall, calls[0], 1e3 * calls[1] / calls[0],
             hashlib.sha256(z.tobytes()).hexdigest()[:16]))
print("z identical:", np.array_equal(out["loop"], out["numpy"]))
