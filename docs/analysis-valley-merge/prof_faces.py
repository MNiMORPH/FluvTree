"""Per-part timing of one face assembly on the 1,917-node network (repeated 50 times)."""
import sys, time, warnings
sys.path.insert(0, sys.argv[1]); sys.path.insert(1, '/home/awickert/.claude/skills/river-valley-network/scripts')
warnings.simplefilter("ignore")
import numpy as np
from assemble_network import to_fluvtree
from fluvtree.solvers.diffusion import DiffusionSolver
from fluvtree.closures.sand import SandClosure
from scipy.sparse.linalg import spsolve
C = SandClosure(D=5e-4, n=0.035, tau_crit_bank=6.0)
rn = to_fluvtree(sys.argv[2], S0=1e-4)
sv = DiffusionSolver(rn, C, width_mode="capped", floor_scale=1.0)
Z = sv._pull_z(); Zf = np.concatenate(Z); fl = sv._read_floor(); dt = 5 * 3.15576e7
V = sv.geometry.storage_volume(Zf)
def t(f, k=50):
    t0 = time.perf_counter()
    for _ in range(k): r = f()
    return 1e3 * (time.perf_counter() - t0) / k, r
a, _ = t(lambda: sv._face_terms(Z, dt, Z, 1.0, fl, None))
b, (L, R) = t(lambda: sv._assemble_faces(Z, dt, Z, 1.0, Zf, V, fl, None))
c, _ = t(lambda: sv._assemble_faces_loop(Z, dt, Z, 1.0, Zf, V, fl, None), 10)
d, _ = t(lambda: spsolve(L, R))
print("ms per call: _face_terms %.2f | numpy assembly (incl. terms) %.2f | loop assembly %.2f | spsolve %.2f"
      % (a, b, c, d))
