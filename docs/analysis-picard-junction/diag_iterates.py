"""Instrumented Picard on the real hanging-junction step: one backward-Euler step (the solver's first step),
the same assembly as DiffusionSolver.evolve, recording per iterate the largest change and where, faces with
an adverse (cut-off) slope, faces that switch wall-bound <-> self-formed, and the cover factor at the junction."""
import sys, numpy as np
from scipy.sparse.linalg import spsolve
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from real_case import build

dt_yr = float(sys.argv[1]) if len(sys.argv) > 1 else 10.0
NIT = int(sys.argv[2]) if len(sys.argv) > 2 else 60
sv, rn, S, names, idx = build()
dt = dt_yr * 3.15576e7
Z = sv._pull_z(); z0 = np.concatenate(Z).copy()
floor = sv._read_floor()
Vhist = sv.geometry.storage_volume(z0); src = [z.copy() for z in Z]
c = sv.closure
def faceinfo(zf):
    Sf, Bv = sv._face_slope_width(zf)
    keep = sv._fu >= 0
    wall = np.zeros(len(Sf), bool)
    with np.errstate(all='ignore'):
        wall[keep] = c.channel_width(sv._fQ[keep], np.abs(Sf[keep])) >= Bv[keep]
    return Sf, wall
zf = z0.copy(); Sprev, wprev = faceinfo(zf)
print(f'dt = {dt_yr} yr; nodes {sv._n}, faces {len(sv._fu)}')
for k in range(NIT):
    LHS, RHS = sv._assemble_faces(Z, dt, src, 1.0, z0, Vhist, floor, None)
    out = spsolve(LHS, RHS)
    d = out - zf; j = int(np.argmax(np.abs(d)))
    Sf, wall = faceinfo(out)
    keep = sv._fu >= 0
    adverse = keep & (Sf <= 0)
    flip_adv = keep & ((Sf <= 0) != (Sprev <= 0))
    flip_wall = keep & (wall != wprev)
    below = int(np.sum(out < floor))
    print(f'it {k:2d}: max|dz| {abs(d[j]):9.3f} m at {names[j]} node {idx[j]} (z {out[j]:8.2f}, floor {floor[j]:8.2f});'
          f' adverse faces {adverse.sum():3d} (flipped {flip_adv.sum():2d}); wall flips {flip_wall.sum():2d}; nodes below floor {below}')
    zf = out; Sprev, wprev = Sf, wall
    Z = [out[sv._starts[i]:sv._starts[i] + sv._lengths[i]].copy() for i in range(len(sv._segs))]
np.save(__file__.rsplit('/', 1)[0] + f'/_last_iterate_dt{dt_yr:g}.npy', zf)
