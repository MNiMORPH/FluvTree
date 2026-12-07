"""Many steps on the real hanging-junction case with one nonlinear iteration variant; per step: converged or not
(max|R| < tol m), evaluations; plus wall time. Usage: trajectory.py <dt_yr> <nsteps> <mode> [tol] [euler|bdf2]
bdf2: first step backward Euler, then constant-step BDF2 (b = 2, c = 1/2, time_diag = 3/2), as DiffusionSolver.evolve."""
import sys, time, numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from real_case import build
from iterate_variants import run, YR
dt_yr, nst, mode = float(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
tol = float(sys.argv[4]) if len(sys.argv) > 4 else 1e-6
scheme = sys.argv[5] if len(sys.argv) > 5 else 'euler'
sv, rn, S, names, idx = build(); sv._exact_gprime = '--exact-gprime' in sys.argv; floor = sv._read_floor(); G = sv.geometry
z = np.concatenate(sv._pull_z()); zprev = None; t0 = time.time(); nfail = 0; nev = []
for k in range(nst):
    if scheme == 'bdf2' and zprev is not None:
        zh = 2.0 * z - 0.5 * zprev; Vh = 2.0 * G.storage_volume(z) - 0.5 * G.storage_volume(zprev)
        zn, h, ok = run(sv, zh, dt_yr * YR, mode, 100, floor, verbose=False, tol=tol, td=1.5, Vhist=Vh, zstart=z)
    else:
        zn, h, ok = run(sv, z, dt_yr * YR, mode, 100, floor, verbose=False, tol=tol)
    zprev, z = z, zn
    nfail += (not ok); nev.append(len(h))
    if not ok or k % 10 == 0:
        print(f'step {k:3d}: converged {ok}, evaluations {len(h)}, max|R| {h[-1]:.2e} m, min(z - floor) {np.min(z - floor):+.3f} m', flush=True)
print(f'{mode} {scheme} dt {dt_yr:g} yr x {nst}: unconverged steps {nfail}; evaluations mean {np.mean(nev):.1f}, max {max(nev)};'
      f' wall {time.time() - t0:.0f} s; final min(z - floor) {np.min(z - floor):+.3f} m', flush=True)
np.save(__file__.rsplit('/', 1)[0] + f'/_traj_{mode}_{scheme}_dt{dt_yr:g}.npy', z)
