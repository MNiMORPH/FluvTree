"""The real hanging-junction case (Moose Lake-Kettle switched on at 20,000 m3/s onto the 13.9 ka state of AW's
run_outlets_demo) through DiffusionSolver.evolve: nsteps of dt_yr (Euler, then BDF2), tol, one iteration mode.
Prints unconverged steps (RuntimeWarnings), wall time, min(z - floor), and the junction drop at the end.
Run from the worktree root with PYTHONPATH=src (real_case.py, beside this file, builds the case).
Usage: real_case_evolve.py <dt_yr> <nsteps> <auto|picard|newton> [tol]"""
import sys, time, warnings
import numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import fluvtree.solvers.diffusion as _D   # import first: the runner puts the frozen ~/models/FluvTree/src on sys.path
from real_case import build
import os
assert _D.__file__.startswith(os.path.abspath(__file__).rsplit('/docs/', 1)[0] + '/src/'), _D.__file__   # this worktree's tree
dt_yr, nst, mode = float(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
tol = float(sys.argv[4]) if len(sys.argv) > 4 else 1e-6
sv, rn, S, names, idx = build(); fl = sv._read_floor()
t0 = time.time(); bad = 0; lowest = np.inf
for k in range(nst):
    with warnings.catch_warnings(record=True) as W:
        warnings.simplefilter("always")
        sv.evolve(nt=1, dt=dt_yr * 3.15576e7, tol=tol, max_iter=100, iteration=mode)
    nw = sum(issubclass(w.category, RuntimeWarning) for w in W); bad += nw
    z = np.concatenate(sv._pull_z()); lowest = min(lowest, float(np.min(z - fl)))
    if nw or k % 10 == 0:
        print(f"step {k:3d}: unconverged {nw}, min(z - floor) {np.min(z - fl):+.3f} m, max z {np.max(z):.1f} m", flush=True)
mk = [s for s in S if s['name'] == 'moose_lake_kettle[0]'][0]['id']; sc = [s for s in S if s['name'] == 'st_croix[1]'][0]['id']
print(f"{mode} dt {dt_yr:g} yr x {nst}: unconverged steps {bad}; wall {time.time() - t0:.0f} s; min(z - floor) {np.min(z - fl):+.3f} m (lowest over the run {lowest:+.3f} m);"
      f" junction drop {rn.get_segment_field(mk, 'z')[-1] - rn.get_segment_field(sc, 'z')[0]:.2f} m", flush=True)
