"""
Case E with the relief floor (docs/analysis-relief-floor/NOTES.md).

    python docs/analysis-relief-floor/trial.py OUT_DIR S B_R K [NCELLS]

S       ``floodplain_relief`` [m]; the twin tributaries' start is computed with it
        (shape "even"). 0: today's code, no floor (the reference's runs).
B_R     the floor's width [m]; "d": AW's default, 20 S
K       each 5-yr step of case E taken as K equal steps
NCELLS  cells of tributary 1 stripped of their channel (default: all, T.NT = 31)

With S > 0 the floor is on (``_relief_floor = True``). Writes
OUT_DIR/E_s<S>_b<B_R>_K<K>_n<NCELLS>.npz:
  z_t, z_f, b, h   at the end of each 5-yr step (12 x nodes)
  t_up             for each stripped cell (in order of node), the time [yr] at the
                   end of the first part after which its bank height exceeds 10 S
                   (S = 0: 0.5 m); nan where it never does
  t_birth          S = 0 only: the time [yr] at the end of the part in which its
                   channel was formed (nan: never)
  parts, failed    parts accepted, and Newton solves that did not converge
  births, erased   the solver's counts (zero with the floor on)
  wall             wall time [s]
and prints one line.
"""
import functools
import os
import sys
import time
import warnings

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..")
sys.path.insert(0, os.path.join(ROOT, "src"))
sys.path.insert(0, os.path.join(ROOT, "tests"))

import numpy as np                                             # noqa: E402

from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as ECS  # noqa: E402
import test_dynamic_confluence as T                            # noqa: E402

YR = 3.15576e7
STEPS = 12


def main():
    out = sys.argv[1]
    s_r = float(sys.argv[2])
    b_arg = sys.argv[3]
    K = int(sys.argv[4])
    ncells = int(sys.argv[5]) if len(sys.argv) > 5 else T.NT
    os.makedirs(out, exist_ok=True)
    T.EvolvingChannelSolver = functools.partial(ECS, floodplain_relief=s_r)
    stripped = np.arange(2 * T.NT - ncells, 2 * T.NT)
    level = 10.0 * s_r if s_r > 0 else 0.5
    t_up = np.full(ncells, np.nan)
    t_birth = np.full(ncells, np.nan)
    clock = [0.0]
    counts = dict(parts=0, failed=0, births=0, erased=0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = T._twin_tributaries_one_without_a_channel(ncells)
        if s_r > 0:
            s._relief_floor = True
            s._relief_floor_width = None if b_arg == "d" else float(b_arg)
        finish, newton = s._finish_step, s._newton

        def finished():
            finish()
            clock[0] += s.last_substep_lengths[-1]
            H = (s.z_f - s.z_t)[stripped]
            new = np.isnan(t_up) & (H > level)
            t_up[new] = clock[0] / YR
            if s_r == 0:
                born = np.isnan(t_birth) & ~np.asarray(s._closed, bool)[stripped]
                t_birth[born] = clock[0] / YR

        def counted(*a, **k):
            r = newton(*a, **k)
            counts["failed"] += int(not r[4])
            return r

        s._finish_step, s._newton = finished, counted
        t0 = time.perf_counter()
        zt_s, zf_s, b_s, h_s = [], [], [], []
        for _ in range(STEPS):
            for _ in range(K):
                s.evolve(1, 5 * YR / K)
                counts["parts"] += s.last_substeps
                counts["births"] += s.last_births
                counts["erased"] += s.last_erased
            zt_s.append(s.z_t.copy())
            zf_s.append(s.z_f.copy())
            b_s.append(s.b.copy())
            h_s.append(s.h.copy())
        wall = time.perf_counter() - t0
    tag = "E_s%g_b%s_K%d_n%d" % (s_r, b_arg, K, ncells)
    np.savez(os.path.join(out, tag + ".npz"), z_t=np.array(zt_s), z_f=np.array(zf_s),
             b=np.array(b_s), h=np.array(h_s), t_up=t_up, t_birth=t_birth,
             stripped=stripped, wall=wall, **counts)
    H = (s.z_f - s.z_t)[stripped]
    print("%s: %.1f s, %d parts, %d failed, %d births, %d erased; stripped cells at the end: "
          "H %.3g-%.3g m, b %.3g-%.3g m; %d of %d above %g m"
          % (tag, wall, counts["parts"], counts["failed"], counts["births"], counts["erased"],
             H.min(), H.max(), s.b[stripped].min(), s.b[stripped].max(),
             int(np.sum(~np.isnan(t_up))), ncells, level), flush=True)


if __name__ == "__main__":
    main()
