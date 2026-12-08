"""
Trial (AW, 2026-12-08): soften the forming of a channel by small-scale
topography. Case E's stripped cells start with a small channel of bank height
H_r in place of none, so that a channel grows from it in the solve instead of
being put in whole between parts. No change to src/.

    python docs/analysis-newton-failures/seed_trial.py OUT_DIR H_R RELIEF K

H_R     bank height of the seeded channel [m] (0: none, the cells stripped as in
        case E)
RELIEF  ``floodplain_relief`` of the solver [m] (0: off); the twin tributaries'
        start is computed with it
K       each 5-yr step of case E taken as K equal steps

The seeded channel is cut as a channel forms in ``_march``: bed material kept
(the floodplain raised by H_r b / B, the thalweg H_r below it), the water
surface kept. Its width is the twin channel's ratio of width to bank height
times H_r (b = 244 H_r here: 1201.5 m over 4.928 m), my choice for the trial.
The solver's own rules for channels stay: a seeded channel that fills below 0.1
mm (or narrows to twice its bank height) is erased, and a cell with none forms
one by the nucleus.

Writes OUT_DIR/seed_H<H_R>_R<RELIEF>_K<K>.npz: z_t, z_f, b, h at the end of each
5-yr step (12 x nodes), births and erasures in all, parts, wall time [s].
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
ASPECT = 1201.5 / 4.928          # the twin channel's width over its bank height


def main():
    out = sys.argv[1]
    H_r, relief, K = float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
    os.makedirs(out, exist_ok=True)
    T.EvolvingChannelSolver = functools.partial(ECS, floodplain_relief=relief)
    t0 = time.perf_counter()
    births = erased = parts = 0
    zt_s, zf_s, b_s, h_s = [], [], [], []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = T._twin_tributaries_one_without_a_channel(T.NT)
        if H_r > 0:
            seed = s._closed.copy()
            B = s._Bn
            b = np.minimum(ASPECT * H_r, 0.5 * B)
            surface = s.z_t + s.h
            zf = s.z_f + H_r * b / B
            zt = zf - H_r
            s.z_t = np.where(seed, zt, s.z_t)
            s.z_f = np.where(seed, zf, s.z_f)
            s.b = np.where(seed, b, s.b)
            s.h = np.where(seed, surface - zt, s.h)
            s._closed = np.zeros(s._n, bool)
        for _ in range(STEPS):
            for _ in range(K):
                s.evolve(1, 5 * YR / K)
                births += s.last_births
                erased += s.last_erased
                parts += s.last_substeps
            zt_s.append(s.z_t.copy())
            zf_s.append(s.z_f.copy())
            b_s.append(s.b.copy())
            h_s.append(s.h.copy())
    wall = time.perf_counter() - t0
    tag = "seed_H%g_R%g_K%d" % (H_r, relief, K)
    np.savez(os.path.join(out, tag + ".npz"), z_t=np.array(zt_s), z_f=np.array(zf_s),
             b=np.array(b_s), h=np.array(h_s), births=births, erased=erased,
             parts=parts, wall=wall, closed=np.asarray(s._closed, bool))
    print("%s: %.1f s, %d parts, %d births, %d erased, %d cells without a channel at the end"
          % (tag, wall, parts, births, erased, int(np.sum(s._closed))), flush=True)


if __name__ == "__main__":
    main()
