"""
When channels form and are erased in case E, by step length: does the forming
of a channel depend on the length of the parts (docs/analysis-newton-failures)?

    python docs/analysis-newton-failures/events.py OUT_DIR K

Case E of reference.py (the twin tributaries, one stripped of its channel, 12
steps of 5 yr), each step taken as K equal steps, the solver's own ``_newton``.
At the end of every accepted part (``_finish_step``, which `_march` calls once
per accepted part, after that part's erasures and after the births at its
start) the model time [yr], each cell's state (a channel or none) and how far
each cell with no channel has cut down without a break (``_cut`` [m]) are
recorded.

Writes OUT_DIR/E_events_K<K>.npz: t [yr] (one per accepted part), closed
(parts x nodes, bool), cut (parts x nodes, m), dt_part [yr]; and prints, for
each node, the time of each change of its state ("+" a channel formed, "-"
erased).
"""
import os
import sys
import time
import warnings

os.environ["NL_STALL"] = "0"
os.environ["NL_SNAP"] = "0"
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import newtonlog as NL                           # noqa: E402  (sets the paths)
import numpy as np                               # noqa: E402

YR = NL.YR
REC = dict(t=[], closed=[], cut=[], dt_part=[])
_clock = [0.0]
_orig_finish = NL.ECS._finish_step


def _recording_finish(self):
    step = self.last_substep_lengths[-1]
    _clock[0] += step
    REC["t"].append(_clock[0] / YR)
    REC["dt_part"].append(step / YR)
    REC["closed"].append(np.asarray(self._closed, bool).copy())
    REC["cut"].append(np.asarray(self._cut, float).copy())
    return _orig_finish(self)


def main():
    out, K = sys.argv[1], int(sys.argv[2])
    os.makedirs(out, exist_ok=True)
    NL.ECS._finish_step = _recording_finish
    import test_dynamic_confluence as T
    t0 = time.perf_counter()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = T._twin_tributaries_one_without_a_channel(T.NT)
        closed0 = np.asarray(s._closed if s._closed is not None
                             else (s.z_f - s.z_t) <= 0.0, bool).copy()
        for _ in range(NL.E_STEPS):
            for _ in range(K):
                s.evolve(1, 5 * YR / K)
    wall = time.perf_counter() - t0
    t = np.array(REC["t"])
    closed = np.array(REC["closed"])
    np.savez(os.path.join(out, "E_events_K%d.npz" % K), t=t, closed=closed,
             cut=np.array(REC["cut"]), dt_part=np.array(REC["dt_part"]),
             closed0=closed0, z_t=s.z_t, z_f=s.z_f, wall=wall)
    print("E events K%d: %.1f s, %d accepted parts; cells without a channel at the start: %d"
          % (K, wall, t.size, int(closed0.sum())))
    prev = closed0
    for k in range(t.size):
        born = np.flatnonzero(prev & ~closed[k])
        gone = np.flatnonzero(~prev & closed[k])
        for j in born:
            print("  t %8.4f yr  + node %d" % (t[k], j))
        for j in gone:
            print("  t %8.4f yr  - node %d" % (t[k], j))
        prev = closed[k]


if __name__ == "__main__":
    main()
