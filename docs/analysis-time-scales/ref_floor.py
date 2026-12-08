"""
Cases C and D of docs/analysis-newton-failures/reference.py with the relief floor
(floodplain_relief S, ``_relief_floor = True``, b_r the default 20 S), each step
taken as K equal steps, as reference.py does.

    python docs/analysis-time-scales/ref_floor.py OUT_DIR CASE K [S]

S defaults to 0.05 m. The case's start is built with the relief (the solver's
initial channel is computed with it), so it is not the floor-off start.
Writes OUT_DIR/CASE_floor_s<S>_K<K>.npz (z_t, z_f, b, h at the end; parts; the
lengths of every part [s]; failed solves) and prints one line.
"""
import functools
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
ROOT = os.path.join(HERE, "..", "..")
sys.path.insert(0, os.path.join(ROOT, "docs", "analysis-newton-failures"))
import newtonlog as NL                           # noqa: E402  (sets the paths)
import numpy as np                               # noqa: E402
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as ECS  # noqa: E402

YR = NL.YR


def build(name, s_r):
    """The case's solver with relief s_r and the floor on."""
    P = functools.partial(ECS, floodplain_relief=s_r)
    if name == "C":
        import test_two_flow as T
        sys.path.insert(0, os.path.join(ROOT, "docs", "analysis-two-flow"))
        import beaver_y
        beaver_y.E = P
        net, s = T._beaver_y("two")
        s.depth_weight, s._friction_fit = "modal", 10.0 / 3.0
    else:
        import test_discharge_each_step as T
        T.EvolvingChannelSolver = P
        net = T._valley(2.0)
        s = T._channel(net)
    s._relief_floor = True
    return T, net, s


def plan(name):
    """(n steps, dt, action before) as reference.py's cases."""
    if name == "C":
        return [(3, 3.15576e7, None)]
    return [(3, 50 * YR, None), (2, 0.5 * YR, "double")]


def main():
    out, name, K = sys.argv[1], sys.argv[2], int(sys.argv[3])
    s_r = float(sys.argv[4]) if len(sys.argv) > 4 else 0.05
    os.makedirs(out, exist_ok=True)
    failed = [0]
    lengths = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        T, net, s = build(name, s_r)
        newton = s._newton

        def counted(*a, **k):
            r = newton(*a, **k)
            failed[0] += int(not r[4])
            return r
        s._newton = counted
        t0 = time.perf_counter()
        parts = 0
        for n, dt, act in plan(name):
            if act == "double":
                T._double(net)
            for _ in range(n):
                for _ in range(K):
                    s.evolve(1, dt / K)
                    parts += s.last_substeps
                    lengths.extend(s.last_substep_lengths)
        wall = time.perf_counter() - t0
    tag = "%s_floor_s%g_K%d" % (name, s_r, K)
    np.savez(os.path.join(out, tag + ".npz"), z_t=s.z_t, z_f=s.z_f, b=s.b, h=s.h,
             parts=parts, failed=failed[0], wall=wall, lengths=np.array(lengths))
    print("%s: %.1f s, %d parts, %d failed, shortest part %.4g yr"
          % (tag, wall, parts, failed[0], min(lengths) / YR), flush=True)


if __name__ == "__main__":
    main()
