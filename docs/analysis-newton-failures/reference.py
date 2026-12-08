"""
A reference by step length for cases C, D and E (docs/analysis-newton-failures):
which end state is right, the solver's own or the one with a solve abandoned
after a stall (proposal 1, "stall5")?

    python docs/analysis-newton-failures/reference.py OUT_DIR CASE K [--stall]

Each step of the case is taken as K equal steps (``evolve(1, dt / K)`` K
times), so that every part is at most dt / K long; the march inside each still
halves after a failed solve and doubles after one that converged, up to dt / K.
K = 1 is the case as it was run in NOTES.md section 4. ``--stall`` runs it with
the logged copy of ``_newton`` (newtonlog.py, identical to the solver's at HEAD
apart from its records) and the stall rule NL_STALL = 5; without it, the
solver's own ``_newton``.

Writes OUT_DIR/CASE_K<K>[_stall].npz (z_t, z_f, b, h at the end, and the
number of parts and of failed solves) at the end of the run, and prints the
wall time.

Cases (as in newtonlog.py and docs/analysis-width-speed/bench.py):
  C  the light Beaver Y, two flows, modal depth weight, fitted weight 10/3,
     three steps of 1 yr
  D  the valley of test_discharge_each_step, three steps of 50 yr, discharge
     doubled, two steps of 0.5 yr
  E  the twin tributaries, one stripped of its channel, 12 steps of 5 yr
"""
import os
import sys
import time
import warnings

STALL = "--stall" in sys.argv
os.environ["NL_STALL"] = "5" if STALL else "0"
os.environ["NL_SNAP"] = "0"                      # no snapshots of failed solves
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import newtonlog as NL                           # noqa: E402  (sets the paths)
import numpy as np                               # noqa: E402

YR = NL.YR


class Counter:
    """Parts and failed solves, from the solver's own records."""
    def __init__(self):
        self.parts = 0

    def add(self, s):
        self.parts += s.last_substeps


def _steps(s, n, dt, K, count):
    for _ in range(n):
        for _ in range(K):
            s.evolve(1, dt / K)
            count.add(s)


def case_C(K, count):
    import test_two_flow as T
    net, s = T._beaver_y("two")
    s.depth_weight, s._friction_fit = "modal", 10.0 / 3.0
    _steps(s, 3, 3.15576e7, K, count)
    return s


def case_D(K, count):
    import test_discharge_each_step as T
    net = T._valley(2.0)
    s = T._channel(net)
    _steps(s, 3, 50 * YR, K, count)
    T._double(net)
    _steps(s, 2, 0.5 * YR, K, count)
    return s


def case_E(K, count):
    import test_dynamic_confluence as T
    s = T._twin_tributaries_one_without_a_channel(T.NT)
    _steps(s, NL.E_STEPS, 5 * YR, K, count)
    return s


def main():
    out, name, K = sys.argv[1], sys.argv[2], int(sys.argv[3])
    os.makedirs(out, exist_ok=True)
    if STALL:
        NL.ECS._newton = NL.logging_newton
    count = Counter()
    t0 = time.perf_counter()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = dict(C=case_C, D=case_D, E=case_E)[name](K, count)
    wall = time.perf_counter() - t0
    failed = sum(not r["ok"] for r in NL.LOG) if STALL else -1
    tag = "%s_K%d%s" % (name, K, "_stall" if STALL else "")
    np.savez(os.path.join(out, tag + ".npz"), z_t=s.z_t, z_f=s.z_f, b=s.b, h=s.h,
             parts=count.parts, failed=failed, wall=wall)
    print("%s: %.1f s, %d parts" % (tag, wall, count.parts), flush=True)


if __name__ == "__main__":
    main()
