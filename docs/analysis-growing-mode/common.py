"""Shared setup: case E with the relief floor exactly as docs/analysis-relief-floor/trial.py
builds it (s = 0.05 m, b_r = 20 s), and the one-part map used for the linearization."""
import functools
import os
import sys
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
S_R = 0.05
warnings.simplefilter("ignore")


def case_e():
    T.EvolvingChannelSolver = functools.partial(ECS, floodplain_relief=S_R)
    s = T._twin_tributaries_one_without_a_channel(T.NT)
    s._relief_floor = True
    s._relief_floor_width = None
    return s


def state(s):
    return dict(z_t=s.z_t.copy(), z_f=s.z_f.copy(), b=s.b.copy(), h=s.h.copy())


def put(s, st):
    s.z_t, s.z_f, s.b, s.h = (st[k].copy() for k in ("z_t", "z_f", "b", "h"))


def part(s, st, dt, tol=1e-12):
    """One part of length dt [s] from state st by the solver's own Newton solve
    (_newton), with every cell held as having a channel (the floor's rule); the
    lift to the floor is NOT applied (states used here have H > s). Returns
    (z_t, z_f, b, h, ok)."""
    put(s, st)
    s._closed = np.zeros(s._n, bool)
    s._closed_fixed = s._closed.copy()
    zt, zf, h, b, ok, norm = s._newton(dt, tol, 60)
    return zt, zf, b, h, ok, norm
