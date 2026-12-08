"""Linearize the semi-discrete rate A = (D - I)/dt (dt = 1e-3 yr) of the solver's own
one-part map (Newton solve, tol 1e-12), as docs/analysis-growing-mode/lin.py does, for
several setups. Prints the count of Re lambda > 0, the leading eigenvalues, and where the
leading eigenvector sits.

    python jm.py CASE

CASE:
  E0_on        case E at t = 0, relief floor on (s = 0.05 m), every cell held open except
               the stripped ones held as the solver marks them (part(): open everywhere,
               as in lin.py; stripped cells have H ~ 0 there, so see E0_on_intact too)
  E0_on_intact case E's network, relief on, nothing stripped (twin tributaries), t = 0
  E0_off_intact the same, relief floor off (today's default code)
  E0_off       case E at t = 0, relief off, stripped cells kept closed (solver's mask)
  single_on / single_off  one reach: tributary 0's grid, Q 6000, valley 10 km, S 1.5e-4,
               head at its initial channel's load, normal flow at base level 2 km below
               its last node
  K256_4       the state of the growing-mode analysis (check: should give 6.12 +- 14.4i)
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
from fluvtree.processes import build_network                   # noqa: E402
import test_dynamic_confluence as T                            # noqa: E402

YR = 3.15576e7
S_R = 0.05
warnings.simplefilter("ignore")


def solver_E(relief, ncells, **kw):
    T.EvolvingChannelSolver = functools.partial(ECS, floodplain_relief=relief, **kw)
    s = T._twin_tributaries_one_without_a_channel(ncells)
    if relief > 0:
        s._relief_floor = True
        s._relief_floor_width = None
    return s


def solver_single(relief, x_gap=2e3, dx=2e3, years=0.07, Xi=0.1, **kw):
    S = T.S
    XT = np.arange(0.0, 60e3 + 1.0, dx)
    x_bl = XT[-1] + x_gap
    z = S * (x_bl - XT)

    def net(Qs):
        return build_network([[]], [[]], x=[XT.copy()], z=[z.copy()], Q=[np.full(XT.size, 6000.0)],
                             B=[np.full(XT.size, 1e4)], x_bl=x_bl, z_bl=0.0,
                             water_surface_bl="normal", Q_s_0=Qs)
    C = functools.partial(ECS, floodplain_relief=relief, **kw)
    first = C(net(1e-6), T.SAND, Xi=Xi, k_w=T._k_w(years))
    sec = first._section(first.h, first.z_f - first.z_t, first.b)
    s = C(net(float((sec["Qc"] + sec["Qf"])[0])), T.SAND, Xi=Xi, k_w=T._k_w(years))
    if relief > 0:
        s._relief_floor = True
        s._relief_floor_width = None
    return s


def state(s):
    return dict(z_t=s.z_t.copy(), z_f=s.z_f.copy(), b=s.b.copy(), h=s.h.copy())


def make_part(s, closed):
    def part(st, dt, tol=1e-12):
        s.z_t, s.z_f, s.b, s.h = (st[k].copy() for k in ("z_t", "z_f", "b", "h"))
        s._closed = closed.copy()
        s._closed_fixed = closed.copy()
        zt, zf, h, b, ok, norm = s._newton(dt, tol, 60)
        return zt, zf, b, h, ok, norm
    return part


def linearize(s, st, closed, dt_yr=1e-3, label=""):
    n = s._n
    part = make_part(s, closed)
    x0 = np.concatenate([st["z_t"], st["z_f"], st["b"]])
    dt = dt_yr * YR
    y0 = part(st, dt)
    rate = (np.concatenate([y0[0], y0[1], y0[2]]) - x0) / dt_yr
    print("%s: n = %d; rate of the state itself [per yr]: max |dz_t/dt| %.3g m (node %d), "
          "|dz_f/dt| %.3g m, |db/dt| %.3g m" % (
              label, n, np.abs(rate[:n]).max(), int(np.argmax(np.abs(rate[:n]))),
              np.abs(rate[n:2 * n]).max(), np.abs(rate[2 * n:]).max()), flush=True)
    t0 = time.perf_counter()
    D = np.zeros((3 * n, 3 * n))
    worst = 0.0
    for k in range(3 * n):
        d = 1e-6 if k < 2 * n else 1e-6 * max(x0[k], 1.0)
        xp, xm = x0.copy(), x0.copy()
        xp[k] += d
        xm[k] -= d
        outs = []
        for x in (xp, xm):
            y = dict(z_t=x[:n], z_f=x[n:2 * n], b=x[2 * n:], h=st["h"])
            zt, zf, b, h, ok, norm = part(y, dt)
            worst = max(worst, norm)
            outs.append(np.concatenate([zt, zf, b]))
        D[:, k] = (outs[0] - outs[1]) / (2 * d)
    A = (D - np.eye(3 * n)) / dt_yr
    lam, V = np.linalg.eig(A)
    pos = lam.real > 0
    j = np.argsort(-lam.real)
    print("%s: D in %.0f s, worst residual %.2g; %d of %d with Re > 0 (%d > 0.5/yr); largest: %s"
          % (label, time.perf_counter() - t0, worst, pos.sum(), 3 * n, (lam.real > 0.5).sum(),
             ", ".join("%.4g%+.4gi" % (lam[i].real, lam[i].imag) for i in j[:6])), flush=True)
    Att = A[:n, :n]
    lt = np.linalg.eigvals(Att)
    print("%s: thalweg block alone (width, floodplain frozen): %d Re > 0, top %.4g%+.4gi; A_tt diagonal "
          "at node %d: %.4g /yr" % (label, (lt.real > 0).sum(), lt[np.argmax(lt.real)].real,
                                    lt[np.argmax(lt.real)].imag, n // 2, Att[n // 2, n // 2]), flush=True)
    v = V[:, j[0]]
    vb = np.abs(v[2 * n:])
    v = v / v[2 * n + int(np.argmax(vb))]
    top = np.argsort(-vb)[:8]
    print("%s: leading vector: |z_t| %.3g, |z_f| %.3g, |b| %.3g (norms, b scaled to 1 at max); "
          "b largest at nodes %s" % (label, np.linalg.norm(v[:n]), np.linalg.norm(v[n:2 * n]),
                                     np.linalg.norm(v[2 * n:]), sorted(top.tolist())), flush=True)
    H = st["z_f"] - st["z_t"]
    print("%s: H at those nodes %s; b %s" % (label, np.round(H[sorted(top)], 3),
                                             np.round(st["b"][sorted(top)], 1)), flush=True)
    return lam, V, D


if __name__ == "__main__":
    case = sys.argv[1]
    if case == "K256_4":
        P = np.load(os.path.join(HERE, "..", "analysis-growing-mode", "out", "probe_states.npz"))
        s = solver_E(S_R, T.NT)
        st = {f: P["K256_4_%s" % f] for f in ("z_t", "z_f", "b", "h")}
        closed = np.zeros(s._n, bool)
    elif case == "E0_on":
        s = solver_E(S_R, T.NT); st = state(s); closed = np.zeros(s._n, bool)
    elif case == "E0_on_intact":
        s = solver_E(S_R, 0); st = state(s); closed = np.zeros(s._n, bool)
    elif case == "E0_off_intact":
        s = solver_E(0.0, 0); st = state(s); closed = np.zeros(s._n, bool)
    elif case == "E0_off":
        s = solver_E(0.0, T.NT); st = state(s); closed = s._closed.copy()
    elif case == "single_on":
        s = solver_single(S_R); st = state(s); closed = np.zeros(s._n, bool)
    elif case == "single_off":
        s = solver_single(0.0); st = state(s); closed = np.zeros(s._n, bool)
    elif case.startswith("single:"):
        # single:key=value,...  (dx [m], years [widening time], Xi, k_n, relief)
        kw = dict(kv.split("=") for kv in case[7:].split(","))

        def val(v):
            try:
                return float(v)
            except ValueError:
                return v
        kw = {k: val(v) for k, v in kw.items()}
        attrs = {k: kw.pop(k) for k in list(kw) if k.startswith("_")}   # private switches
        s = solver_single(kw.pop("relief", 0.0), **kw)
        for k, v in attrs.items():
            setattr(s, k, v)
        st = state(s); closed = np.zeros(s._n, bool)
        case = case.replace(":", "_").replace(",", "_").replace("=", "")
    else:
        raise SystemExit("unknown case")
    lam, V, D = linearize(s, st, closed, label=case)
    np.savez(os.path.join(HERE, "out", "jm_%s.npz" % case), lam=lam, D=D,
             **{k: st[k] for k in st})
