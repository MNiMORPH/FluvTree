"""The Jacobian of the coupled bed + depth system (and bed + rock + depth)
against central finite differences of its residual, on small unconfined
reaches with a raised water level at base level (a backwater zone, a few
nodes ponded). Prints the largest relative difference over the entries larger
than 1e-8 of the largest entry, per case.

    PYTHONPATH=src python docs/analysis-backwater-unconfined/jacobian_check.py
"""
import warnings

import numpy as np

from fluvtree.processes import SandBed, GravelBed, build_network

warnings.simplefilter("ignore")
YR = 3.15e7
WHERE = True
SAND = dict(D=0.5e-3, n=0.035, tau_crit_bank=6.0)


def reach(Q, S, n, dx, rock=False):
    x = dx * np.arange(n)
    x_bl = x[-1] + dx
    z = S * (x_bl - x) + 0.3 * S * dx * np.sin(np.arange(n))   # not uniform
    rn = build_network([[]], [[]], [x], [z], [Q * np.ones(n)], [50.0 * np.ones(n)],
                       S0=S, x_bl=x_bl, z_bl=0.0)
    if rock:
        rn.set_segment_field(0, "z_floor", z - np.linspace(0.05, 2.0, n))
    return rn


def check(proc, rock):
    s = proc.solver
    proc.step(1 * YR)                      # a BDF2 history and a solved profile
    z = np.concatenate(s._pull_z())
    h = s.hydraulics.h.copy()
    dt, a = 1 * YR, 1.5                    # a BDF2-like weight
    src = (lambda y: np.zeros(len(y))) if not rock else \
        (lambda y: np.zeros(len(y)))
    n = s._n
    if rock:
        s._read_rock_law()
        s._rock_K = s._per_node(s.rock_K)
        zr = np.asarray(s.network.get_segment_field(0, "z_floor"), float)
        y0 = np.concatenate([z, zr])
        Vhist = 0.9 * s._conserved(y0)
        x0 = np.concatenate([y0, h])

        def system(x, jac):
            return s._coupled_rock_system(x, a, Vhist, dt, src, jac)
    else:
        s._rock_K = None
        Vhist = 0.9 * s._stored_volume(z)
        x0 = np.concatenate([z, h])

        def system(x, jac):
            return s._coupled_system(x[:n], x[n:], a, Vhist, dt, src, jac)
    J = system(x0, True)[2].toarray()
    Jfd = np.zeros_like(J)
    for k in range(len(x0)):
        e = 1e-6 * max(abs(x0[k]), 1.0)
        xp, xm = x0.copy(), x0.copy()
        xp[k] += e
        xm[k] -= e
        Jfd[:, k] = (system(xp, False)[0] - system(xm, False)[0]) / (2 * e)
    big = np.abs(Jfd) > 1e-8 * np.abs(Jfd).max()
    rel = np.abs(J - Jfd)[big] / np.abs(Jfd)[big]
    if WHERE:
        R = np.zeros_like(J); R[big] = rel; i, j = np.unravel_index(R.argmax(), R.shape)
        print("   worst entry row %d col %d: analytic %.6e, FD %.6e, |row max| %.3e" % (i, j, J[i, j], Jfd[i, j], np.abs(Jfd[i]).max()))
    missing = np.abs(J[~big]).max() if (~big).any() else 0.0
    ponded = np.sum(h > 2 * (h[0]))
    return rel.max(), missing, len(x0), ponded


for name, build, rock in (
        ("gravel unconfined", lambda: GravelBed(
            reach(100.0, 0.005, 12, 500.0), D=0.03, valley_confined=False,
            backwater=True, water_level=8.0), False),
        ("sand unconfined", lambda: SandBed(
            reach(12000.0, 1.5e-4, 12, 2e3), valley_confined=False,
            backwater=True, water_level=20.0, **SAND), False),
        ("gravel unconfined + rock", lambda: GravelBed(
            reach(100.0, 0.005, 12, 500.0, rock=True), D=0.03,
            valley_confined=False, backwater=True, water_level=8.0,
            rock_K=1e-9, floor_scale=0.5), True),
        ("sand unconfined + rock", lambda: SandBed(
            reach(12000.0, 1.5e-4, 12, 2e3, rock=True), valley_confined=False,
            backwater=True, water_level=20.0, rock_K=1e-12, floor_scale=1.0,
            **SAND), True)):
    rel, missing, m, ponded = check(build(), rock)
    print("%-26s unknowns %3d, nodes deeper than twice the head's: %2d; largest "
          "relative difference %.3e; largest analytic entry where FD is ~0: %.3e"
          % (name, m, ponded, rel, missing))
