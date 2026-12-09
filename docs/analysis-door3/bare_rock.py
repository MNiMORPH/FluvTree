"""(a) Bare rock: h = 0 everywhere, no supply. The coupled solve against
StreamPower's n = 1 sweep on the Y network (two heads, a confluence, a trunk).

1. Steady state under uplift: both solvers, and the closed form S = U / (K Q^m).
2. A transient from a uniform slope of 1e-3, over T = 2e11 s:
   - the coupled solve stepped as backward Euler (history dropped before each
     step), against the sweep at the same dt: the same discretization, so the two
     should agree to round-off and Newton's tolerance;
   - the coupled solve with BDF2 (its default), against the sweep at the same dt:
     they differ by the sweep's first-order error, so the difference should halve
     with dt.
"""
import numpy as np

from fluvtree.processes import StreamPower
from fluvtree.solvers import FiniteVolumeSolver
from common import SAND, YR, y_network, set_rock, get

K, M, H = 1e-9, 0.5, 0.5
U = 1e-3 / YR
TOL = 1e-10


def pair(z0):
    """The same bare-rock network for each solver: rock at the surface."""
    sp = y_network(z=z0, Q_s_0=0.0)
    fv = y_network(z=z0, Q_s_0=0.0)
    set_rock(fv, z0)
    return sp, fv


def fv_solver(rn):
    return FiniteVolumeSolver(rn, SAND, floor_scale=H, rock_K=K, rock_m=M)


def flat(Z):
    return np.concatenate(Z)


z_lin = [1e-3 * (14e3 - xi) for xi in get(y_network(Q_s_0=0.0), "x")]

# 1. steady state
sp, fv = pair(z_lin)
StreamPower(sp, K=K, m=M, U=U).step(dt=1e12, nt=800)
s = fv_solver(fv)
iters = []
for _ in range(800):
    s.evolve(nt=1, dt=1e12, tol=TOL, uplift=U, step_control=False)
    iters.append(s.last_iterations)
z_sp, z_fv = flat(get(sp, "z")), flat(get(fv, "z"))
x = get(fv, "x")
S_cf = [U / (K * q ** M) for q in (300.0, 300.0, 600.0)]
S_fv = [-np.diff(zi) / np.diff(xi) for zi, xi in zip(get(fv, "z"), x)]
print("steady state, dt = 1e12 s x 800 (BDF2 for the coupled solve)")
print("  max |z_coupled - z_sweep|           = %.3e m" % np.max(np.abs(z_fv - z_sp)))
print("  max |z_coupled - z_r|               = %.3e m"
      % np.max(np.abs(z_fv - flat(get(fv, "z_floor")))))
print("  max rel. |S - U/(K Q^m)| in reaches = %.3e"
      % max(np.max(np.abs(Si / c - 1)) for Si, c in zip(S_fv, S_cf)))
print("  Newton iterations per step: max %d, last %d" % (max(iters), iters[-1]))

# 2. transient
T = 2e11
print("transient from S = 1e-3, T = %.0e s" % T)
ref, _ = pair(z_lin)                             # reference: the sweep, T / 5120
StreamPower(ref, K=K, m=M, U=U).step(dt=T / 5120, nt=5120)
z_ref = flat(get(ref, "z"))
for nt in (10, 20, 40):
    dt = T / nt
    sp, fv = pair(z_lin)
    StreamPower(sp, K=K, m=M, U=U).step(dt=dt, nt=nt)
    s = fv_solver(fv)
    for _ in range(nt):
        s._zold2 = None                          # backward Euler: drop the history
        s.evolve(nt=1, dt=dt, tol=TOL, uplift=U, step_control=False)
    be = np.max(np.abs(flat(get(fv, "z")) - flat(get(sp, "z"))))
    sp, fv = pair(z_lin)
    StreamPower(sp, K=K, m=M, U=U).step(dt=dt, nt=nt)
    s = fv_solver(fv)
    s.evolve(nt=nt, dt=dt, tol=TOL, uplift=U, step_control=False)
    bd = np.max(np.abs(flat(get(fv, "z")) - flat(get(sp, "z"))))
    print("  dt = %.1e s: max|z - z_sweep|  backward Euler %.3e m,  BDF2 %.3e m;"
          "  max|z - z_ref|  sweep %.3e m,  BDF2 %.3e m"
          % (dt, be, bd, np.max(np.abs(flat(get(sp, "z")) - z_ref)),
             np.max(np.abs(flat(get(fv, "z")) - z_ref))))
print("  largest change of z over T (reference): %.3f m"
      % np.max(np.abs(z_ref - flat(z_lin))))
