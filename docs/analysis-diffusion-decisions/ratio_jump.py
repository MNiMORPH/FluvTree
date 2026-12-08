"""Item 2: a step-ratio jump in DiffusionSolver.evolve. A sand reach with no supply
eroding from twice its equilibrium slope to base level (z_bl = 0): the exact solution
never goes below base level. Steps of dt0, then one step of w * dt0. Prints the lowest
bed after the jump with the solver as it is, with the history dropped before the jump
(the restart, emulated from outside), and from a reference of 400 Euler steps over the
jump. Usage: python ratio_jump.py <src dir> [mode]"""
import sys, warnings
sys.path.insert(0, sys.argv[1]); warnings.simplefilter("ignore")
import numpy as np
from fluvtree.processes import build_network
from fluvtree.solvers.diffusion import DiffusionSolver
from fluvtree.closures.sand import SandClosure
mode = None if len(sys.argv) < 3 or sys.argv[2] == "none" else sys.argv[2]
C = SandClosure(D=5e-4, n=0.035, tau_crit_bank=6.0)
YR = 3.15576e7
X = np.arange(0.0, 50e3 + 1, 1e3); XBL = X[-1] + 1e3

def make():
    rn = build_network([[]], [[]], x=[X.copy()], z=[4e-4 * (XBL - X)], Q=[np.full(X.size, 1000.0)],
                       B=[np.full(X.size, 2000.0)], S0=2e-4, x_bl=XBL, z_bl=0.0, Q_s_0=0.0)
    return rn, DiffusionSolver(rn, C, width_mode=mode)

dt0 = 20 * YR
for w in (2.0, 2.4, 2.5, 5.0, 20.0, 100.0):
    out = []
    for how in ("as is", "restart", "reference"):
        rn, sv = make()
        for _ in range(5):
            sv.evolve(nt=1, dt=dt0, tol=1e-9, max_iter=500)
        if how == "restart":
            sv._zold2, sv._dt_prev = None, None
        if how == "reference":
            sv.evolve(nt=400, dt=w * dt0 / 400, tol=1e-9, max_iter=500)
        else:
            sv.evolve(nt=1, dt=w * dt0, tol=1e-9, max_iter=500)
        z = rn.get_segment_field(0, "z")
        out.append((z.min(), z[-1], z[0]))
    print("w %6.1f  min z: as is %+.4e  restart %+.4e  reference %+.4e | head z: %.4f %.4f %.4f"
          % (w, out[0][0], out[1][0], out[2][0], out[0][2], out[1][2], out[2][2]))
