"""(c) One reach, alluvial upstream (h = 3 m = 6 H) and bare rock downstream
(h = 0), fed at its head at the capacity of the head slope, with a small sediment
source over the reach, erodible rock and uplift. BDF2 at constant dt (the first
step backward Euler), Newton tol 1e-10 m.

Sediment conservation per step, as the step itself defines it:
    a A^{n+1} - b A^n + c A^{n-1}  =  dt (in - out + source)  at the new state,
with A the alluvium stored in the reach, sum L_cell (V(z) - V(z_r)) [m^3], in the
head supply, out the covered flux through the outlet face, and source the sediment
source over the reach. Reported: the largest |imbalance| / (dt in) over the run."""
import warnings

import numpy as np

from fluvtree.processes import build_network
from fluvtree.solvers import FiniteVolumeSolver
from common import SAND, YR, get, set_rock

H, K, M = 0.5, 1e-9, 0.5
U = 0.5e-3 / YR
SRC = 1e-3 / YR                     # sediment source [m/s of bed], every node
dx, nx = 1e3, 20
x = dx * np.arange(nx)
x_bl = dx * nx
z0 = 1e-3 * (x_bl - x)
rn = build_network([[]], [[]], [x], [z0.copy()], [np.full(nx, 300.0)],
                   [np.full(nx, 400.0)], x_bl=x_bl, z_bl=0.0, S0=1e-3)
h0 = np.where(x < x_bl / 2, 3.0, 0.0)
set_rock(rn, [z0 - h0])
s = FiniteVolumeSolver(rn, SAND, floor_scale=H, rock_K=K, rock_m=M)


def alluvium():
    z = np.concatenate(get(rn, "z"))
    return float(np.sum(s._stored_volume(z)
                        - s._stored_volume(np.concatenate(get(rn, "z_floor")))))


dt, nt = 3e9, 60
A = [alluvium()]
worst, iters, warned = 0.0, [], 0
for k in range(nt):
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        s.evolve(nt=1, dt=dt, tol=1e-10, source_rate=SRC, uplift=U,
                 step_control=False)
        warned += sum(issubclass(wi.category, RuntimeWarning) for wi in w)
    iters.append(s.last_iterations)
    A.append(alluvium())
    a, b, c = (1.0, 1.0, 0.0) if k == 0 else (1.5, 2.0, 0.5)
    lhs = a * A[-1] - b * A[-2] + (c * A[-3] if c else 0.0)
    q_in, q_out = s.boundary_fluxes()
    source = SRC * float(np.sum(s._Lcell * s.geometry.storage_jacobian(
        np.concatenate(get(rn, "z")))))
    imb = lhs - dt * (q_in - q_out + source)
    worst = max(worst, abs(imb) / (dt * q_in))
z = np.concatenate(get(rn, "z"))
zr = np.concatenate(get(rn, "z_floor"))
h = z - zr
print("supply %.4e m3/s, sediment source %.4e m3/s, outflow at the end %.4e m3/s"
      % (q_in, source, q_out))
print("Newton iterations per step: max %d, mean %.2f; non-convergence warnings: %d"
      % (max(iters), np.mean(iters), warned))
print("largest |a A1 - b A0 + c A-1 - dt (in - out + src)| / (dt in) = %.3e" % worst)
print("alluvium stored: start %.4e m3, end %.4e m3" % (A[0], A[-1]))
print("h at the end [m], head to outlet:")
print("  " + " ".join("%.3f" % v for v in h))
print("min h %.3e m; rock incised at most %.4f m net of uplift (uplift alone %.4f m)"
      % (h.min(), np.max((z0 - h0) + U * nt * dt - zr), U * nt * dt))
