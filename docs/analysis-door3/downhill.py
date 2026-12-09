"""Step 2 (1): rock is cut only where the surface runs downhill.

(i) The Jacobian of the two-field system against central finite differences, on
the Y network as in jacobian_check.py, with the trunk's faces set to slopes inside
the band of the rounded positive part (|S| < eps = 0.01 H / dx = 5e-6), on its
edge, and adverse outside it.

(ii) Ponded alluvium over a rock step: one reach whose rock steps up 5 m at
x = 8 km (a sill), bare on the sill, with H of alluvium upstream of it, so that
the surface rises over the face into the sill. One step of backward Euler, no
uplift, no supply at the head, dt = 3e8 s; the rock change at the node above the sill, with the downhill-only rule
and with incision linear in S (StreamPower's, the rule before)."""
import warnings

import numpy as np

import fluvtree.solvers.finite_volume as fv
from fluvtree.processes import build_network
from fluvtree.solvers import FiniteVolumeSolver
from common import SAND, YR, y_network, set_rock

H = 0.5

# (i) ------------------------------------------------------------------------
rng = np.random.default_rng(1)
rn = y_network(Q_s_0=0.01)
z = [np.asarray(rn.get_segment_field(s, "z"), float).copy() for s in rn.segment_ids]
eps = 0.01 * H / 1e3
trunk_S = [2e-6, -3e-6, 0.0, 1e-3, -1e-3, 5e-6, -4.9e-6]  # faces 0..6 of the trunk
zt = z[2]
for k in range(len(trunk_S) - 1, -1, -1):
    zt[k] = zt[k + 1] + trunk_S[k] * 1e3
rn.set_segment_field(rn.segment_ids[2], "z", zt.copy())
set_rock(rn, [zi - rng.uniform(0.0, 3 * H, zi.size) for zi in z])
s = FiniteVolumeSolver(rn, SAND, floor_scale=H, rock_K=1e-8, rock_m=0.5)
s._take_reach()
s._rock_K = s._per_node(s.rock_K)
n = s._n
U = np.full(n, 1e-3 / YR)
src = lambda y: np.concatenate([np.zeros(n), U])
y = np.concatenate([np.concatenate(z), s._read_rock()])
S_node = s._slopes(y[:n])[0][s._face_below]
print("trunk slopes S / eps:", " ".join("%.2f" % v for v in S_node[12:] / eps))
a, dt = 1.5, 1e9
Vhist = 1.01 * s._conserved(y)
J = s._jacobian(y, a, dt)[0].toarray()
Jfd = np.empty_like(J)
step = 1e-6                     # 1e-9 in slope over 1 km, well inside the band
for k in range(2 * n):
    e = np.zeros(2 * n); e[k] = step
    Jfd[:, k] = (s._residual(y + e, a, Vhist, dt, src)
                 - s._residual(y - e, a, Vhist, dt, src)) / (2 * step)
for name, r, c in (("rock row, by z      ", slice(n, 2 * n), slice(0, n)),
                   ("rock row, by z_r    ", slice(n, 2 * n), slice(n, 2 * n))):
    d = np.max(np.abs(J[r, c] - Jfd[r, c])) / np.max(np.abs(Jfd[r, c]))
    print("%s  max|J - J_fd| / max|J_fd| = %.2e" % (name, d))
band = n + 12 + np.array([0, 1, 2])             # rock rows of trunk nodes in the band
d = np.max(np.abs(J[band] - Jfd[band])) / np.max(np.abs(Jfd[band]))
print("rock rows of the three trunk nodes inside the band: max|J - J_fd| / max|J_fd|"
      " = %.2e" % d)
D = np.abs(J[n:, :n] - Jfd[n:, :n])
i, j = np.unravel_index(D.argmax(), D.shape)
print("  largest rock-by-z difference at rock row %d (S / eps = %.2f), column %d: "
      "J %.6e, J_fd %.6e" % (i, S_node[i] / eps, j, J[n + i, j], Jfd[n + i, j]))
lack = (np.abs(Jfd) > 1e-9 * np.abs(Jfd).max()) & (J == 0)
print("entries of J_fd above 1e-9 of the largest |J_fd| that J lacks:",
      int(lack.sum()), "at (row, column)", [tuple(map(int, rc)) for rc in np.argwhere(lack)],
      "; S / eps of those rows' faces:", [round(float(S_node[r % n] / eps), 2)
                                         for r, _ in np.argwhere(lack)])

# (ii) -----------------------------------------------------------------------
dx, nx = 1e3, 12
x = dx * np.arange(nx)
x_bl = dx * nx
sill = x >= 8e3
z_r0 = 1e-3 * (x_bl - x) + np.where(sill, 5.0, 0.0)
z0 = z_r0 + np.where(sill, 0.0, H)
DT = 3e8


def one_step(linear):
    rn = build_network([[]], [[]], [x], [z0.copy()], [np.full(nx, 300.0)],
                       [np.full(nx, 400.0)], x_bl=x_bl, z_bl=0.0, Q_s_0=0.0)
    rn.set_segment_field(0, "z_floor", z_r0.copy())
    s = FiniteVolumeSolver(rn, SAND, floor_scale=H, rock_K=1e-8, rock_m=0.5)
    keep = fv._positive_part
    if linear:
        fv._positive_part = lambda S, eps: (S, np.ones_like(S))
    try:
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            s.evolve(nt=1, dt=DT, tol=1e-10, step_control=False)
    finally:
        fv._positive_part = keep
    return (np.asarray(rn.get_segment_field(0, "z_floor")) - z_r0,
            np.asarray(rn.get_segment_field(0, "z")), s.last_iterations, len(w))


print("surface slope into the sill at the start (node 7): %.3e"
      % ((z0[7] - z0[8]) / dx))
for linear in (False, True):
    dzr, z1, iters, warned = one_step(linear)
    print("%-22s rock change, node 7: %+.4e m; largest rise anywhere %+.4e m; "
          "surface slope into the sill after %.3e; Newton iterations %d, warnings %d"
          % ("incision linear in S:" if linear else "downhill only:", dzr[7],
             dzr.max(), (z1[7] - z1[8]) / dx, iters, warned))
