"""The Jacobian of the two-field system (bed z, rock z_r) against central finite
differences of the residual, on the Y network with alluvium from 0 to about 3 H,
column by column. Reported per block: the largest |J - J_fd| over the largest |J_fd|
of that block."""
import numpy as np

from fluvtree.solvers import FiniteVolumeSolver
from common import SAND, YR, y_network, set_rock

H = 0.5
rng = np.random.default_rng(1)
rn = y_network(Q_s_0=0.01)
z = [np.asarray(rn.get_segment_field(s, "z"), float) for s in rn.segment_ids]
set_rock(rn, [zi - rng.uniform(0.0, 3 * H, zi.size) for zi in z])
s = FiniteVolumeSolver(rn, SAND, floor_scale=H, rock_K=1e-8, rock_m=0.5)
s._take_reach()
s._rock_K = s._per_node(s.rock_K)
n = s._n
U = np.full(n, 1e-3 / YR)
src = lambda y: np.concatenate([np.zeros(n), U])
y = np.concatenate([np.concatenate(z), s._read_rock()])
a, dt = 1.5, 1e9
Vhist = 1.01 * s._conserved(y)
J = s._jacobian(y, a, dt)[0].toarray()
Jfd = np.empty_like(J)
for k in range(2 * n):
    e = np.zeros(2 * n); e[k] = 1e-4
    Jfd[:, k] = (s._residual(y + e, a, Vhist, dt, src)
                 - s._residual(y - e, a, Vhist, dt, src)) / 2e-4
for name, r, c in (("alluvium row, by z  ", slice(0, n), slice(0, n)),
                   ("alluvium row, by z_r", slice(0, n), slice(n, 2 * n)),
                   ("rock row, by z      ", slice(n, 2 * n), slice(0, n)),
                   ("rock row, by z_r    ", slice(n, 2 * n), slice(n, 2 * n))):
    d = np.max(np.abs(J[r, c] - Jfd[r, c])) / np.max(np.abs(Jfd[r, c]))
    print("%s  max|J - J_fd| / max|J_fd| = %.2e" % (name, d))
print("entries of J_fd above 1e-9 of the largest |J_fd| that J lacks:",
      int(np.sum((np.abs(Jfd) > 1e-9 * np.abs(Jfd).max()) & (J == 0))))
