"""(b) Thick cover: h >> H everywhere. The coupled solve against the one-field
FiniteVolumeSolver (no z_floor) on the Y network with a sand supply, 12 steps of
3e9 s (BDF2 after the first), rock erodible (K = 1e-9). With h = 1000 m the cover
is 1 and the exposure 0 in floating point, so the two should agree to round-off;
with h = 20 H and 10 H the bed degrades towards the rock in places, and the two
part by as much as the cover there departs from 1."""
import numpy as np

from fluvtree.solvers import FiniteVolumeSolver
from common import SAND, y_network, set_rock, get

H = 0.5


def run(h=None):
    rn = y_network(Q_s_0=0.05)
    z0 = np.concatenate(get(rn, "z"))
    if h is None:
        s = FiniteVolumeSolver(rn, SAND)
    else:
        set_rock(rn, [zi - h for zi in get(rn, "z")])
        s = FiniteVolumeSolver(rn, SAND, floor_scale=H, rock_K=1e-9, rock_m=0.5)
    for _ in range(4):
        s.evolve(nt=3, dt=3e9, tol=1e-10)
    z = np.concatenate(get(rn, "z"))
    return z, z - z0, rn


z1, dz1, _ = run()
print("one-field run: largest bed change %.4f m" % np.max(np.abs(dz1)))
for h in (1000.0, 20 * H, 10 * H):
    z2, _, rn = run(h)
    zr = np.concatenate(get(rn, "z_floor"))
    print("h0 = %7.1f m (%6.0f H): max|z - z_one_field| = %.3e m, rock lowered "
          "by at most %.3e m, thinnest alluvium at the end %.3f m"
          % (h, h / H, np.max(np.abs(z2 - z1)), np.max(np.abs(zr - (z1 - dz1 - h))),
             np.min(z2 - zr)))
