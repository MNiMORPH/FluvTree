"""The three-cell face with its slope taken on the logarithms of the loads
(_face_log; floor _face_log_floor 1e-12 m^3/s), under the standard step, sand
river (supply x 2, Xi 0.1, banks 0.07 yr).
(1) Jacobian against central differences on an uneven state, step 0.25 yr:
    largest difference in any block, as a fraction of the block's largest entry.
(2) Condition number of the Jacobian at the starting state, by step length;
    the linear three-cell face beside it.
Run: PYTHONPATH=../../src:../../tests python logface_check.py"""
import warnings
import numpy as np
import test_three_cell_face as T
from test_three_cell_face import _sand, _uneven, _system, YR
import os; RULE = os.environ.get("RULE", "upwind2")   # "law": the transport law applied at the face
warnings.simplefilter("ignore"); print(__doc__); print("face rule of the first columns:", RULE)
for kappa in (-1.0, 0.0):
    s = _sand(_energy_form="step", _face_rule=RULE, _face_kappa=kappa, _face_log=True, _face_ratio=os.environ.get("RATIO", "power"))
    _uneven(s); n, dt = s._n, 0.25 * YR
    _, J = _system(s, dt); old = (s.z_t.copy(), s.z_f.copy(), s.b.copy())
    u0 = np.concatenate([s.z_t, s.z_f, s.h])
    F = lambda u: s._reduced(u[:n].copy(), u[n:2 * n].copy(), u[2 * n:].copy(), s.b.copy(), old, dt, False)[0]
    D = np.zeros_like(J)
    for k in range(3 * n):
        e = 1e-6 * (abs(u0[k]) if k >= 2 * n else 1.0); up, um = u0.copy(), u0.copy(); up[k] += e; um[k] -= e
        D[:, k] = (F(up) - F(um)) / (2.0 * e)
    worst = max(np.max(np.abs(J[r * n:(r + 1) * n, c * n:(c + 1) * n] - D[r * n:(r + 1) * n, c * n:(c + 1) * n]))
                / np.max(np.abs(J[r * n:(r + 1) * n, c * n:(c + 1) * n]))
                for r in range(3) for c in range(3) if np.max(np.abs(J[r * n:(r + 1) * n, c * n:(c + 1) * n])) > 0)
    print("(1) kappa %g: Jacobian against differences, worst block %.1e" % (kappa, worst))
print("\n(2) step [yr] | log k -1   log k 0    linear k -1  linear k 0")
for dt in (0.01, 0.1, 0.25, 1.0, 5.0, 100.0):
    c = [np.linalg.cond(_system(_sand(_energy_form="step", _face_rule=RULE if lg else "upwind2", _face_kappa=k, _face_log=lg, _face_ratio=os.environ.get("RATIO", "power")), dt * YR)[1])
         for lg in (True, False) for k in (-1.0, 0.0)]
    print("    %-9g | " % dt + "   ".join("%.2e" % v for v in c), flush=True)
