"""Stage 3, step 0, continued: is the Jacobian right where the iteration crawls?

The sand head-channel run of check_head_cell.py at steps of 0.1 yr, taken to
1.3 yr; then five Newton iterations into the step that does not converge. At that
iterate the Jacobian of the reduced system (as the solver builds it) is compared,
column by column, with differences of the reduced residual itself (width re-solved
each time; step 1e-7 m in elevations and 1e-7 h in depths, taken upwards and
downwards). Printed: for each block of equations and unknowns, the largest
difference as a fraction of the largest entry of that block, with its row and
column nodes; then the worst columns.
"""
import sys
import numpy as np
from scipy.sparse.linalg import spsolve
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

r = RIVERS["sand"]
s = EvolvingChannelSolver(net(r, 2.0), r["c"], Xi=1.0, k_w=k_w_for_widening_time(r, 1e-6))
n, dt = s._n, 0.1 * YR
for _ in range(13):
    zt, zf, h, b, ok, norm = s._newton(dt, 1e-6, 50); assert ok
    s.z_t, s.z_f, s.h, s.b = zt, zf, h, b; s._finish_step()
old = (s.z_t, s.z_f, s.b)
x = [s.z_t.copy(), s.z_f.copy(), s.h.copy()]
res, b, J = s._reduced(*x, s.b.copy(), old, dt, True)
for _ in range(5):
    step = spsolve(J, -res)
    x = [x[i] + step[i * n:(i + 1) * n] for i in range(3)]
    res, b, J = s._reduced(*x, b, old, dt, True)
print("residual at the iterate examined:", ["%.2e" % np.abs(res[i * n:(i + 1) * n]).max() for i in range(3)])
J = J.toarray()
names_r, names_c = ("R_t", "R_f", "G"), ("z_t", "z_f", "h")
flat = np.concatenate(x)
for sign in (+1, -1):
    Jn = np.zeros_like(J)
    for k in range(3 * n):
        e = sign * 1e-7 * (1.0 if k < 2 * n else flat[k])
        y = flat.copy(); y[k] += e
        r2 = s._reduced(y[:n], y[n:2 * n], y[2 * n:], b, old, dt, False)[0]
        Jn[:, k] = (r2 - res) / e
    print(f"\ndifferences taken {'upwards' if sign > 0 else 'downwards'}:")
    for bi in range(3):
        for bj in range(3):
            A, N = J[bi * n:(bi + 1) * n, bj * n:(bj + 1) * n], Jn[bi * n:(bi + 1) * n, bj * n:(bj + 1) * n]
            d = np.abs(A - N); i, j = np.unravel_index(d.argmax(), d.shape)
            print(f"  d {names_r[bi]} / d {names_c[bj]}: largest entry {np.abs(N).max():.3e}; largest mismatch {d.max():.3e} "
                  f"({d.max() / np.abs(N).max():.1e} of it) at row node {i}, column node {j}: solver {A[i, j]:+.4e}, differenced {N[i, j]:+.4e}")
H = x[1] - x[0]
print("\nstate of the first four cells at this iterate: " + "; ".join(f"node {i}: H {H[i]:.4f} h {x[2][i]:.4f} b {b[i]:.0f}" for i in range(4)))
