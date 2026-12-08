"""The one 0.1-yr step of the light Y (divided channel), solve by solve: the march's every Newton
solve with its part length, whether it converged, its residual, the iterations, the change of the
channel bed at nodes 4-9 over that part, and the depth over the banks at its end. Which part makes
the alternation?
Run: python diag_march_log.py
"""
import warnings
import numpy as np
from reach import YR, oe_amp
import beaver_y as Y
warnings.simplefilter("ignore")
np.set_printoptions(precision=4, suppress=True, linewidth=200)

if __name__ == "__main__":
    print(__doc__)
    for fit in (None, 10.0 / 3.0):
        net, s = Y.build("divided")
        s._friction_fit = fit
        z_start = s.z_t.copy()
        inner = s._newton

        def logged(dt, tol, max_iter, s=s, inner=inner):
            z0 = s.z_t.copy()
            zt, zf, h, b, ok, norm = inner(dt, tol, max_iter)
            print("  part %.5f yr  converged %-5s |res| %.1e (%2d it)  dz_t 4-9 %s  y 4-9 %s" % (
                dt / YR, ok, norm, s.last_iterations, (zt - z0)[4:10], (h - zf + zt)[4:10]))
            return zt, zf, h, b, ok, norm
        s._newton = logged
        print("friction_fit", fit)
        s.evolve(1, 0.1 * YR)
        print("  total dz_t 4-9 %s  parts %s yr" % ((s.z_t - z_start)[4:10],
                                                   np.round(np.array(s.last_substep_lengths) / YR, 5)))
