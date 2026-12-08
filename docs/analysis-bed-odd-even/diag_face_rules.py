"""Which part of the machinery makes the light Y's one-step odd-even bed? The 0.1-yr step from the
solver's normal-flow start (N = 1) and the same 0.1 yr in 200 steps (N = 200, the step-converged
answer), divided channel, with the face rule varied (everything else the default):
  law (default)        the transport law at the face, carried from three cells (Fromm, kappa = 0)
  law, kappa = 1       carried from the cell and the cell below (their geometric mean)
  law, kappa = -1      carried from the cell and the cell above (second-order upwind)
  centers, a_u = 1     the capacity of the cell above alone (first-order upwind)
  centers, a_u = 1/2   the mean of the two cells' capacities
Odd-even amplitude: least squares of dz_t on a + b j + c (-1)^j over nodes 5-9 (Beaver Creek), c.
Run: python diag_face_rules.py
"""
import warnings
import numpy as np
from reach import oe_amp, YR
import beaver_y as Y
warnings.simplefilter("ignore")
np.set_printoptions(precision=4, suppress=True, linewidth=200)
RULES = (("law (default)", dict()), ("law, kappa = 1", dict(_face_kappa=1.0)),
         ("law, kappa = -1", dict(_face_kappa=-1.0)),
         ("centers, a_u = 1", dict(_face_rule="centers", _face_upwind=1.0)),
         ("centers, a_u = 1/2", dict(_face_rule="centers", _face_upwind=0.5)))


def run(N, fit, opts):
    net, s = Y.build("divided")
    s._friction_fit = fit
    for k, v in opts.items():
        setattr(s, k, v)
    z0 = s.z_t.copy()
    parts = 0
    for _ in range(N):
        s.evolve(1, 0.1 * YR / N)
        parts += s.last_substeps
    return s.z_t - z0, parts


if __name__ == "__main__":
    print(__doc__)
    for fit in (None, 10.0 / 3.0):
        print("friction_fit", fit)
        for name, opts in RULES:
            for N in (1, 200):
                try:
                    d, parts = run(N, fit, opts)
                    print("  %-20s N %3d (%3d parts) dz_t 4-9 %s  odd-even %+.4f m" % (
                        name, N, parts, d[4:10], oe_amp(d, np.arange(5, 10))))
                except Exception as e:
                    print("  %-20s N %3d FAILED %s" % (name, N, str(e)[:70]))
