"""dE/dh of the divided section (with its velocity-distribution coefficient, as the solver's
`_hydraulics_plain` gives it) at Beaver Creek's section through the bank top, with floodplain relief
0, 0.05, 0.1, 0.2 m (shapes even and exponential): the smallest e over y in [-0.15, 0.3] m and where.
Does relief remove the false control (e <= 0)? And the fitted weight's "exact" ratio X/h there.
Run: python diag_kink_relief.py
"""
import warnings
import numpy as np
import reach
import beaver_y as Y
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as E
warnings.simplefilter("ignore")
print(__doc__)
net, s0 = reach.build(n=5, fit=10.0 / 3.0)
H0, b0, Q, B = float((s0.z_f - s0.z_t)[2]), float(s0.b[2]), float(s0._Qn[2]), float(s0._Bn[2])
ys = np.linspace(-0.15, 0.3, 1801)          # (below -0.176 m the in-bank flow is supercritical)
h, Hp, b, QQ, BB = H0 + ys, np.full(ys.size, H0), np.full(ys.size, b0), np.full(ys.size, Q), np.full(ys.size, B)
for shape in ("even", "exponential"):
    for r in (0.0, 0.05, 0.1, 0.2):
        if r == 0 and shape == "exponential":
            continue
        s = E(net, Y.CL, resume=True, floodplain_relief=r, friction_fit=10 / 3, **Y.KW)
        s._floodplain_shape = shape
        def Ef(hh):
            return hh + s._hydraulics_plain(hh, Hp, b, QQ, BB, None, True)["head"]
        d = 1e-6
        e = (Ef(h + d) - Ef(h - d)) / (2 * d)
        neg = ys[e <= 0]
        k = np.argmin(e)
        X = s._fit_ratio(h, Hp, b, QQ, BB)[0]
        print("%-11s relief %.2f: min e %+.3f at y %+.3f m; e <= 0 over y %s; exact X/h there %.3f" % (
            shape, r, e[k], ys[k], ("%+.3f to %+.3f m" % (neg.min(), neg.max())) if neg.size else "none", X[k]))
