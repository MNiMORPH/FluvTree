"""The friction slope of a reach as theta * (upstream center's) + (1 - theta) *
(downstream center's): theta = 1 is this tree, theta = 0.5 the trapezoid rule.
Needs theta_weight.patch applied to the solver (it adds the class attribute
_theta); not part of the tree.  Per theta: Newton iterations of 14 steps of 0.1 yr
(sand, supply x 2, Xi = 1, banks responding in 1e-6 yr), 'fail' where a step does
not converge in 50; head floodplain [m] after 8 steps of 250 yr (gravel, supply
x 2) on cells of 1 km, 500 m and 250 m."""
import sys, warnings
import numpy as np
sys.path.insert(0, '../analysis-stage2-benchmark')
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as New
print(__doc__)
for th in [float(a) for a in sys.argv[1:]]:
    New._theta = th
    r = RIVERS["sand"]; s = New(net(r, 2.0), r["c"], Xi=1.0, k_w=k_w_for_widening_time(r, 1e-6)); its = []
    for k in range(14):
        zt, zf, h, b, ok, norm = s._newton(0.1 * YR, 1e-6, 50)
        if not ok:
            its.append("fail"); break
        s.z_t, s.z_f, s.h, s.b = zt, zf, h, b; s._finish_step(); its.append(s.last_iterations)
    print("theta", th, "sand iterations", its, flush=True)
    r0 = RIVERS["gravel"]; row = []
    dx0 = r0["X"][1] - r0["X"][0]; xbl = r0["X"][-1] + dx0
    for m in (1, 2, 4):
        r = dict(r0); r["X"] = np.arange(0, xbl - 0.5 * dx0 / m, dx0 / m)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            s = New(net(r, 2.0), r["c"], Xi=1.0, k_w=k_w_for_widening_time(r, 1e-6))
            s.evolve(8, 250 * YR); row.append("%.3f" % s.z_f[0])
    print("   gravel head floodplain:", row, flush=True)
