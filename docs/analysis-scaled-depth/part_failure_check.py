"""
Why the first step at small discharge is taken in many parts: for every Newton
solve of that step (mode h, the solver's own ``_newton`` wrapped, not changed),
the part's length [s], the iterations, how it ended (converged; "line search":
no damping down to 2^-30 lowered the largest residual; "max_iter": 50
iterations without reaching tol), the final largest residual [m], and the
smallest depth of tributary 1 at the end of the solve [m]. Network and
discharge as in scaled_depth_check.py; f from the command line.

    PYTHONPATH=src python docs/analysis-scaled-depth/part_failure_check.py f
"""
import sys
import warnings

import numpy as np

import scaled_depth_check as C
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

f = float(sys.argv[1])
C.install("h")
inner = EvolvingChannelSolver._newton
LOG = []


def wrapped(self, dt, tol, max_iter):
    C.COUNT["iter"] = 0
    out = inner(self, dt, tol, max_iter)
    ok, norm = out[4], out[5]
    how = "converged" if ok else ("max_iter" if C.COUNT["iter"] >= max_iter else "line search")
    trib = slice(self._starts[1], self._starts[1] + self._lengths[1])
    LOG.append((dt, C.COUNT["iter"], how, norm, out[2][trib].min()))
    return out


EvolvingChannelSolver._newton = wrapped
warnings.simplefilter("ignore")
net = C.network()
s = EvolvingChannelSolver(net, C.GRAVEL, Xi=0.1, k_w=C.K_W)
s.evolve(2, C.DT)
C.set_trib(net, f)
LOG.clear()
s.evolve(1, C.DT)
print("f = %g, first step off: %d parts; tol 1e-6 m, max_iter 50" % (f, s.last_substeps))
print("  part length [s]  iters  ended        largest residual [m]  min h trib [m]")
for row in LOG:
    print("  %14.4e  %5d  %-11s  %12.3e          %12.4e" % row)
