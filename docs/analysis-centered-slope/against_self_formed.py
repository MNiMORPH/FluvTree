"""Gravel river, Xi = 1, fast widening (k_w = 1), supply x factor, 8 steps of 250 yr:
evolving-channel solver of this tree against the self-formed finite-volume solver on
backward Euler.  gap: largest difference of valley floor [m] along the reach; width:
largest relative difference of channel width; substeps: steps the evolving-channel
solver took for each of the 8."""
import sys, warnings
import numpy as np
sys.path.insert(0, '../../tests')
import test_evolving_channel as T
from fluvtree.solvers import FiniteVolumeSolver
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as E
YR = T.YR; X = T.X; warnings.simplefilter("ignore")
print(__doc__)
for factor in (2.0, 0.5):
    for m in (1, 2, 4):
        x = np.arange(0.0, T.X_BL - 0.5*(X[1]-X[0])/m, (X[1]-X[0])/m)
        rn, rn1 = T._net(factor, x=x), T._net(factor, x=x)
        s = E(rn, T.GRAVEL, Xi=1.0, k_w=1.0); c = FiniteVolumeSolver(rn1, T.GRAVEL); sub = []
        for _ in range(8):
            s.evolve(1, 250*YR); sub.append(s.last_substeps)
            c._zold2 = None; c.evolve(nt=1, dt=250*YR, step_control=False)
        z1 = rn1.get_segment_field(0, "z"); b1 = rn1.get_segment_field(0, "b")
        print("factor %g, cells %6g m: gap %.4f m; width %.4f; head: this %.3f FV %.3f; substeps %s" % (
            factor, (X[1]-X[0])/m, np.abs(s.z_f-z1).max(), np.abs(s.b/b1-1).max(), s.z_f[0], z1[0], sub))
