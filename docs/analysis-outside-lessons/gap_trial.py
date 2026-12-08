"""Accuracy against the self-formed (base) solver for trial options of the
dynamic solver: the case of analysis-energy-forms/refine_gap.py (gravel, Wong
and Parker, Xi = 1, fast banks, 8 steps of 250 yr; supply x factor), which is
tests/test_evolving_channel.py::test_full_exchange_and_fast_widening_follow_the_self_formed_solver.
Printed: the largest difference of the valley floor from the base model [m] on
1-km cells and on 500-m cells, their ratio, and the parts of steps taken.
Arguments: supply factor; then name=value options of the solver.
Run: PYTHONPATH=../../src:../../tests python gap_trial.py 2.0 _friction_weight=0.55"""
import sys, warnings
import numpy as np
import test_evolving_channel as T
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
from fluvtree.solvers.finite_volume import FiniteVolumeSolver
factor = float(sys.argv[1])
warnings.simplefilter("ignore"); gap, parts = {}, {}
for m in (1, 2):
    x = np.arange(0.0, T.X_BL - 0.5 * (T.X[1] - T.X[0]) / m, (T.X[1] - T.X[0]) / m)
    rn, rn1 = T._net(factor, x=x), T._net(factor, x=x)
    s = EvolvingChannelSolver(rn, T.GRAVEL, Xi=1.0, k_w=1.0)
    for a in sys.argv[2:]:
        k, v = a.split("=", 1); assert hasattr(s, k), k; setattr(s, k, eval(v))
    fv = FiniteVolumeSolver(rn1, T.GRAVEL); parts[m] = 0
    for _ in range(8):
        s.evolve(nt=1, dt=250 * T.YR); parts[m] += s.last_substeps
        for part in s.last_substep_lengths:
            fv._zold2 = None; fv.evolve(nt=1, dt=part, step_control=False)
    gap[m] = np.max(np.abs(s.z_f - rn1.get_segment_field(0, "z")))
print("%s, supply x %g: gap 1 km %.4f m, 500 m %.4f m, ratio %.2f; parts %d, %d"
      % (" ".join(sys.argv[2:]) or "defaults", factor, gap[1], gap[2], gap[2] / gap[1], parts[1], parts[2]))
