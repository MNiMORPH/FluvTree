"""Accuracy against the self-formed (base) solver, by cell length: the case of
tests/test_evolving_channel.py::test_full_exchange_and_fast_widening_follow_the_self_formed_solver
(gravel, Wong and Parker, Xi = 1, fast banks, 8 steps of 250 yr; supply x factor).
Prints the largest difference of the valley floor [m] on 1-km cells and on
half cells, and their ratio (0.5: first order; 0.25: second).
Args: form, rule, kappa, factor. Run: PYTHONPATH=../../src:../../tests python refine_gap.py step law 0 0.5"""
import os, sys, warnings
import numpy as np
import test_evolving_channel as T
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
from fluvtree.solvers.finite_volume import FiniteVolumeSolver
form, rule, kappa, factor = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4])
warnings.simplefilter("ignore"); gap, parts = {}, {}
for m in (1, 2):
    x = np.arange(0.0, T.X_BL - 0.5 * (T.X[1] - T.X[0]) / m, (T.X[1] - T.X[0]) / m)
    rn, rn1 = T._net(factor, x=x), T._net(factor, x=x)
    s = EvolvingChannelSolver(rn, T.GRAVEL, Xi=1.0, k_w=1.0)
    s._energy_form, s._face_rule, s._face_kappa = form, rule, kappa
    if os.environ.get("RATIO"): s._face_ratio = os.environ["RATIO"]   # of the law face: power | bounded
    fv = FiniteVolumeSolver(rn1, T.GRAVEL); parts[m] = 0
    for _ in range(8):
        s.evolve(nt=1, dt=250 * T.YR); parts[m] += s.last_substeps
        for part in s.last_substep_lengths:
            fv._zold2 = None; fv.evolve(nt=1, dt=part, step_control=False)
    gap[m] = np.max(np.abs(s.z_f - rn1.get_segment_field(0, "z")))
print("%s %s kappa %g, supply x %g: gap 1 km %.4f m, half cells %.4f m, ratio %.2f; parts %d, %d"
      % (form, rule, kappa, factor, gap[1], gap[2], gap[2] / gap[1], parts[1], parts[2]))
