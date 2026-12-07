"""Item 3: the run budget of tests/test_step_weights.py, with its numbers. Run from the repository root."""
import sys; sys.path.insert(0, "tests"); sys.path.insert(0, "src")
import warnings; warnings.simplefilter("ignore")
import numpy as np, test_step_weights as t
rn, sv = t._solver(); A = (1 - t.C.lambda_p) * sv._node_area; outlet = sv._fd[sv._fu >= 0] < 0
V0 = V = A * rn.get_segment_field(0, "z"); Dp = np.zeros_like(V); fs = corr = 0.0
for k in t.STEPS:
    sv.evolve(nt=1, dt=k * t.DT, tol=1e-11, max_iter=3000); V1 = A * rn.get_segment_field(0, "z"); w = sv.step_weights
    fs += k * t.DT * (t.QS0 - float(np.sum(sv.face_state()["Q_s"][outlet]))); D = V1 - V
    corr += float(np.sum((1 - w["a"]) * D + w["c"] * Dp)); V, Dp = V1, D
    print("step %g DT: Euler nodes %d of %d, a values %s" % (k, int(np.sum(w["a"] == 1)), w["a"].size, np.unique(w["a"])))
gap = float(np.sum(V - V0)) - fs; thr = sum(t.STEPS) * t.DT * t.QS0
print("throughput %.6e m3, gap V^N-V^0 - sum dt F %.6e m3 (%.3e of throughput), correction %.6e, gap - correction %.3e (%.3e of throughput)" % (thr, gap, gap/thr, corr, gap-corr, (gap-corr)/thr))
