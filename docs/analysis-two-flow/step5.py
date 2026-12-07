"""
Stage 2 on the fifth step after a discharge cut (docs/analysis-small-discharge/step5_diag.py: the
network of zero_discharge_check.py, gravel, width mode "dynamic", Xi 0.1; two steps of 20 yr, then
tributary 1 at f times its discharge and steps of 20 yr on; with the divided channel the fifth step
after the cut fails at f = 1e-3). Divided and two flows, the same steps; parts per step and failures.
Run: PYTHONPATH=../../src:../analysis-small-discharge python step5.py <f> <steps after the cut>
"""
import sys, time, warnings
import numpy as np
warnings.simplefilter("ignore")
import zero_discharge_check as Z
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

f, steps = float(sys.argv[1]), int(sys.argv[2])
print(__doc__)
print("f = %g" % f)
for parts in ("divided", "two"):
    net = Z.network()
    s = EvolvingChannelSolver(net, Z.GRAVEL, Xi=0.1, k_w=Z.K_W, flow_parts=parts)
    t0 = time.time()
    try:
        s.evolve(2, Z.DT)
        print("  %s: two steps before the cut: parts %d" % (parts, s.last_substeps))
        Z.set_trib(net, f)
        for k in range(steps):
            t = time.time()
            s.evolve(1, Z.DT)
            print("  %s: step %d after the cut: parts %d; %.1f s; born %d erased %d; supercritical cells %d" % (
                parts, k + 1, s.last_substeps, time.time() - t, s.last_births, s.last_erased,
                int(s._supercritical(None, s._sig if parts == "two" else None).sum())), flush=True)
    except Exception as e:
        print("  %s FAILED: %s: %s" % (parts, type(e).__name__, str(e)[:300]))
    print("  %s total %.1f s" % (parts, time.time() - t0))
    if parts == "two" and s._sig is not None:
        p = s._parts_two(s.h, s._sig, np.maximum(s.z_f - s.z_t, 0), s.b, s._Qn, s._Bn)
        Qd = np.where(s._Qn > 0, s._Qn, 1.0)
        print("  floodplain share, max %.4f; nodes over the banks %d" % ((p["Qf"] / Qd).max(), int((p["y"] > 0).sum())))
