"""
Stage 2 on the aggrading cobble case (docs/analysis-floor-mobile-bed/agg_diag.py: dyn-up-agg of
critical_runs.py; cobble D 300 mm, Q 1,000 m3/s, S 0.04, width mode "dynamic", supply 1.25 times the head's
own load, solver defaults, 1,000-m nodes, steps of 1 yr), divided and two flows: parts, failures, events
per step, and the states compared.
Run: PYTHONPATH=../../src:../../tests:../analysis-floor-mobile-bed python cobble.py [nt]
"""
import sys, time, warnings
import numpy as np
warnings.simplefilter("ignore")
import steep_cases as SC
YR = 3.15576e7
nt = int(sys.argv[1]) if len(sys.argv) > 1 else 6
print(__doc__)
end = {}
for parts in ("divided", "two"):
    s, x = SC.make("dynamic", "uniform", 1000.0, 10000.0, supply=1.25, flow_parts=parts)
    z0 = s.z_t.copy()
    print("flow_parts=%r" % parts)
    for k in range(nt):
        t = time.time()
        try:
            s.evolve(1, YR)
        except Exception as e:
            print("  step %d FAILED: %s: %s" % (k + 1, type(e).__name__, str(e)[:200]))
            break
        H = s.z_f - s.z_t
        print("  t %2d yr: parts %3d; %.1f s; born %d erased %d; z_t - z_t,0 at nodes 0, 1, 5, 9: %s; H min %.3f m; over the banks %d" % (
            k + 1, s.last_substeps, time.time() - t, s.last_births, s.last_erased,
            np.array2string((s.z_t - z0)[[0, 1, 5, 9]], precision=3), H.min(), int((s.h > H).sum())), flush=True)
    end[parts] = np.array([s.z_t, s.z_f, s.h, s.b])
if len(end) == 2:
    for i, nm in enumerate(("z_t", "z_f", "h", "b")):
        d = end["two"][i] - end["divided"][i]
        print("two - divided, %s: max |.| %.4g at node %d" % (nm, np.abs(d).max(), np.abs(d).argmax()))
