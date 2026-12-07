"""
Stage 2: the coupled bed-flow system (evolve) with the divided channel and with two flows, on the
Whitewater Y starts of docs/analysis-whitewater-junctions (ybw_flow_diag.py's backwater start, GRADE "up";
width mode "dynamic"; Beaver 93.63 0.00088 5.93 0.00238 and Elba 18.64 0.00321 36.5 0.00258), steps of
1 yr. Per step: parts, wall time, channels born and erased, largest change of the thalweg since the
start. Then the two runs' thalwegs, depths and widths compared.
Run: PYTHONPATH=../../src python whitewater_y.py <beaver|elba> <steps>
"""
import sys, time, warnings
import numpy as np
warnings.simplefilter("ignore")
import beaver_y as BY

YR = 3.15576e7
ARGS = dict(beaver=dict(Q1=93.63, S1=0.00088, Q2=5.93, S2=0.00238),
            elba=dict(Q1=18.64, S1=0.00321, Q2=36.5, S2=0.00258))
which, steps = sys.argv[1], int(sys.argv[2])
print(__doc__)
end = {}
for parts in ("divided", "two"):
    net, s = BY.build(parts, **ARGS[which])
    z0 = s.z_t.copy()
    print("%s, flow_parts=%r" % (which, parts))
    t0 = time.time()
    for k in range(steps):
        t = time.time()
        try:
            s.evolve(1, YR)
        except Exception as e:
            print("  step %d FAILED: %s: %s" % (k + 1, type(e).__name__, str(e)[:200]))
            break
        print("  t %3d yr: parts %3d; %.1f s; born %d erased %d; max |z_t - z_t,0| %.3f m; H min %.3f m" % (
            k + 1, s.last_substeps, time.time() - t, s.last_births, s.last_erased, np.abs(s.z_t - z0).max(),
            (s.z_f - s.z_t).min()), flush=True)
    print("  total %.1f s" % (time.time() - t0))
    end[parts] = (s.z_t.copy(), s.h.copy(), s.b.copy(), s.z_f.copy())
    print("  z_t", np.array2string(s.z_t, precision=3))
    print("  H  ", np.array2string(s.z_f - s.z_t, precision=3))
    print("  b  ", np.array2string(s.b, precision=1))
if all(k in end for k in ("divided", "two")):
    for i, nm in enumerate(("z_t", "h", "b", "z_f")):
        d = end["two"][i] - end["divided"][i]
        print("two - divided, %s: max |.| %.4g at node %d" % (nm, np.abs(d).max(), np.abs(d).argmax()))
