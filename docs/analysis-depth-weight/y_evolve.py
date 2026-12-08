"""
The light Y in evolve with the modal weight as built (depth_weight="modal", friction_fit 10/3 on the solver;
Psi held through each part), 3 steps of 1 yr, width mode "dynamic", no floor, from normal flow; the
divided channel's fitted length (the faces' weight) "depth" (the default) and "exact". Printed: parts per
step, wall time, and at 3 yr the creek's depth over its banks and phi at nodes 5-9.
Run: cd tests && PYTHONPATH=../src:. python ../docs/analysis-depth-weight/y_evolve.py [rise]
"""
import sys, time, warnings
import numpy as np
warnings.simplefilter("ignore")
import test_two_flow as T

rise = float(sys.argv[1]) if len(sys.argv) > 1 else None
for length in ("depth", "exact"):
    net, s = T._beaver_y("two")
    if rise is not None:
        net.set_water_surface_bl(float(s.z_t[s._out] + s.h[s._out] + rise))
    s.depth_weight, s._friction_fit, s._fit_length = "modal", 10.0 / 3.0, length
    t0, parts = time.time(), []
    try:
        for _ in range(3):
            s.evolve(1, 3.15576e7)
            parts.append(s.last_substeps)
        msg = "ran"
    except Exception as e:
        msg = "STOPPED in step %d: %s: %s" % (len(parts) + 1, type(e).__name__, str(e)[:80])
    H = s.z_f - s.z_t
    phi = s._sig * s._geometry_two(s.h, np.maximum(H, 0.0), s.b, s._Bn)["K_f"] / s._Qn
    print("%-5s base level %s: %s; parts per step %s; wall %.1f s" % (
        length, "normal" if rise is None else "+%g m" % rise, msg, parts, time.time() - t0), flush=True)
    print("      creek over banks 5-9 %s, phi 5-9 %s" % (np.array2string(s.h[5:10] - H[5:10], precision=4),
                                                         np.array2string(phi[5:10], precision=4)), flush=True)
