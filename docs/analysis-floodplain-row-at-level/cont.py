import numpy as np, warnings, sys
warnings.simplefilter("ignore")
import measure as M
case = sys.argv[1]; fit = None if sys.argv[2] == "None" else 10/3; split = None if sys.argv[3] == "None" else "fitted"
for new in (False, True):
    s = M.make(case, 0.0, split, None, new)
    lv0 = float(s.water_level)
    print("new", new)
    for k in range(21):
        rise = 0.05 * k
        s.network.set_water_surface_bl(lv0 + rise)
        try:
            o = s.solve_flow(stability_floor=None, friction_fit=fit, store=True)
            print("  +%.2f it %3d %s" % (rise, s.last_flow_iterations, M.report(s, o, case, lv0 + rise)), flush=True)
        except RuntimeError as e:
            print("  +%.2f FAILED" % rise, flush=True)
            break
