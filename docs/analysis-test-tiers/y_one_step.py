"""One step of the light Beaver Y from normal flow with the modal weight (the
setup of tests/test_depth_weight.py::test_the_light_y_evolves_three_years_from_normal_flow),
at three step lengths: parts, the floodplain share phi and the depth over the
banks at nodes 4-9. Written to look for a unit-like form of that test."""
import sys, time, warnings
import numpy as np
sys.path.insert(0, __import__("os").path.join(__import__("os").path.dirname(__file__), "..", "..", "src")); sys.path.insert(0, __import__("os").path.join(__import__("os").path.dirname(__file__), "..", "..", "tests"))
import test_two_flow as T
for weight in ("modal",):
  for dt in (1e-3, 1e-2, 0.1):
    t0 = time.time()
    net, s = T._beaver_y("two")
    s.depth_weight, s._friction_fit = weight, 10.0 / 3.0
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            s.evolve(1, dt * 3.15576e7)
        except Exception as e:
            print(weight, dt, "error", e); continue
    phi = s._sig * s._geometry_two(s.h, np.maximum(s.z_f - s.z_t, 0.0), s.b, s._Bn)["K_f"] / s._Qn
    over = s.h - (s.z_f - s.z_t)
    print(weight, dt, "parts", s.last_substeps, "phi at nodes 4-9", np.round(phi[4:10], 4), "depth over banks 4-9", np.round(over[4:10], 4), "%.1f s" % (time.time() - t0))
