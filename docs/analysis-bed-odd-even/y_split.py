"""Light Beaver Y, modal weight, one step of 0.1 yr from normal flow: is the alternation of the depth over
the banks in the water surface (h + z_t) or in the bank height H = z_f - z_t (the bed)? Printed at nodes 4-9,
before and after: z_t, z_f, H, h, water surface, depth over banks, phi, b."""
import os, sys, warnings
import numpy as np
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")
sys.path.insert(0, os.path.join(R, "src")); sys.path.insert(0, os.path.join(R, "tests"))
import test_two_flow as T
np.set_printoptions(precision=4, suppress=True, linewidth=200)
net, s = T._beaver_y("two")
s.depth_weight, s._friction_fit = "modal", 10.0 / 3.0
def show(tag):
    H = s.z_f - s.z_t
    print(tag)
    for name, v in (("z_t", s.z_t), ("z_f", s.z_f), ("H", H), ("h", s.h), ("ws", s.z_t + s.h), ("y=h-H", s.h - H), ("b", s.b)):
        print("  %-6s" % name, v[4:10])
show("start (normal flow)")
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    s.evolve(1, 0.1 * 3.15576e7)
show("after 0.1 yr (%d parts)" % s.last_substeps)
phi = s._sig * s._geometry_two(s.h, np.maximum(s.z_f - s.z_t, 0.0), s.b, s._Bn)["K_f"] / s._Qn
print("  phi   ", phi[4:10]); print("  x [m] ", s._x[4:10] if hasattr(s, "_x") else "")
