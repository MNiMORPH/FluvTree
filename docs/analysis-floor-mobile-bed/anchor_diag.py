import sys, warnings
import numpy as np
sys.path.insert(0, "tests")
import mixed_regime_cases as C
import test_fixed_channel_flow as T
form, name, dx = "rough", "F_banks_fall", 10.0
case = C.CASES[name]
s, x = C.solver(case, dx, form)
key = "_%s_%s" % (form, name)
ref = T.REF_F["depth" + key][np.searchsorted(T.REF_F["x"], x)]
s._energy_floor, s._friction_fit, s._outlet_fit = T.FLOOR, T.FIT, True
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    h, ok = s._flow_only(tol=1e-9, max_iter=200)
H = s.z_f - s.z_t
mu = T.FLOOR
E = s._floor_raw(h, H, s.b)[0]
Dtop = s._floor_drop_from_above(h, E, H, s.b, mu)[0]
DH = s._floor_drop_from_above(H, s._floor_raw(H, H, s.b)[0], H, s.b, mu)[0]
t = s._floor_table(H, s.b, mu)
print("ok", ok, "nodes", x.size)
print("     x      H      h    ref   err    D_from_above(h)  D(H)   edges(greatest first)")
for i in range(0, x.size, 100):
    print("%6.0f %6.3f %6.3f %6.3f %6.3f %10.4f %10.4f   %s" % (x[i], H[i], h[i], ref[i], abs(h[i]-ref[i])/ref[i], Dtop[i], DH[i], np.round(t["edges"][i], 3)))
