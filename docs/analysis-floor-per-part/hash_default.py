"""Hash of default runs (divided channel: solve_flow with the default floor and fit on F_banks_fall, L_Fr0.95_high, F_break, U_Fr1.3 at 50 m; 3 one-year evolve steps of the Beaver Y; 2 with floor 0.1, which stall identically) and two flows without the floor (solve_flow on F_banks_fall, L_Fr0.95_high; 3 evolve steps of the Beaver Y). Run with PYTHONPATH at the code to hash; compare base dc8a5ab and this branch. Since the merge of dd0ab8a also: two flows without the floor with junction="level" (the light Y, base level raised 0.5 m), hydraulics_form="scaled" (F_backwater, 100 m) and split_weight="fitted" (F_banks_fall, 100 m)."""
import sys, hashlib, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, "/home/awickert/models/FluvTree-floor-parts/tests")
sys.path.insert(0, "/home/awickert/models/FluvTree-floor-parts/docs/analysis-two-flow")
import numpy as np
import mixed_regime_cases as C
import beaver_y as BY
hd, h2 = hashlib.sha256(), hashlib.sha256()
for name in ("F_banks_fall", "L_Fr0.95_high", "F_break", "U_Fr1.3"):
    s, x = C.solver(C.CASES[name], 50.0)
    o = s.solve_flow(store=False)
    for k in sorted(o): hd.update(np.ascontiguousarray(o[k]).tobytes())
    if name in ("F_banks_fall", "L_Fr0.95_high"):
        s.flow_parts = "two"
        o = s.solve_flow(stability_floor=None, store=False)
        for k in sorted(o): h2.update(np.ascontiguousarray(o[k]).tobytes())
import test_two_flow_level_scaled as LS
s = LS._light_y("level", 0.5)
o = s.solve_flow(stability_floor=None, store=False)
for k in sorted(o): h2.update(np.ascontiguousarray(o[k]).tobytes())
for name, attr, val in (("F_backwater", "hydraulics_form", "scaled"), ("F_banks_fall", "split_weight", "fitted")):
    s, x = C.solver(C.CASES[name], 100.0)
    s.flow_parts = "two"
    setattr(s, attr, val)
    o = s.solve_flow(stability_floor=None, store=False)
    for k in sorted(o): h2.update(np.ascontiguousarray(o[k]).tobytes())
for parts, hh in (("divided", hd), ("two", h2)):
    net, s = BY.build(parts)
    s.evolve(3, 3.15576e7)
    for a in (s.z_t, s.z_f, s.h, s.b): hh.update(a.tobytes())
net, s = BY.build("divided")
s._energy_floor = 0.1
try:
    s.evolve(2, 3.15576e7)
except Exception as e:
    hd.update(str(e).encode())
for a in (s.z_t, s.z_f, s.h, s.b): hd.update(a.tobytes())
print("divided (defaults, and floor 0.1 in evolve):", hd.hexdigest())
print("two flows without the floor:              ", h2.hexdigest())
