"""
The defaults unchanged: a hash of (1) solve_flow on F_banks_fall and L_Fr0.95_high at dx 50 m with the
default floor and fit, (2) 3 one-year evolve steps of the Beaver Y (divided), (3) two-flow solve_flow
(split_weight left as it is, None) on F_backwater rough+Debord at dx 200 m, fit None and 10/3, and
(4) 2 one-year evolve steps of the Beaver Y with flow_parts="two". Run with PYTHONPATH pointing at the
source to hash, and ../../tests and ../analysis-two-flow.
"""
import hashlib, warnings
import numpy as np
warnings.simplefilter("ignore")
import mixed_regime_cases as C
import beaver_y as BY

hs = hashlib.sha256()
for name in ("F_banks_fall", "L_Fr0.95_high"):
    s, x = C.solver(C.CASES[name], 50.0)
    hs.update(s.solve_flow(store=False)["h"].tobytes())
net, s = BY.build("divided")
s.evolve(3, BY.YR)
for v in (s.z_t, s.z_f, s.h, s.b):
    hs.update(v.tobytes())
for fit in (None, 10 / 3):
    s, x = C.solver(C.CASES["F_backwater"], 200.0, "rough_debord")
    s.flow_parts = "two"
    o = s.solve_flow(stability_floor=None, friction_fit=fit, store=False)
    hs.update(o["h"].tobytes()); hs.update(o["floodplain_share"].tobytes())
net, s = BY.build("two")
s.evolve(2, BY.YR)
for v in (s.z_t, s.z_f, s.h, s.b, s._sig):
    hs.update(v.tobytes())
print(hs.hexdigest())
