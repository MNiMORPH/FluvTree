"""
Defaults unchanged? Three hashes, run with PYTHONPATH pointing at the source to hash:
  A  docs/analysis-split-weight/default_hash.py (divided defaults; two flows on F_backwater with normal
     flow; evolve of the Beaver Y, divided and two flows, normal flow at base level).
  B  what this branch must not touch near it: the divided level junction on the Beaver Y (normal and
     +0.5 m; floor 0.1 fit 10/3, no floor fit 10/3, no floor fit None), the divided scaled form on
     F_backwater, and two flows with the ENERGY junction and NORMAL flow on the Beaver Y (fit None, 10/3).
  C  what this branch moves on purpose: two flows with a water level (the Beaver Y raised 0.5 m, energy
     junction; the level junction at normal flow), fit None and 10/3.
Run from this folder: PYTHONPATH=../../src:../../tests:../analysis-two-flow python default_hash.py
"""
import hashlib, runpy, warnings, io, contextlib
import numpy as np
warnings.simplefilter("ignore")
import mixed_regime_cases as C
import beaver_y as BY

buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    runpy.run_path("../analysis-split-weight/default_hash.py")
print("A", buf.getvalue().strip(), flush=True)

hs = hashlib.sha256()
for rise in (None, 0.5):
    for floor, fit in ((0.1, 10 / 3), (None, 10 / 3), (None, None)):
        net, s = BY.build("divided")
        s = BY.E(net, BY.CL, resume=True, junction="level", **BY.KW)
        if rise is not None:
            net.set_water_surface_bl(float(s.z_t[s._out] + s.h[s._out] + rise))
        hs.update(s.solve_flow(stability_floor=floor, friction_fit=fit, store=False)["h"].tobytes())
s, x = C.solver(C.CASES["F_backwater"], 200.0, "rough_debord")
s.hydraulics_form = "scaled"
hs.update(s.solve_flow(store=False)["h"].tobytes())
for fit in (None, 10 / 3):
    net, s = BY.build("two")
    o = s.solve_flow(stability_floor=None, friction_fit=fit, store=False)
    hs.update(o["h"].tobytes()); hs.update(o["floodplain_share"].tobytes())
print("B", hs.hexdigest(), flush=True)

hs = hashlib.sha256()
for fit in (None, 10 / 3):
    net, s = BY.build("two")
    net.set_water_surface_bl(float(s.z_t[s._out] + s.h[s._out] + 0.5))
    o = s.solve_flow(stability_floor=None, friction_fit=fit, store=False)
    hs.update(o["h"].tobytes()); hs.update(o["floodplain_share"].tobytes())
    net, s = BY.build("divided")
    s = BY.E(net, BY.CL, resume=True, junction="level", flow_parts="two", **BY.KW)
    o = s.solve_flow(stability_floor=None, friction_fit=fit, store=False)
    hs.update(o["h"].tobytes()); hs.update(o["floodplain_share"].tobytes())
print("C", hs.hexdigest())
