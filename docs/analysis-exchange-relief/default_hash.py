"""Defaults and the even spread unchanged? Run from this folder:
  PYTHONPATH=../../src:../../tests:../analysis-two-flow:../analysis-stage2-benchmark python default_hash.py
A, B, C: docs/analysis-exchange-cost/default_hash.py (the defaults; relief 0).
R: the even spread (relief > 0) on the paths it reaches: the gravel river's start at relief 0.1 m and
two 1-yr steps (plain and scaled); solve_flow on F_backwater and F_banks_fall at relief 0.2 m, divided
and two flows, plain and scaled, plain floodplain and rough with Debord."""
import hashlib, runpy, warnings, io, contextlib, os
import numpy as np
warnings.simplefilter("ignore")
buf = io.StringIO()
here = os.getcwd()
os.chdir("../analysis-exchange-cost")
with contextlib.redirect_stdout(buf):
    runpy.run_path("default_hash.py")
os.chdir(here)
print(buf.getvalue().strip(), flush=True)
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.closures.gravel import GravelClosure
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
import mixed_regime_cases as M
H = hashlib.sha256()
def put(*arrs):
    for a in arrs:
        H.update(np.ascontiguousarray(np.asarray(a, float)).tobytes())
r = RIVERS["gravel"]
for form in ("plain", "scaled"):
    c = GravelClosure(D=0.03, transport_law="wong_parker_tapered")
    s = EvolvingChannelSolver(net(r, 2.0), c, Xi=0.01, k_w=k_w_for_widening_time(r, 0.07),
                              hydraulics_form=form, floodplain_relief=0.1)
    put(s.z_f, s.z_t, s.b, s.h)
    for k in range(2):
        s.evolve(nt=1, dt=YR)
    put(s.z_f, s.z_t, s.b, s.h)
for name in ("F_backwater", "F_banks_fall"):
    for fp in ("plain", "rough_debord"):
        for form in ("plain", "scaled"):
            for parts in ("divided", "two"):
                s, x = M.solver(M.CASES[name], 200.0, fp)
                s._floodplain_relief = 0.2
                s.hydraulics_form, s.flow_parts = form, parts
                try:
                    o = s.solve_flow(stability_floor=None, store=False)
                    put(o["h"], o.get("floodplain_share", o["h"]))
                except Exception as e:
                    print(name, fp, form, parts, type(e).__name__, str(e)[:60])
print("R", H.hexdigest(), flush=True)
