"""Hash of default-path outputs (relief 0), to show bit-identity across commits.
Run from the worktree root."""
import sys, os, hashlib, warnings
import numpy as np
ROOT = os.getcwd()
sys.path.insert(0, os.path.join(ROOT, "src")); sys.path.insert(0, os.path.join(ROOT, "tests"))
sys.path.insert(0, os.path.join(ROOT, "docs", "analysis-stage2-benchmark"))
warnings.simplefilter("ignore")
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.closures.gravel import GravelClosure
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
import mixed_regime_cases as M
H = hashlib.sha256()
def put(tag, *arrs):
    h = hashlib.sha256()
    for a in arrs: h.update(np.ascontiguousarray(np.asarray(a, float)).tobytes())
    H.update(h.digest()); print(tag, h.hexdigest()[:16])
r = RIVERS["gravel"]
for form in ("plain", "scaled"):
    c = GravelClosure(D=0.03, transport_law="wong_parker_tapered")
    s = EvolvingChannelSolver(net(r, 2.0), c, Xi=0.01, k_w=k_w_for_widening_time(r, 0.07), hydraulics_form=form)
    put("start_" + form, s.z_f, s.z_t, s.b, s.h)
    for k in range(3):
        s.evolve(nt=1, dt=YR)
    put("gravel3yr_" + form, s.z_f, s.z_t, s.b, s.h)
for name in ("F_uniform_mild", "F_backwater", "F_banks_fall"):
    for fp in ("plain", "rough_debord"):
        s, x = M.solver(M.CASES[name], 1000.0, fp)
        out = s.solve_flow()
        put("flow_%s_%s" % (name, fp), out["h"])
for name in ("F_uniform_mild", "F_backwater"):
    s, x = M.solver(M.CASES[name], 1000.0, "plain")
    s.flow_parts = "two"
    try:
        out = s.solve_flow(stability_floor=None)
        put("two_%s" % name, out["h"])
    except Exception as e:
        print("two", name, type(e).__name__, e)
print("ALL", H.hexdigest())
