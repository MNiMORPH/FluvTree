"""Make the relief-0 reference from a checkout given as argv[1] (4143c3c), written to argv[2]."""
import sys, os, warnings
root, out = sys.argv[1], sys.argv[2]
for p in ("src", "tests", "docs/analysis-stage2-benchmark"):
    sys.path.insert(0, os.path.join(root, p))
warnings.simplefilter("ignore")
import numpy as np
import fluvtree; assert fluvtree.__file__.startswith(root), fluvtree.__file__
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.closures.gravel import GravelClosure
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
import mixed_regime_cases as M
r = RIVERS["gravel"]; d = {}
s = EvolvingChannelSolver(net(r, 2.0), GravelClosure(D=0.03, transport_law="wong_parker_tapered"),
                          Xi=0.01, k_w=k_w_for_widening_time(r, 0.07))
for k in ("z_f", "z_t", "b", "h"): d["start_" + k] = getattr(s, k)
s.evolve(nt=2, dt=YR)
for k in ("z_f", "z_t", "b", "h"): d["gravel2yr_" + k] = getattr(s, k)
for fp in ("plain", "rough_debord"):
    s, x = M.solver(M.CASES["F_backwater"], 1000.0, fp)
    d["flow_F_backwater_" + fp] = s.solve_flow(store=False)["h"]
s, x = M.solver(M.CASES["F_backwater"], 1000.0, "plain"); s.flow_parts = "two"
d["two_F_backwater"] = s.solve_flow(stability_floor=None, store=False)["h"]
np.savez(out, **d); print("written", out, sorted(d))
