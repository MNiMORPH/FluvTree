"""
Copied from docs/analysis-depth-weight/default_hash.py (2026-12-08), run here on 369fc2b and this branch.
The defaults unchanged, item by item (each item's own sha256, then one of all). Items as in
docs/analysis-split-weight/default_hash.py, two ways:
  nofit    every run with no fitted friction weight (solve_flow's friction_fit=None; evolve's default):
           (1) solve_flow on F_banks_fall and L_Fr0.95_high at dx 50 m, default floor;
           (2) 3 one-year evolve steps of the Beaver Y (divided);
           (3) two-flow solve_flow on F_backwater rough+Debord at dx 200 m;
           (4) 2 one-year two-flow evolve steps of the Beaver Y.
  asis     the split-weight notes' items as they were, the source as it stands.
  oldlen   the split-weight notes' items as they were (solve_flow's default fit 10/3 in (1), fit None and
           10/3 in (3)), with the divided channel's fitted length set back to h / (kappa S)
           (``_fit_length = "depth"`` on the class, where the source has it). Item (3) at 10/3 also moves
           with decision 4 (the mirror out), so it is hashed apart: (3a) fit None, (3b) fit 10/3.
Run with PYTHONPATH pointing at the source to hash, and ../../tests and ../analysis-two-flow:
  python default_hash.py nofit|asis|oldlen
"""
import hashlib, sys, warnings
import numpy as np
warnings.simplefilter("ignore")
import mixed_regime_cases as C
import beaver_y as BY
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as E

mode = sys.argv[1]
if mode == "oldlen" and hasattr(E, "_fit_length"):
    E._fit_length = "depth"
fit_flow = None if mode == "nofit" else 10 / 3
total = hashlib.sha256()


def item(name, arrays):
    hs = hashlib.sha256()
    for a in arrays:
        hs.update(a.tobytes())
        total.update(a.tobytes())
    print("%-28s %s" % (name, hs.hexdigest()), flush=True)


out = []
for name in ("F_banks_fall", "L_Fr0.95_high"):
    s, x = C.solver(C.CASES[name], 50.0)
    out.append(s.solve_flow(store=False, friction_fit=fit_flow)["h"])
item("(1) solve_flow divided", out)
net, s = BY.build("divided")
s.evolve(3, BY.YR)
item("(2) Beaver Y divided evolve", (s.z_t, s.z_f, s.h, s.b))
for fit, tag in ((None, "(3a)"), (10 / 3, "(3b)")):
    if mode == "nofit" and fit is not None:
        continue
    s, x = C.solver(C.CASES["F_backwater"], 200.0, "rough_debord")
    s.flow_parts = "two"
    o = s.solve_flow(stability_floor=None, friction_fit=fit, store=False)
    item(tag + " two-flow solve_flow", (o["h"], o["floodplain_share"]))
net, s = BY.build("two")
s.evolve(2, BY.YR)
item("(4) Beaver Y two-flow evolve", (s.z_t, s.z_f, s.h, s.b, s._sig))
print("all %s" % total.hexdigest())
