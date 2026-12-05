"""
A tributary brought back: network of parts_table.py; two steps of 20 yr on, two
with tributary 1 at f times its discharge (the trunk carrying the sum), then
tributary 1 back to its whole discharge for one step of length dt (20 yr or
1 yr). Printed: f, dt [yr], whether the step went through (no exception) and
every accepted part converged, parts, failed solves, Newton iterations summed
over every solve of the step, smallest part [s], wall time [s]; or the error.

An optional fourth argument puts in a start candidate of start_candidates.py
(last, scaled, flow, both) for every change of discharge; without it the
solver's own start is used. With the environment variable FLOOR set, the
solver is built with stability_floor=FLOOR (the margin mu of the floor on the
step's stability quantity; default None).

    PYTHONPATH=<src>:. python return_table.py <form> <f> <dt_yr> [<candidate>]
"""
import os
import sys
import time
import warnings

import zero_discharge_check as Z
import parts_table as P
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

form, f, dt_yr = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
warnings.simplefilter("ignore")
net = Z.network()
floor = float(os.environ["FLOOR"]) if os.environ.get("FLOOR") else None
s = EvolvingChannelSolver(net, Z.GRAVEL, Xi=0.1, k_w=Z.K_W, hydraulics_form=form,
                          stability_floor=floor)
s.evolve(2, Z.DT)
if len(sys.argv) > 4:
    import start_candidates
    start_candidates.install(s, sys.argv[4], {})
Z.set_trib(net, f)
s.evolve(2, Z.DT)
Z.set_trib(net, 1.0)
tally = P.counting(s)
tally.update(iters=0, fail=0)
t0 = time.time()
with warnings.catch_warnings(record=True) as w:
    warnings.simplefilter("always")
    try:
        s.evolve(1, dt_yr * Z.YR)
        under = any("did not converge" in str(x.message) for x in w)
        print("form %s  floor %s  f %-6g dt %4g yr  start %s  converged %-5s parts %3d  fail %3d  iters %5d  "
              "smallest part %.3g s  %.1f s" % (
                  form, floor, f, dt_yr, sys.argv[4] if len(sys.argv) > 4 else "own", not under, s.last_substeps, tally["fail"], tally["iters"],
                  min(s.last_substep_lengths), time.time() - t0))
    except RuntimeError as e:
        print("form %s  floor %s  f %-6g dt %4g yr  start %s  FAILED  fail %3d  iters %5d  %.1f s: %s" % (
            form, floor, f, dt_yr, sys.argv[4] if len(sys.argv) > 4 else "own", tally["fail"], tally["iters"], time.time() - t0, str(e)[:200]))
