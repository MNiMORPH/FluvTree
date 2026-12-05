"""
Where the overflow of ``exp`` in ``_width_relaxation`` comes from. Network and
steps of parts_table.py (two steps of 20 yr on, then six with tributary 1 at f
times its discharge). Under numpy's errstate(over="call") the callback reads
the locals of ``_width_relaxation`` at the event (k, the part of the
relaxation; gap = b_eq - x [m]; g, the rate dbdt at x [m/s]; arg = (dt / m) g /
gap; and whether the cell's value is kept by the ``np.where`` that follows:
moving & (gap != 0) & (arg > 0)), for the cells with arg < -700 (exp(-arg)
overflows double precision above 709.78).

Printed: number of events; for the first five, k, the cells with arg < -700
(count), and for those cells: the smallest arg, |gap| / b_eq, |g| [m/s],
whether any is kept, and the sign of g against the sign of g0 (the rate at the
start of the step); then a summary over every event. The run stops after the first step
with an event.

    PYTHONPATH=<src>:. python overflow_diag.py <form> <f>
"""
import sys
import traceback
import warnings

import numpy as np

import zero_discharge_check as Z
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

form, f = sys.argv[1], float(sys.argv[2])
warnings.simplefilter("ignore")
records = []


def log(kind, flag):
    frame = sys._getframe()
    while frame is not None and frame.f_code.co_name != "_width_relaxation":
        frame = frame.f_back
    if frame is None:
        records.append(("outside _width_relaxation", traceback.extract_stack()[-2]))
        return
    L = frame.f_locals
    if "arg" not in L:
        records.append(("elsewhere in _width_relaxation", frame.f_lineno))
        return
    arg, gap, g, g0, beq = L["arg"], L["gap"], L["g"], L["g0"], L["b_eq"]
    bad = arg < -700
    kept = L["moving"] & (gap != 0) & (arg > 0)
    records.append(dict(k=L["k"], n=int(bad.sum()), argmin=float(arg[bad].min()),
                        gap=np.abs(gap[bad]) / beq[bad], g=np.abs(g[bad]),
                        kept=bool(np.any(kept & bad)),
                        flipped=int(np.sum(np.sign(g[bad]) != np.sign(g0[bad]))),
                        line=frame.f_lineno))


print(__doc__)
net = Z.network()
s = EvolvingChannelSolver(net, Z.GRAVEL, Xi=0.1, k_w=Z.K_W, hydraulics_form=form)
s.evolve(2, Z.DT)
Z.set_trib(net, f)
old = np.seterrcall(log)
with np.errstate(over="call"):
    for k in range(6):
        try:
            s.evolve(1, Z.DT)
        except RuntimeError as e:
            print("step %d after the change stopped: %s" % (k + 1, str(e)[:120]))
            break
        if records:
            print("events in step %d after the change; no further steps run" % (k + 1))
            break
np.seterrcall(old)
print("form %s, f = %g: %d overflow events" % (form, f, len(records)))
for r in records[:5]:
    if isinstance(r, tuple):
        print("  ", r)
        continue
    print("  line %d k %d: %d cells arg < -700, smallest arg %.3g; |gap|/b_eq %.2e to %.2e; "
          "|g| %.2e to %.2e m/s; kept %s; sign of g against g0 flipped in %d"
          % (r["line"], r["k"], r["n"], r["argmin"], r["gap"].min(), r["gap"].max(),
             r["g"].min(), r["g"].max(), r["kept"], r["flipped"]))
dicts = [r for r in records if isinstance(r, dict)]
if dicts:
    print("summary: events at k = 0: %d; any kept: %s; cells flipped / cells: %d / %d; "
          "largest |gap|/b_eq %.2e; smallest arg %.3g"
          % (sum(r["k"] == 0 for r in dicts), any(r["kept"] for r in dicts),
             sum(r["flipped"] for r in dicts), sum(r["n"] for r in dicts),
             max(r["gap"].max() for r in dicts), min(r["argmin"] for r in dicts)))
print("others:", [r for r in records if isinstance(r, tuple)][:5])
