"""The gravel fill case (analysis-energy-forms/fill_gravel.py: Xi 0.01, banks
0.07 yr, supply twice the initial load, steps of 1 yr) under the defaults, with
trial options of the solver set from the command line, to compare failed solves
at the same model year.
Arguments: transport law; years; budget [s]; then any number of name=value
(attributes of the solver, evaluated as Python).
Run: PYTHONPATH=../../src python fill_trial.py wong_parker_tapered 20 300 "_damped_rescue=(1e-6,1e-3,1)"
Environment: DT, the length of a step [yr] (default 1); BANK, bank_taper_exponent;
DX and LENGTH, cells of DX [m] on a reach of LENGTH [m] (default: 1,000 m on 100 km).
Printed at the end: the years reached, wall time [s], parts of steps taken,
failed solves (a solve that did not reach the tolerance; the part is then
shortened), with the count at given years, closings, steps found by a rescue
(``last_rescues``), channels erased to solve a part again (``last_forced``), the head's
floodplain elevation [m], and the count of solves accepted unconverged."""
import sys, time, warnings
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-stage2-benchmark')
from rivers import RIVERS, YR, net, k_w_for_widening_time
from fluvtree.closures.gravel import GravelClosure
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

import os
law, years, budget = sys.argv[1], int(sys.argv[2]), float(sys.argv[3])
DT = float(os.environ.get("DT", 1.0))           # length of a step [yr]
bank = float(os.environ["BANK"]) if os.environ.get("BANK") else None   # bank_taper_exponent
r = dict(RIVERS["gravel"])
if os.environ.get("DX"):                        # cells of DX [m] on a reach of LENGTH [m]
    r["X"] = np.arange(0.0, float(os.environ["LENGTH"]) + 1.0, float(os.environ["DX"]))
s = EvolvingChannelSolver(net(r, 2.0), GravelClosure(D=0.03, transport_law=law), Xi=0.01,
                          k_w=k_w_for_widening_time(r, 0.07), bank_taper_exponent=bank)
if bank: opts_env = ["bank_taper_exponent=%g" % bank]
else: opts_env = []
if DT != 1.0: opts_env.append("step %g yr" % DT)
if os.environ.get("DX"): opts_env.append("cells %s m on %s m" % (os.environ["DX"], os.environ["LENGTH"]))
opts = list(opts_env)
for a in sys.argv[4:]:
    k, v = a.split("=", 1)
    assert hasattr(s, k), k
    setattr(s, k, eval(v)); opts.append(a)
sec0 = s._section(s.h, s.z_f - s.z_t, s.b)
s._supply = np.where(s._supply > 0, 2.0 * (sec0["Qc"] + sec0["Qf"]), 0.0)
fails = [0]; orig = s._newton
def newton(*a, **k):
    out = orig(*a, **k)
    if not out[4]: fails[0] += 1
    return out
s._newton = newton
t0, parts, events, yr, rescues, loose = time.time(), 0, 0, 0, 0, 0
marks = []
with warnings.catch_warnings(record=True) as caught:
    warnings.simplefilter("always")
    while yr < years and time.time() - t0 < budget:
        for _ in range(int(round(1.0 / DT))):
            s.evolve(1, DT * YR); parts += s.last_substeps; events += s.last_events
        yr += 1
        if yr in (5, 10, 20, 40, 80, 150, 300):
            marks.append("%d yr: %d" % (yr, fails[0]))
loose = sum("under-converged" in str(w.message) for w in caught)
print("%s; %s: %d yr in %.0f s; parts %d; failed solves %d (%s); closings %d; rescued steps %d; channels closed to solve again %d; "
      "head floodplain %.4f m; accepted unconverged %d"
      % (law, " ".join(opts) or "defaults", yr, time.time() - t0, parts, fails[0], ", ".join(marks),
         events, getattr(s, "last_rescues", 0), getattr(s, "last_forced", 0), s.z_f[0], loose), flush=True)
