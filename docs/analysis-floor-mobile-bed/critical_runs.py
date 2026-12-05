"""
A4. Mobile-bed runs through and above critical flow with long steps, on
1,000-, 100- and 10-m nodes, under the defaults and with both options
(stability_floor 0.1, friction_fit 10/3).

Cases (steep_cases.py here), each a reach of 10 km, NT steps of 1 yr:
  held-up-inc    held width, Froude 1.3 throughout, supply 0.8 (incising)
  held-up-agg    the same, supply 1.25 (aggrading)
  held-break     held width, Froude 0.7 above 5 km, 1.3 below (mild to steep),
                 supply 1 (of the head's own load)
  held-jump      held width, Froude 1.3 above 5 km, 0.7 below (steep to mild:
                 a jump), supply 1
  held-jump-deep the jump with banks 30 m high (those of the fixed-channel
                 suite): with banks of 1 m the held channel below the break fills
                 within 0.004 to 0.017 yr and the run stops, with and without
                 the options (a held channel is not erased)
  dyn-up-inc     cobble, width on its law, S 0.04 (Froude 1.37), supply 0.8
  dyn-up-agg     the same, supply 1.25
  dyn-jump       cobble, width on its law, S 0.04 above 5 km, 0.01 below,
                 supply 1
Normal flow at base level throughout.
For the held-width cases, the finite-volume solver (normal flow, the same
held channel, the same supply, its own step control off, the evolving
channel's parts) on the same nodes is the comparison: fair on the uniform
reaches (normal flow is the flow there away from the ends); on the break and
the jump it is not the flow within a backwater length or so of the change
(the backwater lengths are 5.7 m and 34 m), and the bed differs there by
construction.
Columns:
  ok       steps done / NT ("budget": stopped at BUDGET s after a step;
           "TimeoutError": stopped at BUDGET s inside a step; else the exception)
  parts    parts the steps were taken in
  fail     Newton solves that did not converge (each makes the part shorter)
  warn     warnings of supercritical flow
  wall     [s]
  dz_head  change of the thalweg at the head [m]
  dz_mid   the same at x = 5 km (the node at or just below)
  vs_fv    largest |change of the thalweg - finite volume's change of its
           bed| over the nodes [m] (held width only; the comparison of
           tests/test_mixed_regime_flow.py's incision at Froude 1.37)
  vs_10    largest |change of the thalweg - the 10-m run's| at this run's
           nodes [m] (same options)
Run: PYTHONPATH=src:tests:docs/analysis-floor-mobile-bed python docs/analysis-floor-mobile-bed/critical_runs.py [cases...]
Environment: FAST=1 installs table_fast.py's table (equal to the solver's,
table_check_output.txt) to save time; NT (default 10); BUDGET (default 900);
OPTS (a list of the options to run); ANCHOR=last (`_floor_anchor_rule`).
"""
import os, signal, sys, time, warnings
import numpy as np
from fluvtree.solvers.finite_volume import FiniteVolumeSolver
from test_dynamic_against_base import YR
import steep_cases as SC
import table_fast as TF

NT = int(os.environ.get("NT", 10))
BUDGET = float(os.environ.get("BUDGET", 900))
FAST = os.environ.get("FAST") == "1"
L = 10000.0
CASES = {"held-up-inc": ("held", "uniform", 0.8), "held-up-agg": ("held", "uniform", 1.25),
         "held-break": ("held", "break", 1.0), "held-jump": ("held", "jump", 1.0),
         "held-jump-deep": ("held", "jump", 1.0, 30.0),
         "dyn-up-inc": ("dynamic", "uniform", 0.8), "dyn-up-agg": ("dynamic", "uniform", 1.25),
         "dyn-jump": ("dynamic", "jump", 1.0)}
OPTS = {"none": {}, "both": dict(stability_floor=0.1, friction_fit=10.0 / 3.0)}
if os.environ.get("OPTS"):
    OPTS = {k: OPTS[k] for k in os.environ["OPTS"].split(",")}
ANCHOR = os.environ.get("ANCHOR")           # "last": the floor's offset zero at the depth before


def mean_bed(s):
    return s.z_t


def run(case, dx, opt):
    kind, shape, supply = CASES[case][:3]
    banks = CASES[case][3] if len(CASES[case]) > 3 else 1.0
    s, x = SC.make(kind, shape, dx, L, supply=supply, banks=banks, **OPTS[opt])
    if ANCHOR and opt != "none":
        s._floor_anchor_rule = ANCHOR
    if FAST and opt != "none":
        TF.install(s)
    z0 = mean_bed(s).copy()
    fails = [0]
    newton = s._newton

    def counted(*a):
        out = newton(*a)
        fails[0] += int(not out[4])
        return out
    s._newton = counted
    parts, done, note, lengths = 0, 0, "", []

    def out_of_time(*_):
        raise TimeoutError("over BUDGET inside a step")
    signal.signal(signal.SIGALRM, out_of_time)
    signal.alarm(int(BUDGET))
    t0 = time.perf_counter()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:
            for _ in range(NT):
                s.evolve(1, YR)
                parts += s.last_substeps
                lengths += list(s.last_substep_lengths)
                done += 1
                if time.perf_counter() - t0 > BUDGET:
                    note = "budget"
                    break
        except Exception as e:                    # noqa: BLE001 (recorded)
            note = type(e).__name__ + ": " + str(e)[:70]
    signal.alarm(0)
    wall = time.perf_counter() - t0
    warn = sum("supercritical" in str(w.message) for w in caught)
    out = dict(x=x, dz=mean_bed(s) - z0, parts=parts, fails=fails[0], warn=warn, wall=wall, done=done,
               note=note, lengths=lengths)
    if kind == "held" and done:
        fs, _ = SC.make(kind, shape, dx, L, supply=supply, banks=banks)
        nw = fs.network
        fv = FiniteVolumeSolver(nw, fs.closure)
        zf0 = np.asarray(nw.get_segment_field(0, "z")).copy()
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            for part in lengths:
                fv._zold2 = None
                fv.evolve(nt=1, dt=part, step_control=False)
        out["fv"] = np.asarray(nw.get_segment_field(0, "z")) - zf0
    return out


if __name__ == "__main__":
    print(__doc__)
    print("FAST=%s NT=%d BUDGET=%g" % (FAST, NT, BUDGET))
    print("%-12s %-5s %6s %-8s %6s %5s %5s %8s %9s %9s %9s %9s  %s" % (
        "case", "opt", "dx", "ok", "parts", "fail", "warn", "wall", "dz_head", "dz_mid", "vs_fv", "vs_10",
        "note"))
    for case in sys.argv[1:] or CASES:
        for opt in OPTS:
            res = {dx: run(case, dx, opt) for dx in (10.0, 100.0, 1000.0)}
            ref = res[10.0]
            for dx in (1000.0, 100.0, 10.0):
                r = res[dx]
                mid = int(np.searchsorted(r["x"], 0.5 * L))
                vs_fv = np.max(np.abs(r["dz"] - r["fv"])) if "fv" in r else np.nan
                same = np.isin(ref["x"], r["x"])
                vs_10 = (np.max(np.abs(r["dz"] - ref["dz"][same])) if ref["done"] == r["done"] == NT
                         else np.nan)
                print("%-12s %-5s %6g %3d/%-4d %6d %5d %5d %8.1f %9.4f %9.4f %9.4f %9.4f  %s" % (
                    case, opt, dx, r["done"], NT, r["parts"], r["fails"], r["warn"], r["wall"],
                    r["dz"][0], r["dz"][mid], vs_fv, vs_10, r["note"]), flush=True)
