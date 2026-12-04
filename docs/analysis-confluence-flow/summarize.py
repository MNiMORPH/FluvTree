"""
Summary of matrix_results.csv (written by matrix.py).

Inputs: matrix_results.csv, one row per run and reach (0, 1 tributaries; 2
trunk). Case names: <tributary 1>+<tributary 2>><trunk>_<ratio>, regimes sub
(normal-flow Froude 0.5), sup (1.3), ms (0.5 then 1.3 from the reach's
midpoint), sm (1.3 then 0.5); ratio 1:1 (100 + 100 m3/s, widths 100 + 100 m)
or 4:1 (160 + 40 m3/s, widths 100 + 100 m); trunk 200 m3/s in 200 m.
Options: floor+fit = _energy_floor 0.1, _friction_fit 10/3, _outlet_fit True;
defaults = all three off.

Columns of the run table:
  conv   both starts (A: normal depth at the local bed slope; B: 1.3 times A)
         converged (tol 1e-9 m, 200 Newton iterations): "yes", or which failed
  dAB    largest |h_A - h_B| over all nodes [m]
  far    largest relative depth error |h_A - h_ref| / h_ref over far nodes
         (more than 500 m from the junction, the reach's slope break and every
         jump of the reference in that reach), the largest of the three
         reaches, and which reach (t1, t2, m)
  all    the same over all nodes, and the x [m] where it is
Counts use the single-reach suite's far tolerances (tests/test_fixed_channel_
flow.py: 0.05, 0.03, 0.01 on 1,000, 100, 10 m) and "one answer" = both
converged and dAB < 1e-6 m (the suite's). These are that suite's numbers,
used here unchanged; not tuned to this matrix.

Run: python docs/analysis-confluence-flow/summarize.py [filter]
"""
import csv
import os
import sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
TOL = {"1000": 0.05, "100": 0.03, "10": 0.01}
RN = {"0": "t1", "1": "t2", "2": "m"}
rows = defaultdict(list)
with open(os.path.join(HERE, "matrix_results.csv")) as f:
    for r in csv.DictReader(f):
        rows[(r["case"], r["opt"], r["dx"])].append(r)

filt = sys.argv[1] if len(sys.argv) > 1 else None
print(__doc__)
runs = []
for (case, opt, dx), rs in rows.items():
    okA, okB = rs[0]["okA"] == "True", rs[0]["okB"] == "True"
    dAB = max(float(r["dAB"]) for r in rs)
    far = max(rs, key=lambda r: float(r["err_far"]))
    al = max(rs, key=lambda r: float(r["err_all"]))
    one = okA and okB and dAB < 1e-6
    runs.append(dict(case=case, opt=opt, dx=dx, okA=okA, okB=okB, dAB=dAB, one=one,
                     far=float(far["err_far"]), far_r=RN[far["reach"]], all=float(al["err_all"]),
                     all_r=RN[al["reach"]], all_x=al["where_all"],
                     good=one and float(far["err_far"]) < TOL[dx]))

print("Counts: runs that reach one answer / of those, far error within the suite's tolerance / runs")
for opt in ("floor+fit", "defaults"):
    for ratio in ("1:1", "4:1"):
        line = []
        for dx in ("1000", "100", "10"):
            sel = [r for r in runs if r["opt"] == opt and r["dx"] == dx and r["case"].endswith(ratio)]
            line.append("dx %4s: %2d / %2d / %2d" % (dx, sum(r["one"] for r in sel),
                                                     sum(r["good"] for r in sel), len(sel)))
        print("  %-9s %s  %s" % (opt, ratio, "   ".join(line)))

print("\nRun table (sorted by case, option, spacing)")
print("%-16s %-9s %5s %-8s %9s %13s %18s" % ("case", "opt", "dx", "conv", "dAB", "far (reach)",
                                              "all (reach, x)"))
order = {"1000": 0, "100": 1, "10": 2}
for r in sorted(runs, key=lambda r: (r["case"][-3:], r["case"], r["opt"], order[r["dx"]])):
    if filt and filt not in r["case"] + r["opt"]:
        continue
    conv = "yes" if r["okA"] and r["okB"] else ("A" if not r["okA"] else "") + ("B" if not r["okB"] else "") + " fail"
    print("%-16s %-9s %5s %-8s %9.1e %9.4f (%s) %8.4f (%s, %s)%s" % (
        r["case"], r["opt"], r["dx"], conv, r["dAB"], r["far"], r["far_r"], r["all"], r["all_r"],
        r["all_x"], "" if r["good"] else "  <-"))

# Compact table of the combinations asked for (2026-12-04 task list), both ratios.
COMPACT = ["sub+sub>sub", "sub+sup>sub", "sub+sup>sup", "sup+sup>sub", "sup+sup>sup", "sub+sub>sup",
           "ms+sub>sub", "ms+sup>sub", "ms+ms>sub", "sm+sub>sub", "sm+sup>sub", "sm+sm>sub",
           "ms+sub>sup", "sm+sub>sup", "sub+sub>ms", "sub+sub>sm", "sup+sup>sm"]
print("\nCompact table. floor+fit: far / all-node error at 1,000 | 100 | 10 m (every run here reached")
print("one answer from both starts unless marked '!'); defaults: one answer (Y/N) at 1,000 / 100 / 10 m")
print("followed by + where the far error is also within the suite's tolerance, - where not.")
by = {(r["case"], r["opt"], r["dx"]): r for r in runs}
print("%-16s %-48s %s" % ("case", "floor+fit far / all", "defaults"))
for ratio in ("1:1", "4:1"):
    for c in COMPACT:
        name = c + "_" + ratio
        ff = []
        for dx in ("1000", "100", "10"):
            r = by[(name, "floor+fit", dx)]
            ff.append("%.4f/%.3f%s" % (r["far"], r["all"], "" if r["one"] else "!"))
        df = "".join(("Y" if by[(name, "defaults", dx)]["one"] else "N")
                     + ("+" if by[(name, "defaults", dx)]["good"] else "-") + " "
                     for dx in ("1000", "100", "10"))
        print("%-16s %-48s %s" % (name, " | ".join(ff), df))
