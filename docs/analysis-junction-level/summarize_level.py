"""
Summary of matrix_level_results.csv (written by matrix_level.py).

(1) Default unchanged: every row of the energy rule (junction="energy",
    floor+fit and defaults, against the energy-rule reference) against the
    same row of docs/analysis-confluence-flow/matrix_results.csv (written
    before this work, at HEAD ea4712b): how many rows have every field
    identical as written, and the largest difference of each number.
(2) Counts, as summarize.py there: runs that reach one answer (both starts
    converge, |h_A - h_B| < 1e-6 m) / of those, far error within the
    single-reach suite's tolerance (0.05, 0.03, 0.01 on 1,000, 100, 10 m) /
    runs; and the largest far and all-node relative depth errors (with where
    the all-node one is) over the runs that reached one answer. Lines:
      energy rule vs energy-rule reference (before),
      level rule vs stage-rule reference (after),
      level rule vs energy-rule reference (the same solves).
    The references are confluence_cases.network_reference, 2-m nodes: NOT an
    outside model.
(3) Compact table, 4:1: far / all-node error at 1,000 | 100 | 10 m, energy
    rule against the energy reference, level rule against the stage reference.

Run: python docs/analysis-junction-level/summarize_level.py
"""
import csv
import os
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
OLD = os.path.join(HERE, "..", "analysis-confluence-flow", "matrix_results.csv")
TOL = {"1000": 0.05, "100": 0.03, "10": 0.01}
RN = {"0": "t1", "1": "t2", "2": "m"}
print(__doc__)

new = list(csv.DictReader(open(os.path.join(HERE, "matrix_level_results.csv"))))
old = {(r["case"], r["dx"], r["opt"], r["reach"]): r for r in csv.DictReader(open(OLD))}

# (1)
same, n, big = 0, 0, defaultdict(float)
for r in new:
    if r["rule"] != "energy":
        continue
    o = old[(r["case"], r["dx"], r["opt"], r["reach"])]
    n += 1
    keys = ("okA", "okB", "dAB", "err_all", "where_all", "err_far", "nfar")
    same += all(r[k] == o[k] for k in keys)
    for k in ("dAB", "err_all", "err_far"):
        a, b = float(r[k]), float(o[k])
        if a == a and b == b:
            big[k] = max(big[k], abs(a - b))
    for k in ("okA", "okB"):
        big[k] += r[k] != o[k]
print("(1) energy rule now against matrix_results.csv: %d of %d rows identical in every field; "
      "largest |difference| dAB %.1e, err_all %.1e, err_far %.1e; convergence flags that differ %d, %d"
      % (same, n, big["dAB"], big["err_all"], big["err_far"], big["okA"], big["okB"]))

# (2)
runs = defaultdict(list)
for r in new:
    runs[(r["rule"], r["ref"], r["opt"], r["case"], r["dx"])].append(r)
summary = {}
for key, rs in runs.items():
    okA, okB = rs[0]["okA"] == "True", rs[0]["okB"] == "True"
    dAB = max(float(r["dAB"]) for r in rs)
    far = max(rs, key=lambda r: float(r["err_far"]))
    al = max(rs, key=lambda r: float(r["err_all"]))
    one = okA and okB and dAB < 1e-6
    summary[key] = dict(one=one, far=float(far["err_far"]), far_r=RN[far["reach"]],
                        all=float(al["err_all"]), all_r=RN[al["reach"]], all_x=al["where_all"],
                        good=one and float(far["err_far"]) < TOL[key[4]])
print("\n(2) Counts: one answer / far within tolerance / runs; largest far, largest all-node "
      "(reach, x) over runs with one answer")
for rule, ref, opt in (("energy", "energy", "floor+fit"), ("level", "stage", "floor+fit"),
                       ("level", "energy", "floor+fit"), ("energy", "energy", "defaults")):
    for ratio in ("1:1", "4:1"):
        parts = []
        for dx in ("1000", "100", "10"):
            sel = [v for k, v in summary.items() if k[:3] == (rule, ref, opt) and k[4] == dx
                   and k[3].endswith(ratio)]
            ones = [v for v in sel if v["one"]]
            wf = max(ones, key=lambda v: v["far"]) if ones else None
            wa = max(ones, key=lambda v: v["all"]) if ones else None
            parts.append("dx %4s: %2d/%2d/%2d far %.4f all %.4f (%s, %s)" % (
                dx, len(ones), sum(v["good"] for v in sel), len(sel),
                wf["far"] if wf else float("nan"), wa["all"] if wa else float("nan"),
                wa["all_r"] if wa else "-", wa["all_x"] if wa else "-"))
        print("  %-6s vs %-6s %-9s %s  %s" % (rule, ref, opt, ratio, " | ".join(parts)))

# (3)
COMPACT = ["sub+sub>sub", "sub+sup>sub", "sub+sup>sup", "sup+sup>sub", "sup+sup>sup", "sub+sub>sup",
           "ms+sub>sub", "ms+sup>sub", "ms+ms>sub", "sm+sub>sub", "sm+sup>sub", "sm+sm>sub",
           "ms+sub>sup", "sm+sub>sup", "sub+sub>ms", "sub+sub>sm", "sup+sup>sm"]
print("\n(3) 4:1, floor+fit, far/all at 1,000 | 100 | 10 m ('!': not one answer)")
print("%-16s %-44s %s" % ("case", "energy rule vs energy reference", "level rule vs stage reference"))
for c in COMPACT:
    name = c + "_4:1"
    cols = []
    for rule, ref in (("energy", "energy"), ("level", "stage")):
        cols.append(" | ".join("%.4f/%.3f%s" % (summary[(rule, ref, "floor+fit", name, dx)]["far"],
                                                summary[(rule, ref, "floor+fit", name, dx)]["all"],
                                                "" if summary[(rule, ref, "floor+fit", name, dx)]["one"]
                                                else "!") for dx in ("1000", "100", "10")))
    print("%-16s %-44s %s" % (name, cols[0], cols[1]))
