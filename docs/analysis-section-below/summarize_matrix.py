"""
Summary of matrix_before.csv and matrix_after.csv (matrix_fade.py): the
level rule, floor + fit, before this work (6b1a714) and after (froude_fade_width 0).

(1) Counts per ratio and spacing: runs that reach one answer (both starts
    converge, |h_A - h_B| < 1e-6 m) / of those, far error within the
    single-reach suite's tolerance (0.05, 0.03, 0.01 on 1,000, 100, 10 m) /
    runs; largest far and all-node relative depth errors (reach, x [m]) over
    runs with one answer. Against the stage-rule reference (equal water
    surface, the tributary's section at the junction at no less than its
    critical depth) and the energy-rule reference. Neither is an outside
    model (docs/analysis-confluence-flow/confluence_cases.py).
(2) The named junction errors, before and after, stage-rule reference:
    depth of the reach's last node (trunk: first node) [m], solver and
    reference, and the reach's all-node error:
      F1  sub+sub>sup_4:1, 100 m, tributary 2 (0.4 m2/s above a steep trunk)
      F2  sup+sup>sup_4:1, 10 m, trunk's first node and tributary 1
      F3  sub+sub>sub_4:1, 10 m, tributary 1 (1.6 m2/s, the choke)
      shallow trunk  sub+sub>sup_4:1, 100 and 10 m, tributary 1 (the trunk,
          0.392 m, below its critical depth 0.639 m)

Run: python docs/analysis-section-below/summarize_matrix.py
"""
import csv
import os
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
TOL = {"1000": 0.05, "100": 0.03, "10": 0.01}
RN = {"0": "t1", "1": "t2", "2": "m"}
print(__doc__)
data = {lab: list(csv.DictReader(open(os.path.join(HERE, "matrix_%s.csv" % lab))))
        for lab in ("before", "after")}

print("(1)")
for ref in ("stage", "energy"):
    for lab in ("before", "after"):
        runs = defaultdict(list)
        for r in data[lab]:
            if r["ref"] == ref:
                runs[(r["case"], r["dx"])].append(r)
        for ratio in ("1:1", "4:1"):
            parts = []
            for dx in ("1000", "100", "10"):
                sel = [rs for (c, d), rs in runs.items() if d == dx and c.endswith(ratio)]
                one = [rs for rs in sel if rs[0]["okA"] == "True" and rs[0]["okB"] == "True"
                       and max(float(r["dAB"]) for r in rs) < 1e-6]
                good = sum(max(float(r["err_far"]) for r in rs) < TOL[dx] for rs in one)
                far = max((r for rs in one for r in rs), key=lambda r: float(r["err_far"]))
                al = max((r for rs in one for r in rs), key=lambda r: float(r["err_all"]))
                parts.append("dx %4s: %2d/%2d/%2d far %.4f all %.4f (%s, %s, %s)" % (
                    dx, len(one), good, len(sel), float(far["err_far"]), float(al["err_all"]),
                    al["case"], RN[al["reach"]], al["where_all"]))
            print("  vs %-6s %-6s %s  %s" % (ref, lab, ratio, " | ".join(parts)))

print("\n(2) stage-rule reference")
NAMED = [("F1", "sub+sub>sup_4:1", "100", "1"), ("F2", "sup+sup>sup_4:1", "10", "2"),
         ("F2", "sup+sup>sup_4:1", "10", "0"), ("F3", "sub+sub>sub_4:1", "10", "0"),
         ("shallow", "sub+sub>sup_4:1", "100", "0"), ("shallow", "sub+sub>sup_4:1", "10", "0"),
         ("shallow", "sub+sub>sup_4:1", "1000", "0")]
for name, case, dx, reach in NAMED:
    out = []
    for lab in ("before", "after"):
        r = [r for r in data[lab] if r["case"] == case and r["dx"] == dx and r["reach"] == reach
             and r["ref"] == "stage"][0]
        out.append("%s: end %s m (ref %s), all-node %.4f, far %.4f" % (
            lab, r["h_t"], r["h_ref_t"], float(r["err_all"]), float(r["err_far"])))
    print("  %-8s %-16s dx %4s %-2s | %s" % (name, case, dx, RN[reach], " | ".join(out)))
