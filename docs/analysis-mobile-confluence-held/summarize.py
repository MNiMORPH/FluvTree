"""
Tables from the ROW lines of runs/*.txt (mobile_confluence.py): one line per
run with how it ended, and the change of thalweg at the probe nodes on the
three cell sizes for each run that took all its steps.
Run: python docs/analysis-mobile-confluence-held/summarize.py
"""
import glob
import json
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
rows = []
for fn in sorted(glob.glob(os.path.join(HERE, "runs", "*.txt"))):
    for line in open(fn):
        if line.startswith("ROW "):
            rows.append(json.loads(line[4:]))
ORDER = ["eq", "sup+10", "sup-10", "supx2", "Qcut"]
rows.sort(key=lambda r: (r["ratio"], r["opts"], r["rule"], ORDER.index(r["run"]), -r["dx"]))


def ending(r):
    e = r["ending"]
    if e == "ran":
        return "ran"
    m = re.match(r"ChannelFilledError: .* at node (\d+) \(segment (\d+), its node (\d+)\), ([0-9.e+-]+) yr", e)
    if m:
        return "ChannelFilledError seg %s node %s, step %d at %s yr" % (m.group(2), m.group(3), r["steps"] + 1,
                                                                        m.group(4))
    return e[:110]


print("%-4s %-9s %-6s %-6s %5s %5s %5s %4s %11s %9s %-14s %11s %11s  %s" % (
    "case", "options", "rule", "run", "dx", "steps", "parts", "fail", "max dzt m", "H min m", "H min at",
    "dV m3", "sum(in-out)dt", "ended"))
for r in rows:
    print("%-4s %-9s %-6s %-6s %5g %2d/%-2d %5d %4d %+11.4e %9.4f %-14s %11.4e %11.4e  %s" % (
        r["ratio"], r["opts"], r["rule"], r["run"], r["dx"], r["steps"], r["of"], r["parts"], r["fail"],
        r["max_dzt"], r["H_min"], "s%d x%g" % tuple(r["H_min_at"]), r["dV"], r["net_flux_dt"], ending(r)))

print("\nChange of thalweg [m] at the node nearest x = 1500, 1900 (tributary 1) and 2100 m (trunk),")
print("runs that took all their steps (node x in brackets):")
for r in rows:
    if r["steps"] == r["of"]:
        print("%-4s %-9s %-6s %-6s %5g  %s" % (r["ratio"], r["opts"], r["rule"], r["run"], r["dx"],
                                               "  ".join("[%g] %+.4e" % tuple(p) for p in r["probes"])))
print("\nStart (per case): nodes, max Froude, Shields / critical min..max, banks min, nodes over bank")
seen = set()
for r in rows:
    k = (r["ratio"], r["dx"], r["rule"], r["opts"])
    if k in seen:
        continue
    seen.add(k)
    s = r["start"]
    print("%-4s %5g %-6s %-9s nodes %4d Fr %.3f ratio %.4f..%.4f H %.4f overbank %d supply %s" % (
        k + (s["nodes"], s["Fr_max"], s["shields_ratio_min"], s["shields_ratio_max"], s["H_min"],
             s["overbank"], r["supply"])))
