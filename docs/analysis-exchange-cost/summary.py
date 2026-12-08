"""Counts from measure.out, by rows (old, new) and case: solves, converged, roots with max phi > 1 over
the wet nodes, roots with the water surface at a last node more than 0.1 mm below the level it drains to,
and roots with the good split at the creek's last node (phi there in [0, 1] and min Q_c >= 0).
Run: python summary.py < measure.out"""
import re, sys
from collections import defaultdict
c = defaultdict(lambda: [0, 0, 0, 0, 0])
case = None
for line in sys.stdin:
    m = re.match(r"=== (\w+), base level \+([\d.]+) m", line)
    if m:
        case = "%s +%s" % m.groups()
        continue
    m = re.match(r"    (old|new) (\S+(?: \S+)?)\s+(.*)", line)
    if not m or "no old root" in line:
        continue
    rows, start, rest = m.groups()
    k = c[(rows, case)]
    k[0] += 1
    if rest.startswith("FAILED"):
        continue
    k[1] += 1
    mx = float(re.search(r"max phi ([-\d.]+)", rest).group(1))
    mq = float(re.search(r"min Qc ([-+\d.]+)", rest).group(1))
    below = any(float(v) < -0.0001 for v in re.findall(r"ws\d+-lvl ([-+\d.]+)", rest))
    k[2] += mx > 1
    k[3] += below
    k[4] += (mx <= 1 and mq >= 0 and not below)
print("%-14s %-4s %6s %9s %8s %10s %6s" % ("case", "rows", "solves", "converged", "phi > 1", "ws < level", "clean"))
tot = defaultdict(lambda: [0] * 5)
for (rows, case), k in sorted(c.items(), key=lambda kv: (kv[0][1], kv[0][0] == "new")):
    print("%-14s %-4s %6d %9d %8d %10d %6d" % (case, rows, *k))
    for j in range(5):
        tot[rows][j] += k[j]
for rows in ("old", "new"):
    print("%-14s %-4s %6d %9d %8d %10d %6d" % ("all", rows, *tot[rows]))
