"""Per mode (weight), the new rows (cost on) of each harness output: solves, converged, max phi > 1,
a last water surface below its level, clean (the criteria of docs/analysis-exchange-cost/summary.py).
Run from this folder: python mode_table.py [rows: new|old]"""
import glob, re, sys
from collections import defaultdict
ROWS = sys.argv[1] if len(sys.argv) > 1 else "new"
print("%-34s %-24s %6s %9s %8s %10s %6s" % ("file", "mode", "solves", "converged", "phi > 1", "ws < level", "clean"))
for f in sorted(glob.glob("measure_r*.out")):
    c = defaultdict(lambda: [0] * 5)
    mode = None
    for line in open(f):
        m = re.match(r"  -- (.*)", line)
        if m:
            mode = m.group(1).strip()
            continue
        m = re.match(r"    (old|new) (\S+(?: \S+)?)\s+(.*)", line)
        if not m or "no old root" in line or m.group(1) != ROWS:
            continue
        rest = m.group(3)
        k = c[mode]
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
    for mode, k in c.items():
        print("%-34s %-24s %6d %9d %8d %10d %6d" % (f, mode, *k))
