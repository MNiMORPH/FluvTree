"""The totals of every harness output (measure_r*.out) by the exchange-cost summary (old: the cost off,
new: on): solves, converged, max phi > 1, a last water surface below its level, clean.
Run from this folder: python table.py"""
import glob, subprocess, sys
print("%-34s %-4s %6s %9s %8s %10s %6s" % ("file", "rows", "solves", "converged", "phi > 1", "ws < level", "clean"))
for f in sorted(glob.glob("measure_r*.out")):
    out = subprocess.run([sys.executable, "../analysis-exchange-cost/summary.py"], stdin=open(f),
                         capture_output=True, text=True).stdout
    for line in out.splitlines():
        if line.startswith("all"):
            k = line.split()
            if int(k[2]) > 0:
                print("%-34s %-4s %6s %9s %8s %10s %6s" % (f, *k[1:]))
