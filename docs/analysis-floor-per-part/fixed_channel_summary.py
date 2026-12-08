"""Summary of fixed_channel.tsv: per method and fit, cases converged (of 108 =
36 cases x 3 spacings), and among the cases that converge under all three methods
of that fit, the largest and median far and all-node errors; then the cases
through and above critical flow (Froude >= 0.95 anywhere in the case's name, the
S, W ..._Fr1.x and F_break / F_jump cases) row by row.
Run: python fixed_channel_summary.py"""
import csv
import numpy as np
rows = list(csv.DictReader(open("fixed_channel.tsv"), delimiter="\t"))
M = ("divided_floor", "two_nofloor", "two_floor")
print(__doc__)
for fit in ("fit", "nofit"):
    print("== %s (%s)" % (fit, "kappa 10/3" if fit == "fit" else "weight 1/2"))
    by = {(r["case"], r["dx"], r["method"]): r for r in rows if r["fit"] == fit}
    keys = sorted({(r["case"], r["dx"]) for r in rows})
    common = [k for k in keys if all(by[k + (m,)]["converged"] == "True" for m in M)]
    for m in M:
        conv = sum(by[k + (m,)]["converged"] == "True" for k in keys)
        ef = np.array([float(by[k + (m,)]["err_far"]) for k in common])
        ea = np.array([float(by[k + (m,)]["err_all"]) for k in common])
        print("  %-14s converged %3d of %d; on the %d converged by all three: far max %.4f median %.2e; all max %.4f median %.2e" % (
            m, conv, len(keys), len(common), ef.max(), np.median(ef), ea.max(), np.median(ea)))
    for m in M:
        lost = [k for k in keys if by[k + (m,)]["converged"] != "True"]
        print("  %-14s not converged: %s" % (m, ", ".join("%s@%s" % k for k in lost) or "none"))
    print("  through and above critical flow (case, dx: converged / err_far / err_all for %s)" % ", ".join(M))
    crit = [k for k in keys if any(t in k[0] for t in ("Fr0.95", "Fr1.05", "Fr1.3", "Fr2", "S_", "Fr1.5", "F_break", "F_jump"))]
    for k in crit:
        cells = []
        for m in M:
            r = by[k + (m,)]
            cells.append("%s %s %s" % ("ok " if r["converged"] == "True" else "NO ", r["err_far"], r["err_all"]))
        print("   %-18s %5s | %s" % (k[0], k[1], " | ".join("%-26s" % c for c in cells)))
