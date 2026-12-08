#!/usr/bin/env python3
"""Derived numbers quoted in REPORT.md, printed with their definitions.

Input: rivers.csv (role: the database).  Nothing is filtered: every row with
Xi is listed.  Columns printed:
    Xi          Xi column of rivers.csv (written by xi.py --write)
    bed_share   bedload_m3_per_yr_solid / (bedload + SUSP_M3_SOLID_PER_YR), where a suspended load is recorded
    b/h         width_m / depth_m
    P/b         migration_rate_m_per_yr / width_m  [channel widths per year]
    T_b         b / P  [years to migrate one width]
Geometric number after Neill (1971), Xi_geom = b / L with L a half meander
wavelength or the spacing of deposition zones, only where a source gives L
(entered below with its source).
"""
import csv, os, re
HERE = os.path.dirname(os.path.abspath(__file__))
L_SRC = {  # river key -> (L in m, source)
    "Sacramento": (1036.0, "mean half wavelength, Larsen (2010) Table 1"),
    "Fraser": (2800.0, "spacing of major deposition zones, Church et al. (1990) p. 49"),
}
rows = list(csv.DictReader(open(os.path.join(HERE, "rivers.csv"), newline="")))
print("%-28s %-30s %8s %9s %7s %9s %7s %9s  %s" % ("river", "reach", "Xi", "bed_share", "b/h", "P/b 1/yr", "T_b yr", "Xi_geom", "L and its source"))
for r in rows:
    if not r["Xi"]:
        continue
    p, b, h, qb = (float(r[k]) for k in ("migration_rate_m_per_yr", "width_m", "depth_m", "bedload_m3_per_yr_solid"))
    m = re.match(r"\s*SUSP_M3_SOLID_PER_YR=([0-9.eE+]+)", r["suspended_load_note"] or "")
    share = "%.4f" % (qb / (qb + float(m.group(1)))) if m else "-"
    g, gs = "-", ""
    for k, (L, s) in L_SRC.items():
        if k in r["river"]:
            g, gs = "%.2f" % (b / L), "L = %.0f m, %s" % (L, s)
    print("%-28s %-30s %8s %9s %7.0f %9.4f %7.0f %9s  %s" % (r["river"][:28], r["reach"][:30], r["Xi"], share, b / h, p / b, b / p, g, gs))
xs = sorted(float(r["Xi"]) for r in rows if r["Xi"])
print("\nrows with Xi: %d; min %.3g, median %.3g, max %.3g; rows inside the laboratory range 0.06-1.02: %d" % (
    len(xs), xs[0], xs[len(xs) // 2], xs[-1], sum(0.06 <= x <= 1.02 for x in xs)))
