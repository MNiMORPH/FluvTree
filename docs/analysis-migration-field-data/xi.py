#!/usr/bin/env python3
"""Xi (Wickert et al., 2013, Eq. 29) for every row of rivers.csv that allows it.

    P_mig = Xi * Q_s / ((1 - lambda_p) * b * h)
=>  Xi    = P_mig * (1 - lambda_p) * b * h / Q_s

with annual-mean quantities:
    P_mig     migration_rate_m_per_yr        [m/yr]
    b         width_m                        [m]
    h         depth_m                        [m]
    Q_s       bedload_m3_per_yr_solid        [m^3 of solid grains per yr]
    lambda_p  lambda_p_used (0.35 unless the source gives a porosity)

Check against the paper: its Table 2 lists Xi = P / q_s with q_s = Q_s/(b h) and
no separate (1 - lambda_p) factor, i.e. the tabulated Q_s acts as a bulk
(deposit) volume rate.  Q_s,solid = (1 - lambda_p) Q_s,bulk makes the formula
above identical to the tabulated one.  LAB reproduces Table 2 as that check.

Three values are printed per row, each labeled:
    Xi_bed       Q_s = bedload (or bed-material load) column only
    Xi_bed+susp  Q_s = bedload + suspended load, where both are recorded
    Xi_susp_only Q_s = suspended load only, where no bedload number exists
The suspended load is read from the token 'SUSP_M3_SOLID_PER_YR=<number>' at the
start of the suspended_load_note cell; what that load is (all suspended sediment,
or suspended sand only) is said in the rest of that cell and echoed here.

usage:  xi.py            print the table
        xi.py --write    also write Xi_bed into the Xi column of rivers.csv
"""
import csv
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
CSV = os.path.join(HERE, "rivers.csv")
LAMBDA_DEFAULT = 0.35

# Wickert et al. (2013), Table 2: name, b [m], h [m], Q_s [m3/hr], P [m/hr], Xi as tabulated
LAB = [
    ("XES02-SS", 0.39, 0.005, 0.01822, 0.9927, 0.11),
    ("XES02-SF", 0.44, 0.009, 0.01822, 1.0874, 0.24),
    ("XES02-SR", 0.50, 0.008, 0.01822, 1.1470, 0.25),
    ("XES02-RF", 0.29, 0.017, 0.01822, 0.6297, 0.17),
    ("XES02-RR", 0.52, 0.004, 0.01822, 0.9395, 0.11),
    ("DB03-1", 0.14, 0.006, 0.03600, 2.7114, 0.06),
    ("DB03-2", 0.47, 0.003, 0.00018, 0.0283, 0.22),
    ("BV-1", 0.34, 0.012, 0.00619, 1.5554, 1.02),
    ("BV-2", 0.44, 0.033, 0.00334, 0.0893, 0.39),
]


def num(s):
    try:
        return float(s)
    except (TypeError, ValueError):
        return None


def xi(p, lam, b, h, qs):
    return p * (1.0 - lam) * b * h / qs


def fmt(x):
    return "%.3g" % x if x is not None else "-"


def main():
    write = "--write" in sys.argv
    print("INPUT FILE: %s (role: one row per river reach and period; all numbers and their sources)" % CSV)
    print("FORMULA: Xi = P_mig [m/yr] * (1 - lambda_p) * b [m] * h [m] / Q_s [m3 solid/yr]")
    print("PARAMETER: lambda_p = %.2f by default (task instruction); a row may override it in lambda_p_used" % LAMBDA_DEFAULT)
    print("MASK: a row gets Xi_bed only if migration, width, depth and bedload are all numeric; no row is dropped for any other reason")
    print()
    print("CHECK against Wickert et al. (2013) Table 2 (laboratory): Xi = P*b*h/Q_s with Q_s as tabulated (bulk)")
    print("  %-9s %6s %6s %9s %8s %8s %8s" % ("run", "b", "h", "Q_s", "P", "Xi_calc", "Xi_tab"))
    for name, b, h, qs, p, xt in LAB:
        print("  %-9s %6.2f %6.3f %9.5f %8.4f %8.3f %8.2f" % (name, b, h, qs, p, p * b * h / qs, xt))
    print("  laboratory range as tabulated: %.2f to %.2f" % (min(r[5] for r in LAB), max(r[5] for r in LAB)))
    print()

    with open(CSV, newline="") as f:
        rd = csv.DictReader(f)
        cols = rd.fieldnames
        rows = list(rd)
    print("ROWS READ: %d" % len(rows))
    n_bed = n_any = 0
    for i, r in enumerate(rows, 1):
        p, b, h, qb = (num(r[k]) for k in ("migration_rate_m_per_yr", "width_m", "depth_m", "bedload_m3_per_yr_solid"))
        lam = num(r["lambda_p_used"])
        lam_src = "row"
        if lam is None:
            lam, lam_src = LAMBDA_DEFAULT, "default"
        m = re.match(r"\s*SUSP_M3_SOLID_PER_YR=([0-9.eE+]+)", r["suspended_load_note"] or "")
        qsus = float(m.group(1)) if m else None
        geom = None not in (p, b, h)
        xb = xi(p, lam, b, h, qb) if geom and qb else None
        xt = xi(p, lam, b, h, qb + qsus) if geom and qb and qsus else None
        xs = xi(p, lam, b, h, qsus) if geom and qsus and not qb else None
        n_bed += xb is not None
        n_any += (xb is not None) or (xs is not None)
        print("-" * 100)
        print("[%d] %s | %s" % (i, r["river"], r["reach"]))
        print("    planform: %s" % r["planform"])
        print("    P_mig = %s m/yr   (%s; period %s)" % (r["migration_rate_m_per_yr"] or "-", (r["migration_metric"] or "-")[:140], r["period_migration"] or "-"))
        print("    b = %s m   (%s)" % (r["width_m"] or "-", (r["width_definition"] or "-")[:140]))
        print("    h = %s m   (%s)" % (r["depth_m"] or "-", (r["depth_definition"] or "-")[:140]))
        print("    Q_s bed = %s m3 solid/yr   (%s; period %s)" % (r["bedload_m3_per_yr_solid"] or "-", (r["bedload_method"] or "-")[:140], r["period_sediment"] or "-"))
        print("    Q_s suspended = %s m3 solid/yr   (%s)" % (fmt(qsus), (r["suspended_load_note"] or "-")[:160]))
        print("    lambda_p = %.2f (%s)" % (lam, lam_src))
        print("    status: %s" % r["status"][:160])
        print("    Xi_bed = %s    Xi_bed+susp = %s    Xi_susp_only = %s" % (fmt(xb), fmt(xt), fmt(xs)))
        if xb is None and xs is None:
            miss = [k for k, v in (("migration", p), ("width", b), ("depth", h), ("bedload or suspended load", qb or qsus)) if not v]
            print("    no Xi: missing %s" % ", ".join(miss))
        r["Xi"] = ("%.3g" % xb) if xb is not None else ""
    print("-" * 100)
    print("ROWS WITH Xi_bed: %d of %d;  rows with any Xi: %d" % (n_bed, len(rows), n_any))
    print()
    print("SUMMARY (same numbers as above)")
    print("%-18s %-34s %7s %7s %6s %10s %8s %12s %12s" % ("river", "reach", "P m/yr", "b m", "h m", "Qs_bed", "Xi_bed", "Xi_bed+susp", "Xi_susp_only"))
    for r in rows:
        p, b, h, qb = (num(r[k]) for k in ("migration_rate_m_per_yr", "width_m", "depth_m", "bedload_m3_per_yr_solid"))
        lam = num(r["lambda_p_used"]) or LAMBDA_DEFAULT
        m = re.match(r"\s*SUSP_M3_SOLID_PER_YR=([0-9.eE+]+)", r["suspended_load_note"] or "")
        qsus = float(m.group(1)) if m else None
        geom = None not in (p, b, h)
        xb = xi(p, lam, b, h, qb) if geom and qb else None
        xt = xi(p, lam, b, h, qb + qsus) if geom and qb and qsus else None
        xs = xi(p, lam, b, h, qsus) if geom and qsus and not qb else None
        print("%-18s %-34s %7s %7s %6s %10s %8s %12s %12s" % (r["river"][:18], r["reach"][:34], fmt(p), fmt(b), fmt(h), fmt(qb), fmt(xb), fmt(xt), fmt(xs)))
    if write:
        with open(CSV, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=cols, quoting=csv.QUOTE_MINIMAL)
            w.writeheader()
            w.writerows(rows)
        print("\nXi column of rivers.csv rewritten from Xi_bed.")


if __name__ == "__main__":
    main()
