#!/usr/bin/env python3
"""Erosion rate near the database sites from the global data set of
Langhorst and Pavelsky (2023), 'Riverbank Erosion and Accretion from Landsat'
(REAL), Zenodo doi:10.5281/zenodo.7045021, file REAL_reach.dbf (128 MB, the
attribute table of REAL_reach.shp; it carries reach centroids x, y, so the
351 MB geometry file is not needed).

What the columns are (from the authors' code, Zenodo record 7045008,
EarthEngine/functions_migration.py and SCREAMinG_iterate.py, read in this
analysis; the paper itself could not be opened):
    reach_id   SWORD v09 reach identifier (rivers wider than 150 m only)
    x, y       reach centroid, degrees
    reach_len  SWORD reach length [m];  n_nodes_x  SWORD nodes in the reach
    n_nodes_y  nodes with erosion data
    EDiff      area that was land in year 1 and water in year 2 [m^2]
               (pixel count times pixel area), summed over the reach
    ERate      'erosion rate'; units not written in the record.  The check
               below shows ERate = EDiff / (length with data * years) to
               within a few percent, i.e. eroded area per unit channel
               length per year [m/yr], both banks and all channels summed.
    bestYear1, bestYear2   the two years compared

Selection (CHOICES of this analysis): reaches whose river_name contains NAME
and whose centroid lies within RADIUS_KM of the site point.  The site value is
sum(EDiff) / sum(n_nodes_y * node spacing * years).

usage: real_lookup.py /path/to/REAL_reach.dbf
"""
import math
import statistics
import struct
import sys

RADIUS_KM = 15.0

# name filter, label, lat, lon, source of the point
SITES = [
    ("Tanana", "Tanana River, E. Fairbanks reach", 64.752, -147.467,
     "Brown et al. (2020) Table 1 (site coordinate)"),
    ("Chippewa", "Chippewa River at Durand", 44.6310, -91.9713,
     "USGS-05369500 gauge geometry (usgs_depth_output.txt)"),
    ("Powder", "Powder River at Moorhead", 45.0572, -105.8784,
     "USGS-06324500 gauge geometry (usgs_depth_output.txt)"),
    ("Fraser", "Fraser River near Agassiz", 49.20, -121.78,
     "APPROXIMATE, typed by the analyst, not from a source"),
    ("Sacramento", "Sacramento River near Butte City", 39.46, -121.99,
     "APPROXIMATE, typed by the analyst, not from a source"),
    ("Minnesota", "Minnesota River near Jordan", 44.69, -93.64,
     "APPROXIMATE, typed by the analyst, not from a source"),
]
WANT = ("x", "y", "reach_id", "reach_len", "n_nodes_x", "n_nodes_y", "width_x", "width_y",
        "n_chan_mod", "slope", "river_name", "EDiff", "ERate", "ERate_max", "bestYear1", "bestYear2")


def read_dbf(path):
    with open(path, "rb") as f:
        h = f.read(32)
        n, hl, rl = struct.unpack("<IHH", h[4:12])
        fields = []
        while True:
            d = f.read(32)
            if d[0] == 0x0D:
                break
            fields.append((d[:11].split(b"\0")[0].decode(), chr(d[11]), d[16]))
        f.seek(hl)
        out = []
        for _ in range(n):
            rec, p, row = f.read(rl), 1, {}
            for name, t, ln in fields:
                if name in WANT:
                    s = rec[p:p + ln].decode("latin1").strip()
                    if t == "N":
                        try:
                            s = float(s)
                        except ValueError:
                            s = None
                    row[name] = s
                p += ln
            out.append(row)
    return out


def main():
    path = sys.argv[1]
    R = read_dbf(path)
    print("INPUT FILE: %s (role: reach attribute table of Langhorst and Pavelsky (2023), Zenodo 7045021)" % path)
    print("RECORDS: %d reaches; with ERate: %d" % (len(R), sum(r["ERate"] is not None for r in R)))
    print("PARAMETER: RADIUS_KM = %.0f (choice of this analysis)" % RADIUS_KM)
    print()
    # identity check on what ERate is
    ratios = []
    for r in R:
        if None in (r["ERate"], r["EDiff"], r["n_nodes_y"], r["n_nodes_x"], r["bestYear1"], r["bestYear2"]):
            continue
        dt = r["bestYear2"] - r["bestYear1"]
        if r["ERate"] <= 0.5 or r["n_nodes_y"] < 10 or dt <= 0 or r["n_nodes_x"] <= 0:
            continue
        spacing = r["reach_len"] / r["n_nodes_x"]
        ratios.append(r["ERate"] / (r["EDiff"] / (r["n_nodes_y"] * spacing * dt)))
    ratios.sort()
    n = len(ratios)
    print("CHECK of the meaning of ERate: ratio ERate / [EDiff / (n_nodes_y * (reach_len/n_nodes_x) * (bestYear2 - bestYear1))]")
    print("  mask: reaches with ERate > 0.5 m/yr and at least 10 nodes with data (choice, to keep rounding out of the ratio): %d reaches" % n)
    print("  percentiles 5, 25, 50, 75, 95 of the ratio: %s" % ", ".join("%.3f" % ratios[int(q * (n - 1))] for q in (0.05, 0.25, 0.5, 0.75, 0.95)))
    print()
    for key, label, lat, lon, src in SITES:
        print("SITE %s  (point %.4f N, %.4f E; %s)" % (label, lat, lon, src))
        sel = []
        for r in R:
            if key.lower() not in (r["river_name"] or "").lower():
                continue
            d = math.hypot((r["y"] - lat) * 111.2, (r["x"] - lon) * 111.2 * math.cos(math.radians(lat)))
            if d <= RADIUS_KM:
                sel.append((d, r))
        sel.sort(key=lambda t: t[0])
        print("  reaches named '%s' within %.0f km: %d" % (key, RADIUS_KM, len(sel)))
        print("  %-12s %7s %9s %7s %7s %5s %9s %9s %12s %6s %9s" % ("reach_id", "dist km", "len m", "width m", "n_chan", "nodes", "ERate", "ERate_max", "EDiff m2", "years", "slope m/km"))
        sa = sl = 0.0
        for d, r in sel:
            yrs = "%d-%d" % (r["bestYear1"], r["bestYear2"]) if r["bestYear1"] else "-"
            f = lambda v, s: (s % v) if v is not None else "-"
            print("  %-12d %7.1f %9.0f %7s %7s %5s %9s %9s %12s %6s %9s" % (
                r["reach_id"], d, r["reach_len"], f(r["width_y"], "%.0f"), f(r["n_chan_mod"], "%.0f"), f(r["n_nodes_y"], "%.0f"),
                f(r["ERate"], "%.2f"), f(r["ERate_max"], "%.2f"), f(r["EDiff"], "%.0f"), yrs, f(r["slope"], "%.3f")))
            if r["ERate"] is not None and r["n_nodes_y"]:
                sa += r["EDiff"]
                sl += r["n_nodes_y"] * r["reach_len"] / r["n_nodes_x"] * (r["bestYear2"] - r["bestYear1"])
        if sl:
            print("  site value: sum(EDiff) / sum(length with data x years) = %.0f m2 / %.0f m yr = %.2f m/yr" % (sa, sl, sa / sl))
            ws = [r["width_y"] for d, r in sel if r["width_y"]]
            print("  mean of the reach widths (width_y, Landsat water-mask width): %.0f m" % statistics.mean(ws))
        else:
            print("  site value: none (no reach with erosion data)")
        print()


if __name__ == "__main__":
    main()
