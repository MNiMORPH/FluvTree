#!/usr/bin/env python3
"""Mean depth and width at a reference discharge from USGS channel measurements.

Source: USGS Water Data API, collection 'channel-measurements'
(https://api.waterdata.usgs.gov/ogcapi/v0/collections/channel-measurements).
Each record is one field discharge measurement with channel_flow [ft^3/s],
channel_width [ft], channel_area [ft^2].  Mean depth = channel_area / channel_width.

Selection (a CHOICE made in this analysis, not taken from a source): keep the
measurements whose flow lies within +/- BAND of the reference discharge Q_ref
and whose date lies in [Y0, Y1]; report the median width and median mean depth.
Q_ref itself must come from a publication (given per site below).

usage: usgs_depth.py            (runs the sites listed in SITES)
"""
import json
import statistics
import urllib.request

API = ("https://api.waterdata.usgs.gov/ogcapi/v0/collections/channel-measurements/items"
       "?f=json&limit=10000&monitoring_location_id=USGS-%s")
FT = 0.3048
BAND = 0.25

# site number, name, Q_ref [ft^3/s], source of Q_ref, first year, last year
SITES = [
    ("06324500", "Powder River at Moorhead, MT", 5600.0,
     "bankfull = 1.5-yr flood, Martinson (1984) USGS WRIR 83-4128, abstract and p. 22-24",
     1939, 1978),
    ("05369500", "Chippewa River at Durand, WI", 49000.0,
     "flow above which the flood-plain bridges convey water, i.e. the top of the main channel, Rose (1992) USGS WRIR 90-4124, p. 10",
     1974, 1983),
    ("05369500", "Chippewa River at Durand, WI (same site, all years, to show how thin the 1974-83 sample is)", 49000.0,
     "as above",
     1928, 2025),
]


def fetch(site):
    feats, url = [], API % site
    while url:
        with urllib.request.urlopen(url, timeout=120) as r:
            d = json.load(r)
        feats += d.get("features", [])
        url = next((l["href"] for l in d.get("links", []) if l.get("rel") == "next"), None)
    return feats


def main():
    print("parameters: BAND = +/- %.0f %% of Q_ref (choice of this analysis); 1 ft = %.4f m" % (100 * BAND, FT))
    for site, name, qref, qsrc, y0, y1 in SITES:
        feats = fetch(site)
        print("\nsite USGS-%s  %s" % (site, name))
        print("  Q_ref = %.0f ft^3/s = %.1f m^3/s  (%s)" % (qref, qref * FT ** 3, qsrc))
        print("  records returned by API: %d; years kept: %d-%d" % (len(feats), y0, y1))
        rows = []
        for f in feats:
            p = f["properties"]
            try:
                q, w, a = float(p["channel_flow"]), float(p["channel_width"]), float(p["channel_area"])
            except (TypeError, ValueError, KeyError):
                continue
            yr = int(p["time"][:4])
            if w <= 0 or a <= 0 or not (y0 <= yr <= y1):
                continue
            if abs(q - qref) <= BAND * qref:
                rows.append((p["time"][:10], q, w, a, a / w))
        rows.sort()
        print("  measurements kept by the mask: %d" % len(rows))
        print("  %-10s %10s %9s %10s %12s" % ("date", "Q ft3/s", "width ft", "area ft2", "depth ft"))
        for r in rows:
            print("  %-10s %10.0f %9.0f %10.0f %12.2f" % r)
        if rows:
            wm = statistics.median(r[2] for r in rows) * FT
            hm = statistics.median(r[4] for r in rows) * FT
            print("  median width at the measuring section = %.1f m" % wm)
            print("  median mean depth (area/width)        = %.2f m" % hm)
            c = feats[0]["geometry"]["coordinates"]
            print("  gauge lon, lat (API geometry) = %.4f, %.4f" % (c[0], c[1]))


if __name__ == "__main__":
    main()
