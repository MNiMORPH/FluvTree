"""Water-surface profiles of HEC-RAS, FluvTree and MASCARET on the same three cases
(normal flow, drawdown in bank, backwater overbank) over the same fixed bed.

Inputs (roles):
  hecras_<dx>_hec_default.json        HEC-RAS 6.6 RasSteady (run_hecras_cases.py), sections
                                      at FluvTree's cell centers + x_bl, or every 100 m
  ../analysis-mascaret-check/case_<case>_m<m>.json         FluvTree, divided channel (ours.py)
  ../analysis-mascaret-check/case_<case>_m<m>_debord.json  FluvTree with the Debord formula
  mascaret_profiles.json              MASCARET 9.1.1 SARAP, sections every 100 m
                                      (mascaret_profiles.py; same run as the stored check)
All three share the bed, so a difference in water level IS the difference in depth
(depth = water level - channel bed at the same x).

Columns:
  case        level at base level: drawdown -1.5 m, normal_flow 0, backwater_overbank +3.0 m
  spacing     section spacing of BOTH models in the pair (m); "FT" means FluvTree's
              cells, whose centers are the points compared
  pair        A - B
  points      number of x compared: FluvTree's cell centers (x_bl itself excluded,
              where all models hold the boundary level), or, for 100 m, all MASCARET
              sections upstream of x_bl.  No interpolation: every point compared is a
              section of both models (FluvTree centers lie on the 100 m grid).
  max|dh|     largest |A - B| over the points, m
  median|dh|  median of |A - B| over the points, m
  x(max)      x of the largest |A - B|, km
  dh(out)     A - B at the last point above x_bl, m (signed)
Run: /home/awickert/anaconda3/bin/python compare_profiles.py
"""
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
MAS = os.path.join(HERE, "..", "analysis-mascaret-check")
CASES = ("normal_flow", "drawdown", "backwater_overbank")
print(__doc__)
mp = json.load(open(os.path.join(HERE, "mascaret_profiles.json")))
print("MASCARET profiles identical to stored check:", mp["identical_to_stored"])
mx = np.asarray(mp["cases"]["drawdown"]["x"])
hec = {dx: json.load(open(os.path.join(HERE, f"hecras_{dx}_hec_default.json"))) for dx in (2000, 1000, 500, 100)}


def at(xs, x, z):
    """Values of z (at sections xs) at points x that must be sections."""
    xs = np.asarray(xs); idx = np.searchsorted(xs, x)
    assert np.all(np.abs(xs[idx] - x) < 1e-6), "a compared point is not a section"
    return np.asarray(z)[idx]


rows = []
for case in CASES:
    mz = np.asarray(mp["cases"][case]["z"])
    for m, dx in ((1, 2000), (2, 1000), (4, 500)):
        ft = json.load(open(os.path.join(MAS, f"case_{case}_m{m}.json")))
        fd = json.load(open(os.path.join(MAS, f"case_{case}_m{m}_debord.json")))
        x = np.asarray(ft["x"])
        H = at(hec[dx]["x"], x, hec[dx]["water_m"][case])
        H100 = at(hec[100]["x"], x, hec[100]["water_m"][case])
        M = at(mx, x, mz)
        F, D = np.asarray(ft["water"]), np.asarray(fd["water"])
        for pair, a, b, sp in ((f"HEC-RAS - FluvTree", H, F, f"{dx}"),
                               (f"HEC-RAS - FluvTree(Debord)", H, D, f"{dx}"),
                               (f"HEC-RAS(100 m) - MASCARET(100 m)", H100, M, f"100 at FT {dx}"),
                               (f"FluvTree - MASCARET(100 m)", F, M, f"FT {dx}"),
                               (f"FluvTree(Debord) - MASCARET(100 m)", D, M, f"FT {dx}")):
            d = a - b; k = np.argmax(np.abs(d))
            rows.append((case, sp, pair, len(x), np.abs(d).max(), np.median(np.abs(d)), x[k] / 1000, d[-1]))
    H = np.asarray(hec[100]["water_m"][case]); assert np.allclose(hec[100]["x"], mx)
    d = (H - mz)[:-1]; k = np.argmax(np.abs(d))
    rows.append((case, "100", "HEC-RAS - MASCARET (all sections)", len(d), np.abs(d).max(), np.median(np.abs(d)),
                 mx[k] / 1000, d[-1]))

print(f"{'case':>19} {'spacing':>15} {'pair':>36} {'points':>6} {'max|dh| m':>10} {'median|dh| m':>12} "
      f"{'x(max) km':>9} {'dh(out) m':>10}")
for r in rows:
    print(f"{r[0]:>19} {r[1]:>15} {r[2]:>36} {r[3]:6d} {r[4]:10.5f} {r[5]:12.5f} {r[6]:9.1f} {r[7]:10.5f}")
