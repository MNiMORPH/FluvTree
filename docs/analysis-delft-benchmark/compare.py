"""Water-surface profiles over a fixed bed: D-Flow FM 1D vs FluvTree vs MASCARET.

Inputs (all in this directory):
  case_<name>_m<m>.json         FluvTree, divided-channel method (ours.py), cells of 2000 / m m
  case_<name>_m<m>_debord.json  FluvTree with the Debord formula (ours.py debord)
  delft_<name>.json             D-Flow FM 1D (delft_cases.py), nodes every 100 m, last map time
  mascaret_<name>.json          MASCARET SARAP (mascaret_profiles.py), sections every 100 m
All four share one thalweg (linear from x = 0 to base level at x_bl) and one section,
so a difference in water level is the same number as a difference in flow depth.

Comparison points: FluvTree's cell centers (x = 0 to 200 km; 101 points for 2-km cells,
401 for 500-m cells).  D-Flow FM and MASCARET are interpolated linearly in x to them.
Run: python compare.py
"""
import json, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
L = lambda f: json.load(open(os.path.join(HERE, f)))
print(__doc__)
print("Columns:")
print("  case      : case name (level at base level relative to the normal level: normal 0, drawdown -1.5 m, backwater +3.0 m)")
print("  A - B     : the two water surfaces differenced; FT = FluvTree divided channel, FTd = FluvTree with Debord,")
print("              D = D-Flow FM 1D, M = MASCARET; (2 km) / (500 m) = FluvTree cell size, which sets the comparison points")
print("  n         : number of comparison points")
print("  max|dh|   : largest absolute difference in flow depth (= in water level) over the points [m]")
print("  med|dh|   : median absolute difference in flow depth over the points [m]")
print("  at x      : position of the largest difference [km]")
print()
print(f"{'case':>20} {'A - B':>16} {'n':>5} {'max|dh| [m]':>12} {'med|dh| [m]':>12} {'at x [km]':>10}")
for name in ("normal_flow", "drawdown", "backwater_overbank"):
    D = L(f"delft_{name}.json"); M = L(f"mascaret_{name}.json")
    for m, tag in ((1, "2 km"), (4, "500 m")):
        F = L(f"case_{name}_m{m}.json"); Fd = L(f"case_{name}_m{m}_debord.json")
        x = np.array(F["x"])
        w = dict(FT=np.array(F["water"]), FTd=np.array(Fd["water"]),
                 D=np.interp(x, D["x"], D["water"]), M=np.interp(x, M["x"], M["water"]))
        for a, b in (("D", "FT"), ("D", "FTd"), ("D", "M"), ("FT", "M"), ("FTd", "M")):
            d = np.abs(w[a] - w[b])
            print(f"{name:>20} {a + ' - ' + b + ' (' + tag + ')':>16} {len(x):5d} {d.max():12.4f} "
                  f"{np.median(d):12.4f} {x[d.argmax()] / 1000:10.1f}")
    print()
