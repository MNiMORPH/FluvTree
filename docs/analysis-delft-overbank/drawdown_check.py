"""Drawdown case (base level 1.5 m below normal, in bank): D-Flow FM benchmark profile
(../analysis-delft-benchmark/delft_drawdown.json, 100-m nodes) against the continuous momentum
(= energy) equation with coefficient 1 from independent_gvf.py, started at the imposed level
(-1.5 m at x_bl) and, second, at D-Flow FM's own last-node level (its boundary sits outside the
last node, Izbndpos = 0). In bank alpha = beta = 1, so the formulation question does not arise.
Printed: start level, max |D - continuous| over x <= 190 km and over x <= 200 km [m], where [km],
median [m]."""
import json, os, numpy as np
import independent_gvf as gv
H = os.path.dirname(os.path.abspath(__file__))
D = json.load(open(os.path.join(H, "..", "analysis-delft-benchmark", "delft_drawdown.json")))
x, w = np.array(D["x"]), np.array(D["water"])
print(__doc__)
for start in (-1.5, w[-1]):
    gv.level_bl = start
    xc, zc = gv.integrate("momentum", "one", 1e-3, x_out=np.arange(0.0, gv.x_bl + 1.0, 25.0))
    d = w - np.interp(x, xc, zc)
    for lim in (190000.0, 200000.0):
        m = x <= lim; i = np.argmax(np.abs(d[m]))
        print(f"start {start:.4f} m, x <= {lim/1000:.0f} km: max|d| {np.abs(d[m]).max():.4f} m at "
              f"{x[m][i]/1000:.1f} km, median {np.median(np.abs(d[m])):.4f} m")
