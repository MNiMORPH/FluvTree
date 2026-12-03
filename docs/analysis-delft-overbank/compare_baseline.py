"""Baseline D-Flow FM (benchmark run, nodes every 100 m) and stored FluvTree profiles
against the independent continuous integrations (gvf_profiles.json).
Columns:
  A - B      : the two water surfaces differenced (A minus B), at the D-Flow FM nodes (for D)
               or at FluvTree's cell centers (for FT500 = FluvTree 500-m cells, FT2000 = 2-km cells);
               the continuous profile (every 25 m) is interpolated linearly to those points
  max|d| [m] : largest absolute difference over x = 0 to 200 km
  at x [km]  : where
  d(181.5)   : signed difference at x = 181.5 km [m]
  med|d| [m] : median absolute difference
Names of continuous profiles: <form>_<coefficient>_eps<bank-step height in m>
  form: energy or momentum; coefficient: alpha (Coriolis), beta (Boussinesq), one, zero.
"""
import json, os
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); BM = os.path.join(H, "..", "analysis-delft-benchmark")
P = json.load(open(os.path.join(H, "gvf_profiles.json")))
D = json.load(open(os.path.join(BM, "delft_backwater_overbank.json")))
F = {"FT500": json.load(open(os.path.join(BM, "case_backwater_overbank_m4.json"))),
     "FT2000": json.load(open(os.path.join(BM, "case_backwater_overbank_m1.json")))}
print(__doc__)
def row(name, x, a, ref):
    c = np.interp(x, P[ref]["x"], P[ref]["water"]); d = a - c; m = x <= 200000.0
    i = np.argmax(np.abs(d[m]))
    print(f"{name + ' - ' + ref:>48} {np.abs(d[m]).max():10.4f} {x[m][i]/1000:8.1f} "
          f"{np.interp(181500.0, x, d):10.4f} {np.median(np.abs(d[m])):10.4f}")
print(f"{'A - B':>48} {'max|d| [m]':>10} {'at x [km]':>8} {'d(181.5)':>10} {'med|d| [m]':>10}")
xD, wD = np.array(D["x"]), np.array(D["water"])
for ref in P: row("D", xD, wD, ref)
for k, f in F.items():
    for ref in ("energy_alpha_eps0", "energy_one_eps0"):
        row(k, np.array(f["x"]), np.array(f["water"]), ref)
c = lambda r: np.interp(xD, P[r]["x"], P[r]["water"])
for a, b in (("momentum_one_eps0", "energy_alpha_eps0"), ("momentum_beta_eps0", "energy_alpha_eps0"),
             ("energy_beta_eps0", "energy_alpha_eps0"), ("momentum_one_eps0.001", "momentum_one_eps0"),
             ("momentum_one_eps0.01", "momentum_one_eps0"), ("momentum_one_eps0.1", "momentum_one_eps0")):
    d = c(a) - c(b); m = xD <= 200000.0; i = np.argmax(np.abs(d[m]))
    print(f"{a + ' - ' + b:>48} {np.abs(d[m]).max():10.4f} {xD[m][i]/1000:8.1f} "
          f"{np.interp(181500.0, xD, d):10.4f} {np.median(np.abs(d[m])):10.4f}")
