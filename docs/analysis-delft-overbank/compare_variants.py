"""D-Flow FM variants (delft_variants.py) against the independent references.

References, all from independent_gvf.py (no FluvTree, no D-Flow FM code):
  M1(eps)  continuous momentum equation, coefficient 1, D-Flow FM's own bank step eps
           (= energy equation with coefficient 1): what D-Flow FM solves, in the limit dx -> 0
  EA       continuous energy equation with the Coriolis alpha, sharp bank (= FluvTree converged:
           FluvTree on 500-m cells matches it to 0.0002 m, compare_baseline_output.txt)
  Z(eps)   continuous, no velocity head (for the AdvecType = 0 runs)
  DZ(dx, eps) the discrete steady D-Flow FM equations without advection, upwind link depth
           (independent_gvf.discrete_noadv), started at the variant's own last-node level
Columns of the profile table:
  variant   : delft_variants.py name (DX node spacing [m], EPS bank step [m], numerics)
  steady    : largest |change| of water level between the last two daily maps [mm]
  ref       : reference subtracted
  max|d|    : largest |D-Flow FM - ref| over nodes with x <= 200 km [m]
  at x      : where [km]
  d(181.5)  : signed D-Flow FM - ref at x = 181.5 km (linear interpolation between nodes) [m]
  med|d|    : median |D-Flow FM - ref| over x <= 200 km [m]
Section read-back table (variant base100, last map time, every link with hu > bank):
  quantity, the largest relative difference |D-Flow FM / this script - 1| over those links, and
  over links with hu - bank < 0.05 m (where flow first goes overbank). Computed by this script at
  D-Flow FM's own hu (output Wrimap_waterdepth_hu) with independent_gvf.section(hu, EPS):
    au      : flow area A = A_c + A_f
    q1_main : main-section share K_c / K, times q1
    czu     : composite Chezy K / (A sqrt(A / P)), P = P_c + P_f
  Note: map variables may be stored in single precision (relative 6e-8).
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import independent_gvf as gv                                  # noqa: E402

NAMES = [a for a in sys.argv[1:]] or ["dx200", "base100", "dx50", "dx25", "noadv200", "noadv100",
                                      "noadv50", "noadv25", "central100", "eps01_100", "eps1_100"]
print(__doc__)
print(f"{'variant':>11} {'steady':>8} {'ref':>12} {'max|d|':>8} {'at x':>7} {'d(181.5)':>9} {'med|d|':>8}")
cache = {}
for name in NAMES:
    f = os.path.join(HERE, f"delft_variant_{name}.json")
    if not os.path.exists(f):
        print(f"{name:>11} (no result)")
        continue
    o = json.load(open(f))
    x, w = np.array(o["x"]), np.array(o["water"])
    eps, dx = o["EPS"], o["DX"]
    steady = 1000 * np.abs(w - np.array(o["water_prev"])).max()
    refs = {}
    for key, form, which in (("M1", "momentum", "one"), ("EA", "energy", "alpha"), ("Z", "energy", "zero")):
        e = 0.0 if key == "EA" else eps
        k = (form, which, e)
        if k not in cache:
            cache[k] = gv.integrate(form, which, e, x_out=np.arange(0.0, gv.x_bl + 1.0, 25.0))
        refs[f"{key}({e:g})" if key != "EA" else "EA"] = np.interp(x, *cache[k])
    if "AdvecType               = 0" in o["numerics"]:
        xd, zd = gv.discrete_noadv(dx, eps, w[-1])
        refs[f"DZ({dx:g},{eps:g})"] = np.interp(x, xd, zd)
    else:
        refs.pop(f"Z({eps:g})")
    m = x <= 200000.0
    for r, c in refs.items():
        d = w - c
        i = np.argmax(np.abs(d[m]))
        print(f"{name:>11} {steady:8.4f} {r:>12} {np.abs(d[m]).max():8.4f} {x[m][i] / 1000:7.2f} "
              f"{np.interp(181500.0, x, d):9.4f} {np.median(np.abs(d[m])):8.4f}")

f = os.path.join(HERE, "delft_variant_base100.json")
if os.path.exists(f):
    o = json.load(open(f))
    hu, au, q1, q1m, czu = (np.array(o[k]) for k in ("hu", "au", "q1", "q1_main", "czu"))
    sel = hu > gv.H
    near = sel & (hu - gv.H < 0.05)
    r = {"au": [], "q1_main": [], "czu": []}
    for j in np.flatnonzero(sel):
        s = gv.section(hu[j], o["EPS"])
        P = s["P_c"] + s["P_f"]
        r["au"].append(au[j] / s["A"] - 1)
        r["q1_main"].append(q1m[j] / (q1[j] * s["K_c"] / s["K"]) - 1)
        r["czu"].append(czu[j] / (s["K"] / (s["A"] * np.sqrt(s["A"] / P))) - 1)
    print(f"\nsection read-back, base100: {sel.sum()} links overbank, {near.sum()} within 0.05 m of the bank top")
    idx = np.flatnonzero(sel)
    for k, v in r.items():
        v = np.abs(np.array(v))
        nv = v[np.isin(idx, np.flatnonzero(near))]
        print(f"  {k:>8}: max rel. difference {v.max():.2e} (all overbank links), "
              f"{(nv.max() if nv.size else float('nan')):.2e} (near the bank top)")
