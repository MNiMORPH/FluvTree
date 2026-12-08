"""
Step 1: the existing floodplain cases. For each case whose name starts with F_
or whose reference flags two minima of specific energy, on nodes 1000, 100, 10 m
apart, with `_friction_fit = 10/3` and margin mu = 0.1 (the suite's settings),
tabulate per node type (distinct bank height H, channel width b, valley width B,
discharge Q, reach length below L):

  count      nodes of that type
  hc         in-bank critical depth (Q/b)^2/g)^(1/3) [m]
  H          bank height [m]
  bands<mu   depth intervals [m] where raw n < mu (raw: all of the velocity head, no floor)
  bands<0    depth intervals where raw n < 0
  h*         the solver's _floor_depth (0: none)
  nf_min     least n with the solver's floored E over the grid (finite difference
             1e-6 h; at the kink of min(E, E_mu) it is not meaningful), and its depth
  floored<mu depth intervals where floored n < mu - 1e-3
  mid        grid depths in the middle stable band (raw n >= mu, below h*, above
             the top of the lowest band; only where two or more bands)
  midT       of those, how many have floored E != raw E
  dEmid      largest |E_floor - E_raw| there [m]
Cases with more than 12 node types print a summary per case instead of every type.

Depth grid: 2001 points log spaced from 0.05 to 20 times hc per node (the
range `_floor_depth` scans, which uses 241 points).

Run: PYTHONPATH=src:tests python docs/analysis-two-bands/characterize.py
"""
import os, sys, warnings
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
import mixed_regime_cases as C
import twoband_lib as T

MU, FIT = 0.1, 10.0 / 3.0
ref = np.load(os.path.join(os.path.dirname(C.__file__), "golden", "mixed_regime_reference.npz"))
names = [n for n in C.CASES if n.startswith("F_") or bool(ref["two_minima_" + n])]
print(__doc__)
print("cases:", names)
fmt = lambda bl: "[" + ", ".join("%.3f-%.3f" % b for b in bl) + "]"
for name in names:
    for dx in (1000.0, 100.0, 10.0):
        case = C.CASES[name]
        s, x = C.solver(case, dx)
        s._friction_fit = FIT
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            rows, *_ = T.characterize(s, MU, T.depth_grid(s, 2001))
        H = np.maximum(s.z_f - s.z_t, 0.0)
        key = np.round(np.c_[H, s.b, s._Bn, s._Qn, s._Ldown], 6)
        types = {}
        for j, kk in enumerate(map(tuple, key)):
            types.setdefault(kk, []).append(j)
        print("\n%s dx %g: %d nodes, %d types; two_minima in reference: %s"
              % (name, dx, s._n, len(types), bool(ref["two_minima_" + name])))
        print("  %5s %6s %6s %6s %6s %7s  %-28s %-22s %7s %5s %5s %8s %8s %7s %s"
              % ("count", "H", "b", "B", "L", "hc", "bands<mu", "bands<0", "h*", "mid", "midT", "dEmid",
                 "nf_min", "at h", "floored<mu"))
        nb = {}
        for kk, js in types.items():
            r = rows[js[0]]
            nb[len(r["bands"])] = nb.get(len(r["bands"]), 0) + len(js)
            # print every type when few, else only types with two or more bands
            if len(types) <= 12:
                print("  %5d %6.3f %6.1f %6.1f %6.0f %7.4f  %-28s %-22s %7.4f %5d %5d %8.5f %8.4f %7.4f %s"
                      % (len(js), kk[0], kk[1], kk[2], kk[4], r["hc"], fmt(r["bands"]), fmt(r["neg"]),
                         r["hstar"], r["n_mid"], r["n_mid_touched"], r["dE_mid"], r["nf_min"], r["h_nf_min"],
                         fmt(r["bad_floored"])))
        print("  nodes by number of bands with raw n < mu:", dict(sorted(nb.items())))
        rs = rows
        k = int(np.argmin([r["nf_min"] for r in rs]))
        print("  nodes with middle band touched: %d; largest dEmid %.5f m"
              % (sum(r["n_mid_touched"] > 0 for r in rs), max(r["dE_mid"] for r in rs)))
        print("  nodes with floored n < mu - 1e-3 somewhere: %d; with floored n < 0: %d; least floored n %.4f"
              " at node %d (B %.1f, H %.3f) depth %.4f, bands %s, h* %.4f"
              % (sum(bool(r["bad_floored"]) for r in rs), sum(r["nf_min"] < 0 for r in rs), rs[k]["nf_min"], k,
                 s._Bn[k], H[k], rs[k]["h_nf_min"], fmt(rs[k]["bands"]), rs[k]["hstar"]))
