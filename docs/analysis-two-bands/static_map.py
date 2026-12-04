"""
Step 2a: a static map of the floor over section geometry. No flow solve: per
section, the bands of depth where raw n < mu, h*, and n with the solver's own
floored E (`_stability_quantity` of tests/test_fixed_channel_flow.py) over a fine
grid of depths.

Inputs: one solver from mixed_regime_cases (case U_Fr0.5, nodes 10 m apart, 2000
nodes, GravelClosure D 0.03, divided channel without interaction), whose per-node
bank height (z_f - z_t), valley width _Bn, discharge _Qn and reach length below
_Ldown are overwritten, one parameter combination per node. Channel width b 100 m.
The static n does not depend on the bed slope. Parameters: mu 0.1, fit 10/3.
  Q      discharge [m3/s]: 50, 100, 400 (hc 0.294, 0.467, 1.177 m)
  H/hc   bank height over in-bank critical depth: 0.6 0.8 0.9 1.0 1.05 1.1 1.15 1.2 1.3 1.5 1.75 2.0 2.5 3.0
  B/b    valley over channel width: 2 2.25 2.5 3 5 10 20 50
  L      reach length below the node [m]: 10 30 100 300 1000
Depth grid: 2001 points, log spaced, 0.05 to 20 hc.

Columns of the per-combination table (only combinations with a band are printed):
  Q, H/hc, B/b, L   as above
  bands             number of bands with raw n < mu
  h*/hc             the solver's h* over hc
  nfmin             least floored n over the grid at depths below h*
  at/hc             its depth over hc
  cause             'raw'  : at that depth the solver uses the raw E (a band left untreated)
                    'line' : it uses E_mu (the continuation itself misses n = mu)
                    '-'    : nfmin >= mu - 0.01
                    'nostar': a band on this grid but _floor_depth (241 points) found no h*;
                             nfmin is then the least floored n over the whole grid
  rawspan           summed width in ln(h) of the depths where the solver uses raw E and raw n < mu - 0.01
                    below h* (a band the floor leaves untreated)
  midT  dEmid       middle-band grid depths with E changed, and the largest |E_floor - E_raw| there [m]
Summary at the end: counts by cause.

Run: PYTHONPATH=src:tests python docs/analysis-two-bands/static_map.py
"""
import os, sys, warnings, itertools
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
import mixed_regime_cases as C
import twoband_lib as T

MU, FIT = 0.1, 10.0 / 3.0
Qs = (50.0, 100.0, 400.0)
HH = (0.6, 0.8, 0.9, 1.0, 1.05, 1.1, 1.15, 1.2, 1.3, 1.5, 1.75, 2.0, 2.5, 3.0)
BB = (2.0, 2.25, 2.5, 3.0, 5.0, 10.0, 20.0, 50.0)
LL = (10.0, 30.0, 100.0, 300.0, 1000.0)
print(__doc__)
combos = list(itertools.product(Qs, HH, BB, LL))
s, x = C.solver(C.CASES["U_Fr0.5"], 10.0)
s._friction_fit = FIT
n = s._n
out = []
for k0 in range(0, len(combos), n):
    chunk = combos[k0:k0 + n]
    m = len(chunk)
    Q = np.array([c[0] for c in chunk] + [100.0] * (n - m))
    hc = ((Q / s.b) ** 2 / s.g) ** (1.0 / 3.0)
    H = np.array([c[1] for c in chunk] + [30.0] * (n - m)) * hc
    B = np.array([c[2] for c in chunk] + [3.0] * (n - m)) * s.b
    L = np.array([c[3] for c in chunk] + [10.0] * (n - m))
    s._Qn, s._Bn, s._Ldown = Q, B, L
    s.z_f = s.z_t + H
    s._floor_key = None
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        rows, hg, nr, nf, Er, Ef = T.characterize(s, MU, T.depth_grid(s, 2001))
    for j in range(m):
        r = rows[j]
        hs = r["hstar"]
        if not r["bands"]:
            out.append((chunk[j], r, np.nan, np.nan, "-", 0.0)); continue
        below = hg[:, j] < hs
        if not below.any():          # a band on the fine grid, but no h* from the solver
            out.append((chunk[j], r, float(nf[:, j].min()), np.nan, "nostar", 0.0)); continue
        k = np.flatnonzero(below)[np.argmin(nf[below, j])]
        raw_used = np.abs(Ef[:, j] - Er[:, j]) <= 1e-12 * np.abs(Er[:, j])
        cause = "-" if nf[k, j] >= MU - 0.01 else ("raw" if raw_used[k] else "line")
        dlog = np.log(hg[1, j] / hg[0, j])
        rawspan = float(np.sum(below & raw_used & (nr[:, j] < MU - 0.01) & (hg[:, j] > hg[0, j] * 1.0001)) * dlog)
        out.append((chunk[j], r, nf[k, j], hg[k, j] / hc[j], cause, rawspan))

print("%6s %5s %5s %5s %5s %7s %8s %6s %5s %9s %5s %8s"
      % ("Q", "H/hc", "B/b", "L", "bands", "h*/hc", "nfmin", "at/hc", "cause", "rawspan", "midT", "dEmid"))
count = {}
for (Q, Hh, Bb, L), r, nfm, at, cause, rawspan in out:
    key = (len(r["bands"]), cause)
    count[key] = count.get(key, 0) + 1
    if r["bands"]:
        hc = ((Q / 100.0) ** 2 / s.g) ** (1.0 / 3.0)
        print("%6g %5g %5g %5g %5d %7.4f %8.4f %6.3f %5s %9.4f %5d %8.5f"
              % (Q, Hh, Bb, L, len(r["bands"]), r["hstar"] / hc, nfm, at, cause, rawspan,
                 r["n_mid_touched"], r["dE_mid"]))
print("\nSummary (bands, cause): count of %d combinations" % len(out))
for k in sorted(count):
    print("  ", k, count[k])
