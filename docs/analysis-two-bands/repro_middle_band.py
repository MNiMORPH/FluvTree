"""
Minimal reproduction of failure mode (d): the floor moves a correct answer whose
depths lie in the stable middle band between two bands with n < mu.

Case (built as tests/mixed_regime_cases.py builds cases): a 20-km reach, uniform bed
slope at which in-bank normal flow has Froude 0.9 (C.slope_for_froude(0.9)), channel
b 100 m, banks H = 1.2 hc = 0.5607 m, valley B 5000 m (B/b 50), Q 100 m3/s
(hc 0.4672 m), water level at base level 1.05 hc = 0.4906 m; nodes 10 m apart.
GravelClosure D 0.03 in channel and floodplain, divided channel, no interaction.
Solver settings as tests/test_fixed_channel_flow.py `solve` (`_outlet_fit = True`,
`_flow_only(tol=1e-9, max_iter=200)`), from the solver's starting depths (start 1)
and 1.3 times them (start 2), under
  floor+fit : `_energy_floor = 0.1`, `_friction_fit = 10/3`  (the suite's settings)
  fit       : `_friction_fit = 10/3`
Reference: gvf_check.ref_profile, the standard step from base level upstream on 1-m
nodes without a critical-depth clamp (see gvf_check.py); dE/dh > 0 at every
reference depth. Not an outside model.

Printed: the section's bands (raw n < mu) and h*; then for the 12 nodes nearest base
level: x [m], reference depth, depth under each setting [m], raw n and floored n at
the floor+fit depth, and floored E minus raw E at the reference depth [m]; then
counts of nodes off the reference by more than 1 %.
"""
import os, sys, warnings
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
import mixed_regime_cases as C
import twoband_lib as T
from gvf_check import ref_profile

hc = ((C.Q0 / C.B0) ** 2 / C.G) ** (1.0 / 3.0)
case = C.Case("repro", "Froude 0.9, H 1.2 hc, B 50 b, level 1.05 hc", ((0.0, C.slope_for_froude(0.9)),),
              H=1.2 * hc, B=50.0 * C.B0, level=1.05 * hc)
DX = 10.0
print(__doc__)
xr, hr, ok = ref_profile(case, 1.0)
s, x = C.solver(case, DX)
ref = hr[np.searchsorted(xr, x)]
res = {}
for lab, floor in (("floor+fit", 0.1), ("fit", None)):
    out = []
    for f in (1.0, 1.3):
        s, x = C.solver(case, DX)
        s._energy_floor, s._friction_fit, s._outlet_fit = floor, 10.0 / 3.0, True
        s.h = f * s.h
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            out.append(s._flow_only(tol=1e-9, max_iter=200))
    res[lab] = out
    print("%-9s converged: start 1 %s, start 2 %s; largest |h1 - h2| %.2e m"
          % (lab, out[0][1], out[1][1], np.max(np.abs(out[0][0] - out[1][0]))))
s, x = C.solver(case, DX)
s._friction_fit = 10.0 / 3.0
H = s.z_f - s.z_t
Hp = np.maximum(H, 0.0)
hs, Es = s._floor_depth(Hp, s.b, 0.1)
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    rows, *_ = T.characterize(s, 0.1, T.depth_grid(s, 4001))
print("section: hc %.4f H %.4f; bands with raw n < 0.1: %s; h* %.4f; reference dE/dh > 0 everywhere: %s"
      % (hc, Hp[0], ", ".join("%.4f-%.4f" % b for b in rows[0]["bands"]), hs[0], bool(ok)))
hf = res["floor+fit"][0][0]
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    nraw = T.raw_n(s, hf, Hp)
    s._energy_floor = 0.1
    nfl = T.floored_n(s, hf, H)
    dEref = T.section_E(s, ref, H)
    s._energy_floor = None
    dEref = dEref - T.section_E(s, ref, H)
print("%8s %8s %10s %8s %8s %8s %12s" % ("x", "ref", "floor+fit", "fit", "n_raw", "n_floor", "dE at ref"))
for j in range(x.size - 12, x.size):
    print("%8.0f %8.4f %10.4f %8.4f %8.4f %8.4f %12.5f" % (x[j], ref[j], hf[j], res["fit"][0][0][j], nraw[j], nfl[j], dEref[j]))
for lab in res:
    e = np.abs(res[lab][0][0] - ref) / ref
    print("%-9s nodes off the reference by more than 1 %%: %d of %d; largest %.4f" % (lab, np.sum(e > 0.01), x.size, e.max()))
