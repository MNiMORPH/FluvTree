"""
The two reproductions of this directory (repro_uniform.py: modes a and c;
repro_middle_band.py: modes b and d) with the floor that treats every range of
depth with n < mu (`_floor_table`, 2026-12-04), which replaced the floor on
the uppermost range alone (`_floor_depth`; the other scripts here ran with
that one, at commit 0b3d1c0 or before).

Case 1: uniform slope of in-bank Froude 1.3, b 100 m, Q 100 m3/s, banks
H = 1.5 hc, valley 2000 m, normal flow at base level.
Case 2: uniform slope of in-bank Froude 0.9, banks H = 1.2 hc, valley 5000 m,
water level at base level 1.05 hc; reference gvf_check.ref_profile (standard
step on 1-m nodes, no clamp at critical depth; not an outside model).
Both on nodes 10 m apart, `_energy_floor = 0.1`, `_friction_fit = 10/3`,
`_outlet_fit = True`, `_flow_only(tol=1e-9, max_iter=200)` from the solver's
starting depths (start 1) and 1.3 times them (start 2).

Printed per case: the ranges of depth with raw n < 0.1 (2001-point grid,
0.05 to 20 hc); the least n with the solver's floored energy over that grid;
the largest change of the floored energy's offset (raw E minus floored E)
within each range where raw n > 0.1 [m] (zero: the energy equation between
two nodes of one section is untouched there); whether each start converged
and the largest |h1 - h2| [m]; and for case 2 the largest |h - h_ref| / h_ref
with the floor and without it.
"""
import os, sys, warnings
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
import mixed_regime_cases as C
import twoband_lib as T
from gvf_check import ref_profile

warnings.simplefilter("ignore")
hc = ((C.Q0 / C.B0) ** 2 / C.G) ** (1.0 / 3.0)
print(__doc__)
CASES = (("1 (Froude 1.3, H 1.5 hc, B 2000 m)", C.Case("u", "", ((0.0, C.slope_for_froude(1.3)),), H=1.5 * hc, B=2000.0)),
         ("2 (Froude 0.9, H 1.2 hc, B 5000 m, level 1.05 hc)",
          C.Case("m", "", ((0.0, C.slope_for_froude(0.9)),), H=1.2 * hc, B=5000.0, level=1.05 * hc)))
for label, case in CASES:
    s, x = C.solver(case, 10.0)
    s._friction_fit = 10.0 / 3.0
    H = s.z_f - s.z_t
    Hp = np.maximum(H, 0.0)
    hg, _ = T.depth_grid(s, 2001)
    nraw = np.array([T.raw_n(s, row, Hp) for row in hg])
    Eraw = np.array([T.section_E(s, row, H) for row in hg])
    s._energy_floor = 0.1
    nfl = np.array([T.floored_n(s, row, H) for row in hg])
    off = Eraw - np.array([T.section_E(s, row, H) for row in hg])
    j = 0                                             # every node has the same section
    unstable = T.bands(hg[:, j], nraw[:, j] < 0.1)
    stable = T.bands(hg[:, j], nraw[:, j] > 0.1 + 1e-6)
    print("case %s" % label)
    print("  raw n < 0.1 at depths [m]: %s" % ", ".join("%.4f-%.4f" % b for b in unstable))
    print("  least floored n over the grid: %.4f" % nfl[:, j].min())
    for lo, hi in stable:
        k = (hg[:, j] >= lo) & (hg[:, j] <= hi)
        print("  raw n > 0.1 at %.4f-%.4f m: offset %.5f m, changing by %.1e m within it"
              % (lo, hi, off[k, j].mean(), np.ptp(off[k, j])))
    res = {}
    for lab, floor in (("floor+fit", 0.1), ("fit", None)):
        out = []
        for f in (1.0, 1.3):
            s, x = C.solver(case, 10.0)
            s._energy_floor, s._friction_fit, s._outlet_fit = floor, 10.0 / 3.0, True
            s.h = f * s.h
            out.append(s._flow_only(tol=1e-9, max_iter=200))
        res[lab] = out
        print("  %-9s start 1 converged %s, start 2 converged %s, largest |h1 - h2| %.3e m"
              % (lab, out[0][1], out[1][1], np.max(np.abs(out[0][0] - out[1][0]))))
    if case.level is not None:
        xr, hr, ok = ref_profile(case, 1.0)
        ref = hr[np.searchsorted(xr, x)]
        for lab in res:
            print("  %-9s largest |h - h_ref| / h_ref: %.4f" % (lab, np.max(np.abs(res[lab][0][0] - ref) / ref)))
