"""
A5. The two-range offset: in a section with two ranges of depth with n < mu
(a channel with a floodplain: below critical depth in bank, and just above the
banks), flow lying in the range between them has E lowered by a constant D,
the integral of max(mu - n, 0) over the upper range. Where the section changes
along the reach, D changes from node to node and does not cancel in the
energy equation between two nodes. Measured here on a FIXED bed (the flow
alone; a mobile bed changes the section in the same way, through the bank
height and the width).

Base case (docs/analysis-two-bands/repro_middle_band.py, built as
tests/mixed_regime_cases.py builds cases): 20-km reach, bed slope of in-bank
Froude 0.9 (normal depth 1.073 hc = 0.501 m), channel b 100 m, Q 100 m3/s
(hc 0.4672 m), GravelClosure D 30 mm in channel and floodplain, divided
channel, water level at base level 1.05 hc. Variants, each linear in x from
the head to base level:
  uniform     H 1.2 hc, B 5000 m (the reach of after_fix.py: D the same at
              every node)
  H-falls     bank height 1.25 hc at the head to 1.15 hc at base level, B 5000 m
  H-rises     1.15 hc to 1.25 hc
  B-narrows   H 1.2 hc, valley 5000 m to 3000 m
  H-step      bank height 1.25 hc above x = 10 km, 1.15 hc below (a step
              over 1 mm)
  B-step      H 1.2 hc, valley 5000 m above x = 10 km, 3000 m below
  b-step      H 1.2 hc, B 5000 m, channel 100 m above 10 km, 97 m below
(a channel narrowing along the whole reach to 90 m has no reference: its
standard step meets dE/dh <= 0.)
Solves: `_flow_only(tol=1e-9, max_iter=200)` from the solver's starting
depths, nodes DX = 10 and 100 m apart, `_outlet_fit = True` (the fixed-bed
setting of tests/test_fixed_channel_flow.py), under
  floor+fit  `_energy_floor` 0.1, `_friction_fit` 10/3
  fit        `_friction_fit` 10/3 alone
  anchored   floor+fit with the floor's offset anchored at the bank height
             (anchor.py here: a trial, not in the solver), when ANCHOR=1
  last       floor+fit with the offset zero at the depth of the solve before,
             or at the top of its range where that depth lies in one
             (`_floor_anchor_rule = "last"`), when ANCHOR=last
Reference: docs/analysis-two-bands/gvf_check.ref_profile, the standard step
from base level upstream on 1-m nodes (the trapezoid rule, the mixed-regime
suite's section; not an outside model); dE/dh > 0 at every reference depth.
Columns:
  conv      converged
  dh_fl     largest |h(floor+fit) - h(fit)| over the nodes [m], and x of it
  err       largest |h - h_ref| / h_ref over the nodes
  err_m     the same in meters (largest |h - h_ref|)
  at        x [m] of that node
  D_range   least and greatest D of the floor (`_floor_drop`) at the
            floor+fit depths over the nodes [m]
  mid       nodes whose floor+fit depth lies between the two ranges (raw
            n > mu with a range of n < mu above it: D > 0 and not under)
Run: PYTHONPATH=src:tests:docs/analysis-two-bands:docs/analysis-floor-mobile-bed [ANCHOR=1] python docs/analysis-floor-mobile-bed/two_range_offset.py
"""
import warnings
import numpy as np
import os
import mixed_regime_cases as C
import anchor
from gvf_check import ref_profile

warnings.simplefilter("ignore")
hc = ((C.Q0 / C.B0) ** 2 / C.G) ** (1.0 / 3.0)
S = C.slope_for_froude(0.9)
LIN = lambda a, b: ((0.0, a), (C.LENGTH, b))
STEP = lambda a, b: ((0.0, a), (10000.0, a), (10000.001, b), (C.LENGTH, b))
VARIANTS = {
    "uniform": dict(H=1.2 * hc, B=5000.0),
    "H-falls": dict(H=LIN(1.25 * hc, 1.15 * hc), B=5000.0),
    "H-rises": dict(H=LIN(1.15 * hc, 1.25 * hc), B=5000.0),
    "B-narrows": dict(H=1.2 * hc, B=LIN(5000.0, 3000.0)),
    "H-step": dict(H=STEP(1.25 * hc, 1.15 * hc), B=5000.0),
    "B-step": dict(H=1.2 * hc, B=STEP(5000.0, 3000.0)),
    "b-step": dict(H=1.2 * hc, B=5000.0, b=STEP(100.0, 97.0)),
}

if __name__ == "__main__":
    print(__doc__)
    print("%-10s %5s %-9s %5s %9s %7s %9s %9s %7s %21s %9s" % (
        "variant", "dx", "setting", "conv", "dh_fl", "at", "err", "err_m", "at", "D_range", "mid"))
    for name, kw in VARIANTS.items():
        case = C.Case(name, "", ((0.0, S),), level=1.05 * hc, **kw)
        xr, hr, ok = ref_profile(case, 1.0)
        if not ok:
            print("%-10s no reference (dE/dh <= 0 on the standard step)" % name)
            continue
        for dx in (10.0, 100.0):
            hs = {}
            settings = [("fit", None), ("floor+fit", 0.1)]
            if os.environ.get("ANCHOR") == "1":
                settings.append(("anchored", 0.1))
            if os.environ.get("ANCHOR") == "last":         # the solver's own trial rule
                settings.append(("last", 0.1))
            for lab, floor in settings:
                s, x = C.solver(case, dx)
                s._energy_floor, s._friction_fit, s._outlet_fit = floor, 10.0 / 3.0, True
                if lab == "anchored":
                    anchor.install(s)
                if lab == "last":
                    s._floor_anchor_rule = "last"
                h, conv = s._flow_only(tol=1e-9, max_iter=200)
                hs[lab] = h
                dfl = np.abs(h - hs["fit"])
                jf = int(np.argmax(dfl))
                ref = hr[np.searchsorted(xr, x)]
                e = np.abs(h - ref)
                k = int(np.argmax(e / ref))
                if floor is not None:
                    H = np.maximum(s.z_f - s.z_t, 0.0)
                    Dn, under = s._floor_drop(h, s._floor_raw(h, H, s.b)[0], H, s.b, floor)
                    dr = "%9.5f %9.5f" % (Dn.min(), Dn.max())
                    mid = "%4d/%-4d" % (int(np.sum((Dn > 0) & ~under)), x.size)
                else:
                    dr, mid = "%21s" % "", ""
                print("%-10s %5g %-9s %5s %9.2e %7.0f %9.4f %9.4f %7.0f %21s %9s" % (
                    name, dx, lab, conv, dfl[jf], x[jf], (e / ref)[k], e.max(), x[k], dr, mid), flush=True)
