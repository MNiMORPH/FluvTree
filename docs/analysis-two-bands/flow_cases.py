"""
Step 2b: flow solves on sections with two bands. Cases are built as
tests/mixed_regime_cases.py builds them (C.Case; 20-km reach, GravelClosure D 0.03
in channel and floodplain, divided channel without interaction, b 100 m, Q 100
m3/s, hc 0.4672 m), with bank height H and valley width B chosen from
static_map_output.txt so that the floor leaves n < 0 on 10-m nodes.

Each case is solved as tests/test_fixed_channel_flow.py `solve` does (Newton,
tol 1e-9, max_iter 200, `_outlet_fit = True`), from two starts (the solver's
normal depths at the local bed slope, and 1.3 times them), under:
  floor+fit  `_energy_floor = 0.1`, `_friction_fit = 10/3` (the suite's settings)
  fit        `_friction_fit = 10/3` alone
Reference: C.reference(case) (the method of HEC-RAS for mixed flow on 2-m nodes
with the section's own E and S; it does not use the solver's energy equation or
the floor; not an outside model, and it shares the section formulas with the
solver, checked by C.check_section).

Columns:
  case, dx, setting
  conv   y/N for start 1 and start 2 (Newton reached 1e-9 m)
  a-b    largest |h_start1 - h_start2| [m]
  max    largest |h - h_ref| / h_ref over the nodes (start 1)
  far    the same more than 500 m from every change of the case and every jump of
         the reference ("-" if none)
  nsol   least n at the solved depths (start 1) with the solver's own E of that
         setting (central difference 1e-6 h), as `_stability_quantity`
  h/hc   least and greatest reference depth over the REFERENCE critical depth (C.reference:
         where E has two minima it takes the one of lower E, which may be the overbank one)
  H/hc   bank height over hc

Usage: PYTHONPATH=src:tests python docs/analysis-two-bands/flow_cases.py GROUP
GROUP selects the list of cases defined below.
"""
import os, sys, warnings
from multiprocessing import Pool
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
import mixed_regime_cases as C
import twoband_lib as T

MU, FIT = 0.1, 10.0 / 3.0
SETTINGS = (("floor+fit", MU, FIT), ("fit", None, FIT))
hc0 = ((C.Q0 / C.B0) ** 2 / C.G) ** (1.0 / 3.0)
sf = lambda Fr: C.slope_for_froude(Fr)
hn = lambda Fr: ((C.Q0 / C.B0) ** 2 / (C.G * Fr * Fr)) ** (1.0 / 3.0)
mid = 0.5 * C.LENGTH


def group(name):
    out = []
    if name == "uniform":
        # uniform in-bank supercritical flow whose normal depth is in the untreated band
        for Hh, Bb in ((1.5, 20.0), (1.5, 50.0), (1.75, 50.0), (1.2, 5.0), (1.3, 10.0), (30.0 / hc0, 3.0)):
            for Fr in (1.1, 1.3, 1.5, 2.0):
                out.append(C.Case("U2_Fr%g_H%g_B%g" % (Fr, Hh, Bb),
                                  "uniform, Froude %g, H %.3f hc, B %g b" % (Fr, Hh, Bb),
                                  ((0.0, sf(Fr)),), H=Hh * hc0, B=Bb * C.B0))
    elif name == "breaks":
        for Hh, Bb in ((1.5, 20.0), (1.75, 50.0)):
            for a, c in ((0.45, 1.5), (1.5, 0.45), (0.8, 1.3), (1.3, 0.8)):
                out.append(C.Case("S2_%g_to_%g_H%g_B%g" % (a, c, Hh, Bb),
                                  "slope of in-bank Froude %g then %g at 10 km, H %.3f hc, B %g b" % (a, c, Hh, Bb),
                                  ((0.0, sf(a)), (mid, sf(c))), H=Hh * hc0, B=Bb * C.B0))
    elif name == "levels":
        for Hh, Bb in ((1.5, 20.0), (1.75, 50.0)):
            for Fr in (1.3, 1.5):
                for lev in (1.2, 1.6, 2.0):        # level at base level over hc: in the middle band, over the banks
                    out.append(C.Case("L2_Fr%g_lev%g_H%g_B%g" % (Fr, lev, Hh, Bb),
                                      "Froude %g, level %g hc at base level, H %.3f hc, B %g b" % (Fr, lev, Hh, Bb),
                                      ((0.0, sf(Fr)),), H=Hh * hc0, B=Bb * C.B0, level=lev * hc0))
    elif name == "middle":
        # subcritical flow whose depths lie in the stable middle band (raw n > mu between the two bands)
        for Hh in (1.2, 1.1):
            for Fr in (0.8, 0.85, 0.9):
                for lev in (None, 1.05, 1.19):
                    out.append(C.Case("M2_Fr%g_lev%s_H%g_B50" % (Fr, lev, Hh),
                                      "Froude %g, level %s hc at base level, H %.3f hc, B 50 b" % (Fr, lev, Hh),
                                      ((0.0, sf(Fr)),), H=Hh * hc0, B=50.0 * C.B0,
                                      level=None if lev is None else lev * hc0))
    return out


def run(args):
    g, k, dx = args
    case = group(g)[k]
    ref = C.reference(case)
    s, x = C.solver(case, dx)
    href = ref["h"][np.searchsorted(ref["x"], x)]
    far = np.ones(x.size, bool)
    for xm in list(case.marks) + list(ref["jumps"]):
        far &= np.abs(x - xm) > 500.0
    rows = []
    for lab, floor, fit in SETTINGS:
        s, x = C.solver(case, dx)
        s._energy_floor, s._friction_fit, s._outlet_fit = floor, fit, True
        start, out = s.h.copy(), []
        for f in (1.0, 1.3):
            s.h = f * start
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                try:
                    out.append(s._flow_only(tol=1e-9, max_iter=200))
                except Exception:
                    out.append((np.full(x.size, np.nan), False))
        (ha, oka), (hb, okb) = out
        err = np.abs(ha - href) / href
        H = s.z_f - s.z_t
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            nsol = float(np.nanmin(T.floored_n(s, ha, H))) if np.all(np.isfinite(ha)) else np.nan
        rows.append((lab, ("y" if oka else "N") + ("y" if okb else "N"), float(np.nanmax(np.abs(ha - hb))),
                     float(np.nanmax(err)), float(np.nanmax(err[far])) if far.any() else np.nan, nsol))
    r = ref["h"] / ref["hc"]
    return case.name, case.what, dx, rows, (r.min(), r.max()), float(case.H(0.0)) / hc0, ref["two_minima"], ha, href, x


if __name__ == "__main__":
    g = sys.argv[1]
    dxs = [float(v) for v in sys.argv[2].split(",")] if len(sys.argv) > 2 else [10.0, 30.0, 100.0]
    print(__doc__)
    print("group %s, spacings %s, mu %g, fit 10/3" % (g, dxs, MU))
    jobs = [(g, k, dx) for k in range(len(group(g))) for dx in dxs]
    with Pool(8) as pool:
        res = pool.map(run, jobs)
    np.savez(os.path.join(os.path.dirname(__file__), "flow_cases_%s.npz" % g),
             **{"%s_%g_h" % (r[0], r[2]): r[7] for r in res}, **{"%s_%g_ref" % (r[0], r[2]): r[8] for r in res},
             **{"%s_%g_x" % (r[0], r[2]): r[9] for r in res})
    for name, what, dx, rows, hr, Hh, two, *_ in res:
        print("\n%s dx %g: %s; ref h/hc %.3f to %.3f; H/hc %.3f; two minima of E in ref %s"
              % (name, dx, what, hr[0], hr[1], Hh, two))
        for lab, conv, ab, mx, far, nsol in rows:
            print("  %-9s conv %s  a-b %.2e  max %.4f  far %s  nsol %.4f"
                  % (lab, conv, ab, mx, "%.4f" % far if np.isfinite(far) else "-", nsol))
