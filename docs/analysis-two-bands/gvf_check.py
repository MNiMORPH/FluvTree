"""
Failure mode (d): depths in the stable middle band against a reference that does
not clamp at a critical depth. Cases: the "middle" group of flow_cases.py with a
level imposed at base level (uniform bed slope of in-bank Froude 0.85 or 0.9,
banks H = 1.2 hc, valley B = 50 b; b 100 m, Q 100 m3/s, hc 0.4672 m).

Reference (written here; independent of the solver's energy equation and floor,
but it uses the section of C.Section, which C.check_section matches to the
solver's to 1e-12): the standard step from base level upstream with the mean of
the two friction slopes, on nodes DXR apart, each depth by Newton's iteration
started from the depth below, kept only where dE/dh > 0 (the subcritical branch
of the middle band). Run at DXR = 1 m and 0.5 m to show it does not hang on its
spacing.

Solver: as tests/test_fixed_channel_flow.py `solve`, start 1 (normal depths),
under floor+fit (`_energy_floor` 0.1, `_friction_fit` 10/3) and fit alone.

Columns per case and spacing dx:
  setting, conv (start 1), largest |h - h_ref| / h_ref over the nodes, the node's
  x [m] and depths there, the range of reference depths [m], and the largest
  |h_floor+fit - h_fit| [m].
Also: the reference's own spacing check (largest relative difference between 1 m
and 0.5 m references at the solver nodes) and whether every reference depth has
dE/dh > 0.
"""
import os, sys, warnings
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
import mixed_regime_cases as C
import flow_cases as F

sec = C.gravel_section()


def ref_profile(case, dxr):
    x = np.arange(0.0, C.LENGTH + 0.5 * dxr, dxr)
    z, b, B, H, Q = (np.asarray(f(x), float) for f in (case.zt, case.b, case.B, case.H, case.Q))
    h = np.empty(x.size)
    h[-1] = case.level
    ok = True
    for j in range(x.size - 2, -1, -1):
        rhs = z[j + 1] + sec.E(h[j + 1], H[j + 1], b[j + 1], B[j + 1], Q[j + 1]) \
            + 0.5 * sec.S(h[j + 1], H[j + 1], b[j + 1], B[j + 1], Q[j + 1]) * dxr
        f = lambda v: z[j] + sec.E(v, H[j], b[j], B[j], Q[j]) - 0.5 * sec.S(v, H[j], b[j], B[j], Q[j]) * dxr - rhs
        v = h[j + 1]
        for _ in range(60):
            d = 1e-7 * v
            fp = (f(v + d) - f(v - d)) / (2 * d)
            step = -f(v) / fp
            v += step
            if abs(step) < 1e-13:
                break
        h[j] = v
        d = 1e-6 * v
        ok &= (sec.E(v + d, H[j], b[j], B[j], Q[j]) - sec.E(v - d, H[j], b[j], B[j], Q[j])) > 0
    return x, h, ok


if __name__ == "__main__":
    print(__doc__)
    cases = [c for c in F.group("middle") if c.level is not None and "H1.2" in c.name and "Fr0.8_" not in c.name]
    for case in cases:
        x1, h1, ok1 = ref_profile(case, 1.0)
        x2, h2, ok2 = ref_profile(case, 0.5)
        for dx in (10.0, 30.0, 100.0):
            s, x = C.solver(case, dx)
            r1 = h1[np.searchsorted(x1, x)]
            r2 = h2[np.searchsorted(x2, x)]
            print("\n%s dx %g: %s. reference depths %.4f to %.4f m; dE/dh > 0 throughout: %s; "
                  "reference 1 m vs 0.5 m: %.1e" % (case.name, dx, case.what, r1.min(), r1.max(), bool(ok1 and ok2),
                                                     np.max(np.abs(r1 - r2) / r2)))
            got = {}
            for lab, floor, fit in F.SETTINGS:
                s, x = C.solver(case, dx)
                s._energy_floor, s._friction_fit, s._outlet_fit = floor, fit, True
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    h, conv = s._flow_only(tol=1e-9, max_iter=200)
                got[lab] = h
                e = np.abs(h - r1) / r1
                k = int(np.argmax(e))
                print("  %-9s conv %s  max rel err %.4f at x %.0f m (h %.4f, ref %.4f)"
                      % (lab, "y" if conv else "N", e[k], x[k], h[k], r1[k]))
            print("  largest |h_floor+fit - h_fit| %.4f m" % np.max(np.abs(got["floor+fit"] - got["fit"])))
