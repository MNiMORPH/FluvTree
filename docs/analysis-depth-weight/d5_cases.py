"""
Decision 5, measured on test_solve_flow's cases: solve_flow (defaults: floor 0.1, fit 10/3) with the divided
channel's fitted length "depth" (h / (kappa S), before) and "exact" ((1 - Fr_c^2) h_K / (kappa S), X = 0 at
Fr_c >= 1; ``_fit_length = "exact"``, not the default). Printed per case: converged, the largest relative depth difference from the mixed-regime
reference away from the marks and jumps (500 m, as the test), the nodes where the floor acts, and the
largest |h(exact) - h(depth)|.
Run: cd tests && PYTHONPATH=../src:. python ../docs/analysis-depth-weight/d5_cases.py
"""
import os, sys, warnings
import numpy as np
warnings.simplefilter("ignore")
import mixed_regime_cases as C

with np.load(os.path.join("golden", "mixed_regime_reference.npz")) as f:
    REF = {k: f[k] for k in f.files}
cases = [("U_Fr1.3", 10.0), ("S_Fr0.45_to_1.28", 100.0), ("F_backwater", 100.0), ("L_Fr0.95_high", 10.0),
         ("L_Fr0.95_high", 50.0), ("L_Fr0.5_high", 100.0), ("F_banks_fall", 50.0)]
if len(sys.argv) > 1:
    cases = [(a, float(b)) for a, b in (c.split(":") for c in sys.argv[1:])]
for name, dx in cases:
    out = {}
    for mode in ("depth", "exact"):
        s, x = C.solver(C.CASES[name], dx)
        s._fit_length = mode
        try:
            o = s.solve_flow(store=False)
        except RuntimeError:
            out[mode] = None
            print("%-18s dx %5g %-5s did not converge" % (name, dx, mode))
            continue
        ref = REF["depth_" + name][np.searchsorted(REF["x"], x)]
        far = np.ones(x.size, bool)
        for xm in list(C.CASES[name].marks) + list(REF["jumps_" + name]):
            far &= np.abs(x - xm) > 500.0
        err = np.max(np.abs(o["h"] - ref)[far] / ref[far])
        out[mode] = o["h"]
        print("%-18s dx %5g %-5s rel. error far from marks %.4g, floored %d of %d, Fr max %.3f" % (
            name, dx, mode, err, o["floored"].sum(), x.size, o["froude"].max()))
    if out.get("depth") is not None and out.get("exact") is not None:
        print("%-18s dx %5g max |h(exact) - h(depth)| %.3e m" % (name, dx, np.max(np.abs(out["exact"] - out["depth"]))))

# where the difference is: L_Fr0.95_high at dx 50 m, the error against the reference at the last nodes
# (the outlet node's reach runs to the water level given at base level)
name, dx = "L_Fr0.95_high", 50.0
res = {}
for mode in ("depth", "exact"):
    s, x = C.solver(C.CASES[name], dx)
    s._fit_length = mode
    res[mode] = s.solve_flow(store=False)["h"]
ref = REF["depth_" + name][np.searchsorted(REF["x"], x)]
print("\n%s dx %g: error against the reference at the last nodes [m]" % (name, dx))
for k in range(x.size - 6, x.size):
    print("  x %7.0f  h_ref %.4f  depth %+.3e  exact %+.3e" % (x[k], ref[k], res["depth"][k] - ref[k],
                                                               res["exact"][k] - ref[k]))

# without the floor: subcritical cases
print("\nwithout the floor (stability_floor=None): depth against exact")
for name, dx in (("L_Fr0.95_high", 10.0), ("L_Fr0.95_high", 50.0), ("L_Fr0.5_high", 100.0), ("F_backwater", 100.0),
                 ("F_banks_fall", 50.0)):
    hh = {}
    for mode in ("depth", "exact"):
        s, x = C.solver(C.CASES[name], dx)
        s._fit_length = mode
        try:
            hh[mode] = s.solve_flow(stability_floor=None, store=False)["h"]
        except RuntimeError:
            hh[mode] = None
    ref = REF["depth_" + name][np.searchsorted(REF["x"], x)]
    msg = ["%s %s" % (m, "did not converge" if hh[m] is None else "rel. error %.4g" % np.max(np.abs(hh[m] - ref) / ref))
           for m in hh]
    print("  %-14s dx %4g  %s" % (name, dx, ", ".join(msg)))
