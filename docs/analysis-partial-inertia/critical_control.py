"""
Trial, 2026-12-03 (plan T2): a critical control. The reach above a node sees
that node no shallower than its critical depth: the lower node's section in
the standard step is taken at the rounded greater of its depth and h_c
(rounding mu h_c). Solver patch: critical_control.patch (NOT in the solver;
flow-only solve). Fixed beds and reference of fixed_bed.py; friction weight
fitted (kappa 10/3). Columns: largest relative depth error and where; "far",
more than 500 m from the break or jump; the largest upstream of the break;
length with error above 5 %.
Needs CACHE: the directory of reference files written by fitted_weight.py.
"""
import os, numpy as np
here = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(here, "fixed_bed.py")).read(); exec(src[:src.index("print(__doc__)")])
print(open(__file__).read().split('"""')[1])
for bed in ("break", "jump"):
    BEDS_S = BEDS[bed]
    for dx, length in ((1000.0, 20e3), (100.0, 20e3), (10.0, 2e3)):
        s, x, zt_of, xb = make(bed, dx, length)
        d = np.load(os.path.join(os.environ["CACHE"], "ref_%s_%g.npz" % (bed, length)))
        ref = d["hr"][np.searchsorted(d["xr"], x)]
        away = np.abs(x - xb) > 500
        for xj in d["jumps"]: away &= np.abs(x - xj) > 500
        up = x < xb
        s._friction_fit = 10 / 3
        for fade in ((4.0, 0.8), (10.0, 1.0)):
            s._inertia_fade = fade
            for mu in (None, 0.02, 0.1):
                s._critical_control = mu
                h, ok = s._flow_only(tol=1e-9, max_iter=200); err = np.abs(h - ref) / ref; kk = err.argmax()
                print("%s dx %5g fade %s control %s: ok %s max %.4f at %.3f km | far %.4f | upstream of break max %.4f | wrong %4.0f m"
                      % (bed, dx, fade, mu, ok, err[kk], x[kk] / 1e3, err[away].max(), err[up].max(), (err > 0.05).sum() * dx))
