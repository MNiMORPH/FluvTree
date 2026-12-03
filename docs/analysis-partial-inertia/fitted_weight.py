"""
Trial, 2026-12-03: the friction weight of the standard step set per reach by
the reach's length against the local backwater length ("exponential fitting"),
on the fixed beds of fixed_bed.py (its beds, channel and reference).

For a reach of length L between an upper node u and a lower node d, the step is
    E_u + z_u - E_d - z_d = L [psi S_u + (1 - psi) S_d].
Linearized about normal flow, a departure delta of the depth obeys
    delta_u / delta_d = (1 - r (1 - psi)) / (1 + r psi),   r = L lam,
    lam = -(dS/dh) / (dE/dh)   (1 / backwater length; > 0 where dE/dh > 0),
and the exact decay over the reach is exp(-r). Equating them,
    psi(r) = 1 / (1 - exp(-r)) - 1 / r      (0.5 as r -> 0; 1 as r -> infinity).
Here psi is LAGGED: computed from the last flow solution, the flow solved
again with it frozen, until the depths change by less than 1e-9 m (at most 40
passes). lam of a reach: RULE "mean" (of its two nodes) or "upper" or "max";
or "depth<kappa>": lam = kappa S / h at each node (default kappa 10/3, the
exponent of Manning's friction in a wide channel), the mean of the two.
Columns as in fixed_bed.py: largest relative depth error against the 2-m
reference and where; "far", the largest more than 500 m from the break or
jump; "wrong", length with error above 5 %; "passes": of the lagged weight
("fitted"), or Newton iterations (the others). "newton": the weight inside
Newton, the solver's `_friction_fit = 10 / 3` (the rule "depth").
"""
import os, sys, numpy as np
here = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(here, "fixed_bed.py")).read()
exec(src[:src.index("print(__doc__)")])
print(open(__file__).read().split('"""')[1])     # this file's text: the exec above replaced __doc__
RULE = os.environ.get("RULE", "mean")
print("rule for lam of a reach: %s" % RULE)

def psi_of(s, h):
    H = s.z_f - s.z_t
    a, c = s._section(h * (1 + 1e-6), H, s.b), s._section(h * (1 - 1e-6), H, s.b)
    lam = -((a["S"] - c["S"]) / (2e-6 * h)) / ((a["E"] - c["E"]) / (2e-6 * h))
    if RULE.startswith("depth"):       # no derivative of the section: lam = kappa S / h
        lam = float(RULE[5:] or 10.0 / 3.0) * 0.5 * (a["S"] + c["S"]) / h
    dn = s._down
    low = np.where(dn >= 0, lam[np.where(dn >= 0, dn, 0)], lam)
    lr = {"upper": lam, "max": np.maximum(lam, low)}.get(RULE, 0.5 * (lam + low))
    r = np.maximum(s._Ldown * lr, 1e-8)
    return np.where(r < 1e-4, 0.5 + r / 12.0, 1.0 / -np.expm1(-r) - 1.0 / r)

for bed in BEDS:
    BEDS_S = BEDS[bed]
    for dx, length in ((1000.0, 20e3), (100.0, 20e3), (10.0, 2e3)):
        s, x, zt_of, xb = make(bed, dx, length)
        cache = os.path.join(os.environ.get("CACHE", here), "ref_%s_%g.npz" % (bed, length))
        if os.path.exists(cache):
            d = np.load(cache); xr, hr, jumps = d["xr"], d["hr"], d["jumps"]
        else:
            xr, hr, hc, hn_in, hn_out, jumps = reference(s, zt_of, length)
            np.savez(cache, xr=xr, hr=hr, jumps=np.asarray(jumps, float))
        ref = hr[np.searchsorted(xr, x)]
        away = np.abs(x - xb) > 500.0
        for xj in jumps: away &= np.abs(x - xj) > 500.0
        start = s.h.copy()
        print("%s, dx %g m on %g km" % (bed, dx, length / 1e3))
        for opt in ((4.0, 0.8), (10.0, 1.0)):
            s._inertia_fade = opt
            for label in ("0.5", "1", "fitted", "newton"):
                s.h = start.copy(); s._friction_weight = {"0.5": 0.5, "1": 1.0}.get(label, 0.5)
                s._friction_fit = 10.0 / 3.0 if label == "newton" else None
                ok, passes = True, 0
                if label != "fitted":
                    count = [0]; rows = s._energy_rows
                    def counted(*a, **k):
                        if a[4:] == (True,) or k.get("partials"): count[0] += 1
                        return rows(*a, **k)
                    s._energy_rows = counted
                    h, ok = s._flow_only(tol=1e-9, max_iter=200)
                    s._energy_rows = rows; passes = count[0] - 1
                else:
                    s._friction_weight = psi_of(s, s.h)
                    for passes in range(1, 41):
                        h, ok1 = s._flow_only(tol=1e-9, max_iter=200); ok &= bool(ok1)
                        change = np.max(np.abs(h - s.h)); s.h = h
                        s._friction_weight = psi_of(s, h)
                        if change < 1e-9: break
                    else: ok = False
                err = np.abs(h - ref) / ref; k = int(np.argmax(err))
                pw = s._friction_weight if label == "fitted" else s._fitted_weight(s._section(h, s.z_f - s.z_t, s.b), h)[0][:-1] if label == "newton" else None
                print("   fading m %g F_T %g, weight %-6s ok %s passes %3d | max %.4f at %7.3f km | far %.4f | wrong %6.0f m%s"
                      % (opt + (label, "yes" if ok else "NO ", passes, err[k], x[k] / 1e3,
                                err[away].max() if away.any() else np.nan, (err > 0.05).sum() * dx,
                                "" if pw is None else " | weight %.3f to %.3f" % (pw.min(), pw.max()))), flush=True)
        s._inertia_fade = None; s._friction_fit = None
