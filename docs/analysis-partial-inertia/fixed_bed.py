"""Steady flow over a FIXED bed through critical flow: the solver's energy
equation (flow alone, `_flow_only`), with and without the fading of the
velocity head, against an independent mixed-regime reference.

Channel: rectangular, 100 m wide, in bank (banks 30 m), 100 m3/s, the gravel
closure's roughness (D = 0.03 m). Beds (break of slope in the middle):
  uniform   slope 0.02 throughout (supercritical normal flow)
  break     0.002 then 0.02 (critical flow at the break; no jump)
  jump      0.02 then 0.002 (a hydraulic jump)
Downstream boundary: normal flow (the solver's default).

Reference (this script, not the solver): on nodes 2 m apart, the standard step
with the UNFADED specific energy and the solver's own friction slope, marched
upstream on the subcritical branch from the outlet and from every critical
control, and downstream on the supercritical branch from the head and from
every control; at each node the branch of greater specific force
q^2 / (g h) + h^2 / 2 (the method of HEC-RAS for a mixed regime). A jump is
then a step from one node to the next.

Solver: nodes `dx` apart, started (a) at each node's own normal depth, (b) at
1.3 times that. Options: none (the solver as it is), and the fading
sigma = 1 - (Fr / F_T)^m with (m, F_T) = (10, 1), (4, 1), (4, 0.8: the defaults
of HEC-RAS).

Columns: ok = Newton converged to 1e-9 m (both starts: a, b); it = iterations
(a, b); max = largest |h - h_ref| / h_ref at the nodes, and its x [km];
far = the same more than 500 m from the break (for the jump: from the break
and from the reference's jump); wrong = length of channel [m] where the
depth is off by more than 5 % (nodes times dx); a-b = largest difference
between the solutions from the two starts [m].
Environment PSI: the weight of the upper node's friction slope in the standard
step (`_friction_weight`; default 0.5, the mean of the two nodes).
Run from the repository root: PYTHONPATH=src python docs/analysis-partial-inertia/fixed_bed.py"""
import os, sys, warnings
import numpy as np
from scipy.optimize import brentq, minimize_scalar
sys.path.insert(0, "tests")
from fluvtree.processes import build_network
from fluvtree.closures.gravel import GravelClosure
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver

Q, b, BANK, G = 100.0, 100.0, 30.0, 9.805
C = GravelClosure(D=0.03)
BEDS = {"uniform": (0.02, 0.02), "break": (0.002, 0.02), "jump": (0.02, 0.002)}
OPTIONS = (None, (10.0, 1.0), (4.0, 1.0), (4.0, 0.8))


def make(bed, dx, length):
    Su, Sd = BEDS[bed]
    x = np.arange(0.0, length - 0.5 * dx, dx)
    xb = 0.5 * length                                  # the break
    zt_of = lambda xx: np.where(xx < xb, Sd * (length - xb) + Su * (xb - xx), Sd * (length - xx))
    zt = zt_of(x)
    nw = build_network([[]], [[]], x=[x], z=[zt + BANK], Q=[np.full(x.size, Q)],
                       B=[np.full(x.size, 3.0 * b)], S0=Sd, x_bl=length, z_bl=BANK, Q_s_0=1.0)
    nw.set_segment_field(0, "b_engineered", np.full(x.size, b))
    nw.set_segment_field(0, "thalweg", zt)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = EvolvingChannelSolver(nw, C, Xi=0.1, width="fixed")
    return s, x, zt_of, xb


def reference(s, zt_of, length, dxr=2.0):
    """Mixed-regime profile on nodes dxr apart (see the header)."""
    one = np.ones(1)
    sec = lambda h: s._section(np.array([h]), BANK * one, b * one, Q * one, 3.0 * b * one, rouse=False)
    E = lambda h: float(sec(h)["E"][0])
    Sf = lambda h: float(sec(h)["S"][0])
    hc = minimize_scalar(E, bounds=(1e-3, 20.0), method="bounded", options=dict(xatol=1e-12)).x
    x = np.arange(0.0, length + 0.5 * dxr, dxr)
    z = zt_of(x)
    slope = np.append(-np.diff(z) / dxr, BEDS_S[1])
    normal = lambda S: brentq(lambda h: Sf(h) - S, 1e-4, 50.0, xtol=1e-13)
    n = x.size
    sub, sup = np.full(n, np.nan), np.full(n, np.nan)
    hn_out, hn_in = normal(BEDS_S[1]), normal(BEDS_S[0])
    sub[-1] = hn_out if hn_out > hc else hc
    for j in range(n - 2, -1, -1):                    # upstream, subcritical branch
        rhs = z[j + 1] + E(sub[j + 1]) + 0.5 * Sf(sub[j + 1]) * dxr
        f = lambda h: z[j] + E(h) - 0.5 * Sf(h) * dxr - rhs
        sub[j] = brentq(f, hc, 50.0, xtol=1e-13) if f(hc) < 0 else hc
    control = np.isclose(sub, hc, rtol=0, atol=1e-10)
    if hn_in < hc:
        sup[0] = hn_in
    for j in range(n - 1):                            # downstream, supercritical branch
        if np.isnan(sup[j]):
            if control[j]:
                sup[j] = hc
            else:
                continue
        rhs = z[j] + E(sup[j]) - 0.5 * Sf(sup[j]) * dxr
        f = lambda h: z[j + 1] + E(h) + 0.5 * Sf(h) * dxr - rhs
        sup[j + 1] = brentq(f, 1e-4, hc, xtol=1e-13) if f(hc) < 0 and f(1e-4) > 0 else hc
    q = Q / b
    M = lambda h: q * q / (G * h) + 0.5 * h * h
    h = np.where(np.isnan(sup) | (M(sub) >= M(np.where(np.isnan(sup), sub, sup))), sub, sup)
    fast = h < hc - 1e-9
    jumps = x[1:][fast[:-1] & ~fast[1:]]
    return x, h, hc, hn_in, hn_out, jumps


print(__doc__)
if os.environ.get("PSI"): print("friction weight of the upper node: %s" % os.environ["PSI"])
for bed in BEDS:
    BEDS_S = BEDS[bed]
    for dx, length in ((1000.0, 20e3), (100.0, 20e3), (10.0, 2e3)):
        s, x, zt_of, xb = make(bed, dx, length)
        if os.environ.get("PSI"):       # weight of the upper node's friction slope (default 0.5)
            s._friction_weight = float(os.environ["PSI"])
        xr, hr, hc, hn_in, hn_out, jumps = reference(s, zt_of, length)
        ref = hr[np.searchsorted(xr, x)]
        fr = lambda h: Q / (b * h) / np.sqrt(G * h)
        print("%s, dx %g m on %g km: normal depth %.4f m (Fr %.2f) then %.4f m (Fr %.2f); critical depth %.4f m; "
              "reference supercritical at %d of %d nodes; jump at x = %s km"
              % (bed, dx, length / 1e3, hn_in, fr(hn_in), hn_out, fr(hn_out), hc, int((ref < hc - 1e-9).sum()), x.size,
                 ", ".join("%.3f" % (v / 1e3) for v in jumps) or "none"))
        away = np.abs(x - xb) > 500.0
        for xj in jumps:
            away &= np.abs(x - xj) > 500.0
        start = s.h.copy()
        for opt in OPTIONS:
            s._inertia_fade = opt
            sols, oks, its = [], [], []
            for f in (1.0, 1.3):
                s.h = f * start
                count = [0]; rows = s._energy_rows
                def counted(*a, **k):
                    if a[4:] == (True,) or k.get("partials"): count[0] += 1
                    return rows(*a, **k)
                s._energy_rows = counted
                h, ok = s._flow_only(tol=1e-9, max_iter=200)
                s._energy_rows = rows
                sols.append(h); oks.append(bool(ok)); its.append(count[0] - 1)
            h = sols[0]
            err = np.abs(h - ref) / ref
            k = int(np.argmax(err))
            dE = (s._section(h * (1 + 1e-6), s.z_f - s.z_t, s.b)["E"] - s._section(h * (1 - 1e-6), s.z_f - s.z_t, s.b)["E"]) / (2e-6 * h)
            print("   fading %-11s ok %s %s it %3d %3d | max %.4f at %7.3f km | far %.4f | wrong %6.0f m | a-b %.1e m | least dE/dh %+.3f"
                  % ("none" if opt is None else "m %g F_T %g" % opt, "yes" if oks[0] else "NO ", "yes" if oks[1] else "NO ",
                     its[0], its[1], err[k], x[k] / 1e3, err[away].max() if away.any() else np.nan,
                     (err > 0.05).sum() * dx, np.max(np.abs(sols[0] - sols[1])), dE.min()), flush=True)
        s._inertia_fade = None; s.h = start
