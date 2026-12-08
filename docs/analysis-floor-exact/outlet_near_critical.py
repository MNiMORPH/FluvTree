"""
L_Fr0.95_high (Froude 0.95, level 1.5 normal depths at base level): the error at the last nodes, against
(1) the suite's reference (HEC-RAS's method on 2-m nodes) and (2) the same method on 0.05-m nodes over the
last 200 m (the subcritical branch from base level; a finer truth for the outlet's backwater), for the
fitted length "depth" and "exact", without and with the floor (mu 0.1), dx 10 and 50 m. Then, at the
outlet reach, the weight psi* that makes the step exact on the fine profile,
    psi* = (S_bar - S_d) / (S_u - S_d),  S_bar the mean friction slope over the reach,
against the fitted pair's psi with each length (ends: the fine profile's depth at the outlet node, and
the level).
Run: cd tests && PYTHONPATH=../src:. python ../docs/analysis-floor-exact/outlet_near_critical.py
"""
import os, warnings
import numpy as np
from scipy.optimize import brentq
warnings.simplefilter("ignore")
import mixed_regime_cases as C

name = "L_Fr0.95_high"
case = C.CASES[name]
sec = C.gravel_section()
with np.load(os.path.join("golden", "mixed_regime_reference.npz")) as f:
    REF = {k: f[k] for k in f.files}

# the fine profile over the last 200 m: the reference's subcritical step on 0.05-m nodes
dxf = 0.05
xf = np.arange(C.LENGTH - 200.0, C.LENGTH + 0.5 * dxf, dxf)
z = case.zt(xf); Hh = case.H(xf); b = case.b(xf); B = case.B(xf); Q = case.Q(xf)
hf = np.empty(xf.size)
hf[-1] = float(case.level)
E = lambda j, h: sec.E(h, Hh[j], b[j], B[j], Q[j])
Sf = lambda j, h: sec.S(h, Hh[j], b[j], B[j], Q[j])
hc = ((Q[0] / b[0]) ** 2 / C.G) ** (1.0 / 3.0)
for j in range(xf.size - 2, -1, -1):
    rhs = z[j + 1] + E(j + 1, hf[j + 1]) + 0.5 * Sf(j + 1, hf[j + 1]) * dxf
    hf[j] = brentq(lambda h: z[j] + E(j, h) - 0.5 * Sf(j, h) * dxf - rhs, hc, 60.0, xtol=1e-14)
fine = lambda xs: np.interp(xs, xf, hf)
S0 = case.S0(np.array([0.0]))[0]
hn = brentq(lambda h: Sf(0, h) - S0, 1e-3, 10.0, xtol=1e-14)
print("normal depth %.5f m, level %.5f m, critical %.5f m, S0 %.4e" % (hn, case.level, hc, S0))
print("fine profile: h - h_n at 1, 2, 5, 10, 20, 50 m above base level: " + ", ".join(
    "%.3e" % (fine(C.LENGTH - d) - hn) for d in (1, 2, 5, 10, 20, 50)))
ref2 = lambda xs: REF["depth_" + name][np.searchsorted(REF["x"], xs)]
print("2-m reference (stored every 10 m) less the fine one at 10, 50 m above base level: " + ", ".join(
    "%.3e" % (ref2(np.array([C.LENGTH - d]))[0] - fine(C.LENGTH - d)) for d in (10, 50)))

for dx in (10.0, 50.0):
    for floor in (None, 0.1):
        for mode in ("depth", "exact"):
            s, x = C.solver(case, dx)
            s._fit_length, s._energy_floor, s._friction_fit, s._outlet_fit = mode, floor, 10.0 / 3.0, True
            h, ok = s._flow_only(tol=1e-11, max_iter=200)
            k = np.arange(x.size - 4, x.size)
            print("dx %4g floor %-4s %-5s conv %s  h - fine at the last 4 nodes [m]: %s   rel. to 2-m ref: max %.4g" % (
                dx, floor, mode, ok, " ".join("%+.2e" % v for v in h[k] - fine(x[k])),
                np.max(np.abs(h - ref2(x)) / ref2(x))))

# the weight that makes the outlet reach exact, on the fine profile
kap = 10.0 / 3.0
for dx in (2.0, 10.0, 50.0):
    xu = C.LENGTH - dx
    m = xf >= xu - 1e-9
    Sx = np.array([Sf(j, hf[j]) for j in np.flatnonzero(m)])
    Sbar = np.trapezoid(Sx, xf[m]) / dx
    hu, hd = fine(xu), float(case.level)
    Su, Sd = Sf(0, hu), Sf(0, hd)
    psi_star = (Sbar - Sd) / (Su - Sd)
    s, x = C.solver(case, dx)
    Hn = np.array([C.DEEP]); bn = np.array([C.B0]); Qn = np.array([C.Q0]); Bn = np.array([C.VALLEY])
    out = []
    for mode in ("depth", "exact"):
        s._fit_length = mode
        Xu = s._fit_depth(np.array([hu]), Hn, bn, Qn, Bn)[0][0]
        Xd = s._fit_depth(np.array([hd]), Hn, bn, Qn, Bn)[0][0]
        lu, ld = Xu / Su, Xd / Sd
        rho = lu * ld / ((lu + ld) * kap * dx * 0.5)
        r = 1.0 / rho
        out.append(1.0 / (-np.expm1(-r)) - 1.0 / r)
    print("dx %4g  outlet reach: h_u %.5f (fine)  psi* %.4f  psi(depth) %.4f  psi(exact) %.4f" % (
        dx, hu, psi_star, out[0], out[1]))
