"""
The step's stability quantity with the corrected fitted length, against its closed form, and the
stability condition it gives, against solves without the floor.

(1) In bank (the gravel section of the mixed-regime suite, deep banks), at depths 0.3 to 3 critical
    depths and reaches 1, 10, 100, 1000 m: n of the solver (``_floor_parts``: dE/dh + (psi - 1/2) L s,
    psi from X / (kappa S)) against
        n = (L s / 2) coth(L s / (2 e))  (e = dE/dh > 0),   n = e + L s / 2  (e <= 0, psi = 1),
    e and s = -dS/dh by central differences of the solver's own section.
(2) The seven uniform cases U_Fr*, nodes 1000, 100, 10 m, the fitted weight, no floor: whether the flow
    solve reaches one answer from two starts (1.0 and 1.3 times the start), against the condition
    n > 0 at normal depth, i.e. Fr^2 < 1 + L s / 2 above critical (always below it), and the old
    length's Fr^2 < (r / 2) coth(r / 2), r = kappa L S / h.
Run: cd tests && PYTHONPATH=../src:. python ../docs/analysis-floor-exact/condition.py
"""
import warnings
import numpy as np
warnings.simplefilter("ignore")
import mixed_regime_cases as C

FIT = 10.0 / 3.0
s, x = C.solver(C.CASES["U_Fr0.5"], 100.0)
s._friction_fit, s._fit_length = FIT, "exact"
n = s._n
H = np.full(n, C.DEEP)
b = s.b.copy()
hc = ((C.Q0 / C.B0) ** 2 / C.G) ** (1.0 / 3.0)
worst = 0.0
for L in (1.0, 10.0, 100.0, 1000.0):
    s._Ldown = np.full(n, L)
    for f in np.exp(np.linspace(np.log(0.3), np.log(3.0), 37)):
        h = np.full(n, f * hc)
        e, fr = s._floor_parts(h, H, b)
        d = 1e-5 * h
        Sa = s._floor_raw(h + d, H, b)[1]
        Sb = s._floor_raw(h - d, H, b)[1]
        sl = (Sb - Sa) / (2 * d)
        Ls = L * sl[0]
        ee = e[0]
        closed = 0.5 * Ls / np.tanh(0.5 * Ls / ee) if ee > 0 else ee + 0.5 * Ls
        worst = max(worst, abs(ee + fr[0] - closed) / max(1.0, abs(closed)))
print("(1) in bank, n of the solver against the closed form: largest difference %.2e (relative above 1)" % worst)

print("(2) uniform cases, fitted weight, no floor: one answer from two starts, and the conditions at normal depth")
print("  case        dx     Fr^2   1+Ls/2   (r/2)coth(r/2)   exact: pred / solve    depth: pred / solve")
sec = C.gravel_section()
agree = {"exact": 0, "depth": 0}
for dx in (1000.0, 100.0, 10.0):
    for name in [k for k in C.CASES if k.startswith("U_")]:
        Fr = float(name[4:])
        h = ((C.Q0 / C.B0) ** 2 / (C.G * Fr * Fr)) ** (1.0 / 3.0)
        S = sec.S(h, C.DEEP, C.B0, C.VALLEY, C.Q0)
        d = 1e-6 * h
        s_ = (sec.S(h - d, C.DEEP, C.B0, C.VALLEY, C.Q0) - sec.S(h + d, C.DEEP, C.B0, C.VALLEY, C.Q0)) / (2 * d)
        Ls = dx * s_
        r = FIT * dx * S / h
        Psi = 0.5 * r / np.tanh(0.5 * r)
        pred = {"exact": Fr * Fr < 1.0 + 0.5 * Ls, "depth": Fr * Fr < Psi}
        got = {}
        for mode in ("exact", "depth"):
            sv, xv = C.solver(C.CASES[name], dx)
            sv._energy_floor, sv._friction_fit, sv._outlet_fit, sv._fit_length = None, FIT, True, mode
            st = sv.h.copy()
            out = []
            for fac in (1.0, 1.3):
                sv.h = fac * st
                out.append(sv._flow_only(tol=1e-9, max_iter=200))
            got[mode] = bool(out[0][1] and out[1][1] and np.max(np.abs(out[0][0] - out[1][0])) < 1e-6)
            agree[mode] += pred[mode] == got[mode]
        print("  %-10s %5g  %6.3f  %7.3f  %8.3f          %-5s / %-5s          %-5s / %-5s" % (
            name, dx, Fr * Fr, 1 + 0.5 * Ls, Psi, pred["exact"], got["exact"], pred["depth"], got["depth"]))
print("  prediction right: exact %d of 21, depth %d of 21" % (agree["exact"], agree["depth"]))
