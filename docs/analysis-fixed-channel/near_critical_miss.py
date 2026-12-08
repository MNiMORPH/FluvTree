"""Why the backwater at Froude 0.95 on 10-m nodes is off under the fading.

Case L_Fr0.95_high (uniform bed, normal flow at Froude 0.95, water level at
base level 1.5 times the normal depth), nodes 10 m apart, fitted friction
weight (kappa 10/3), second-order outlet reach. Three flow-only solves: no
fading; the fading (m 10, F_T 1); that fading ending at the cell's limit.
Reference depths: tests/golden/mixed_regime_reference.npz.

Columns of the first table
  error        largest |h - h_ref| / h_ref over all nodes
  at [m]       distance above base level of that node
  length [m]   distance above base level at which the depth's excess over
               the normal depth has fallen to 1/e of its excess at the node
               nearest base level
Second table: the seven nodes nearest base level. Depths [m]; Fr and sigma
are those of the reference depth, Fr = 0.95 (h_n / h)^1.5, sigma = 1 - Fr^10.
Third table, at the normal flow of the case (F = Fr^2 = 0.9025), from the
formulas of docs/NOTE-velocity-head-fade.md for a rectangular section in bank:
  sigma        share of the velocity head kept, 1 - (F / Psi)^(m/2), F_T = 1
  dE/dh        1 - F + (3k - 1)/2 F^k / Psi^(m/2), k = m/2 + 1 (Psi held fixed)
  e h/(k S)    decay length of a departure from normal depth that the
               linearized step gives, with kappa = 10/3 [m]
Run: PYTHONPATH=src:tests python docs/analysis-fixed-channel/near_critical_miss.py
(at commit a308133 or before: the fading it measures was removed 2026-12-04)
"""
import sys
import numpy as np
sys.path.insert(0, "tests")
import mixed_regime_cases as C
import test_fixed_channel_flow as T

print(__doc__)
name, dx = "L_Fr0.95_high", 10.0
case = C.CASES[name]


def length(xo, h, hn):
    order = np.argsort(xo)
    exc = (h[order] - hn) / (h[order][0] - hn)
    return xo[order][np.argmax(exc < np.exp(-1.0))]


rows = (("no fading", None, None), ("fading (10, 1)", (10.0, 1.0), None),
        ("fading to the limit", (10.0, 1.0), "limit"))
print("%-22s %10s %10s %8s %11s" % ("form", "converged", "error", "at [m]", "length [m]"))
keep = {}
for label, fade, ff in rows:
    ((h, ok), _), ref, _ = T.solve(name, dx, fade, T.FIT, ff)
    _, x = C.solver(case, dx)
    xo = C.LENGTH - x
    hn = ref[0]                                   # at the head: normal depth
    err = np.abs(h - ref) / ref
    keep[label] = h
    i = np.argmax(err)
    print("%-22s %10s %10.4f %8.0f %11.0f" % (label, ok, err[i], xo[i], length(xo, h, hn)))
print("%-22s %10s %10s %8s %11.0f" % ("reference", "", "", "", length(xo, ref, hn)))

print("\n%8s %9s %9s %9s %9s %6s %6s" % ("x [m]", "reference", "no fading", "fading", "to limit", "Fr", "sigma"))
for i in np.argsort(xo)[:7]:
    Fr = 0.95 * (hn / ref[i]) ** 1.5
    print("%8.0f %9.4f %9.4f %9.4f %9.4f %6.3f %6.3f" % (xo[i], ref[i], keep["no fading"][i],
          keep["fading (10, 1)"][i], keep["fading to the limit"][i], Fr, 1.0 - Fr ** 10))

S0 = float(case.S0(np.array([0.0]))[0])
kappa, F, m = 10.0 / 3.0, 0.95 ** 2, 10.0
r = kappa * dx * S0 / hn
Psi = 0.5 * r / np.tanh(0.5 * r)
k = 0.5 * m + 1.0
print("\nnormal depth %.4f m, bed slope %.6f, r %.4f, Psi(r) %.4f" % (hn, S0, r, Psi))
print("%-22s %8s %8s %10s" % ("form", "sigma", "dE/dh", "e h/(k S)"))
for label, P in (("no fading", None), ("fading (10, 1)", 1.0), ("fading to the limit", Psi)):
    if P is None:
        sig, e = 1.0, 1.0 - F
    else:
        sig = 1.0 - (F / P) ** (0.5 * m)
        e = 1.0 - F + 0.5 * (3.0 * k - 1.0) * F ** k / P ** (0.5 * m)
    print("%-22s %8.4f %8.4f %10.0f" % (label, sig, e, e * hn / (kappa * S0)))
