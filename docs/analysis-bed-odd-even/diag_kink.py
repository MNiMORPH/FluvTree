"""The linear model's two flow quantities at Beaver Creek's section as the water rises through the
bank top: e = dE/dh (E the divided section's specific energy, with its velocity-distribution
coefficient, as the solver's section gives it) and s = -dS/dh (S its friction slope), by central
differences of the solver's own `_section`, at depths over the bank top y = h - H from -5 cm to
+20 cm (bank height H = 0.4274 m, the bankfull start), and the channel's transport sensitivity
m = d ln Q_s,c / dh at fixed discharge. With them the model's odd-even rate (NOTES.md, linear
analysis, eq. for sigma with the transport sensitivity in place of -5/h):
    sigma = -4 m q / ((1 - lambda) L [2 e + L s (2 psi - 1)])
for psi = 1/2 (no fit) and psi = 0.65 (the fitted weight in bank). A negative sigma is an odd-even
mode that grows; under backward Euler a step with sigma dt < -1 turns it over (G < 0), and one with
-2 < sigma dt < -1 turns it over and grows it (G < -1).
Run: python diag_kink.py
"""
import warnings
import numpy as np
import reach
warnings.simplefilter("ignore")
np.set_printoptions(precision=4, suppress=True, linewidth=200)
net, s = reach.build(n=5)
H0, b0 = float((s.z_f - s.z_t)[2]), float(s.b[2])
n = s._n
H, b = np.full(n, H0), np.full(n, b0)
L = 100.0


def sec(h):
    r = s._section(np.full(n, h), H, b)
    return r["E"][2], r["S"][2], r["Qc"][2] + r["Qf"][2], r["Qc"][2]


print(__doc__)
print("H %.4f m, b %.3f m, B %.0f m" % (H0, b0, s._Bn[2]))
print("%8s %9s %10s %9s %10s %11s %11s" % ("y [m]", "e", "L s", "m [1/m]", "Qs [m3/s]", "sigma psi.5", "sigma psi.65"))
for y in (-0.05, -0.02, -0.01, -0.003, 0.001, 0.003, 0.01, 0.02, 0.03, 0.05, 0.1, 0.2):
    h = H0 + y
    d = 1e-5
    Ep, Sp, Qp, Qcp = sec(h + d)
    Em, Sm, Qm, Qcm = sec(h - d)
    E0, S0, Q0, Qc0 = sec(h)
    e = (Ep - Em) / (2 * d)
    sl = -(Sp - Sm) / (2 * d)
    m = (np.log(Qp) - np.log(Qm)) / (2 * d)
    q = Q0 / b0
    out = []
    for psi in (0.5, 0.6465):
        out.append(-4.0 * m * q / ((1 - s.lambda_p) * L * (2 * e + L * sl * (2 * psi - 1))))
    print("%8.3f %9.4f %10.4f %9.3f %10.3e %11.3e %11.3e" % (y, e, L * sl, m, Q0, out[0], out[1]))
