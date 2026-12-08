"""The linear model of DERIVATION.md evaluated: the odd-even bed mode's rate sigma and its
backward-Euler amplification G = 1 / (1 + sigma dt), and the step's real-space roots (how a forced
change at one node is passed to its neighbors in one step: a negative root alternates).

    sigma(r) = -q m (1 - 1/r)(1 - r) Phi(r) / ((1 - lambda) L D(r)),
    D(r) = e (1 - r) + L s (psi + (1 - psi) r),
    Phi(r) = 1 + (w_a / 2)(1 - 1/r) + (w_b / 2)(r - 1),
    w_a = theta (1 - kappa) / 2, w_b = theta (1 + kappa) / 2, theta = 1 (no fit) or 2 (1 - psi),
    e = dE/dh, s = -dS/dh, m = d ln q / dh at fixed discharge, q the load per unit channel width.

Real-space roots of one step of dt: rho^2 (1 - lambda) L D(rho) / dt = -q m (rho - 1)^2 rho Phi(rho)
(a quartic). Part 1: Beaver Creek in bank (wide channel, Manning, Engelund-Hansen: m = -5/h,
s = (10/3) S / h, e = 1 - Fr^2) over dt, L and Froude number (the Froude number varied at the
creek's h, S by the velocity head alone). Part 2: the creek's section over its banks with e, s, m
from diag_kink_output.txt.
Run: python linear_model.py
"""
import numpy as np
from fluvtree.solvers.evolving_channel import _fitted_psi  # noqa: E402  (path set by reach)
YR = 3.15576e7
LAM = 0.35


def psi_of(L, S, h, fit):
    return 0.5 if fit is None else float(_fitted_psi(1.0 / (fit * L * S / h))[0])


def parts(fit, psi, kappa=0.0):
    theta = 1.0 if fit is None else 2.0 * (1.0 - psi)
    return theta * (1 - kappa) / 2, theta * (1 + kappa) / 2


def sigma_oe(q, m, e, Ls, psi, L, wa, wb):
    return -4.0 * q * m * (1.0 + wa - wb) / ((1 - LAM) * L * (2 * e + Ls * (2 * psi - 1)))


def roots(q, m, e, s, psi, L, wa, wb, dt):
    # rho^2 (1-lam) L [e (1 - rho) + L s (psi + (1 - psi) rho)] / dt + q m (rho - 1)^2 rho Phi(rho) = 0
    c = (1 - LAM) * L / dt
    D = np.poly1d([L * s * (1 - psi) - e, e + L * s * psi])          # in rho
    rPhi = np.poly1d([wb / 2, 1 + wa / 2 - wb / 2, -wa / 2])
    P = c * np.poly1d([1, 0, 0]) * D + q * m * np.poly1d([1, -2, 1]) * rPhi
    return np.sort_complex(P.r)


if __name__ == "__main__":
    import reach  # noqa: F401  (sys.path)
    print(__doc__)
    h, S, q = 0.42739, 0.00238, 0.0004 / 15.0377 * 1.0
    print("Part 1: in bank, h %.4f m, S %.5f, q %.3e m2/s" % (h, S, q))
    for fit in (None, 10.0 / 3.0):
        print(" friction_fit", fit)
        for L in (25.0, 50.0, 100.0, 200.0, 400.0):
            for Fr2 in (0.2, 0.5, 0.9):
                psi = psi_of(L, S, h, fit)
                wa, wb = parts(fit, psi)
                e, s, m = 1 - Fr2, (10 / 3) * S / h, -5 / h
                sig = sigma_oe(q, m, e, L * s, psi, L, wa, wb)
                G = ["%.4f" % (1 / (1 + sig * d * YR)) for d in (1e-3, 1e-2, 0.1, 1.0)]
                A = (e - (1 - psi) * L * s) / (e + psi * L * s)
                rr = roots(q, m, e, s, psi, L, wa, wb, 0.1 * YR)
                neg = [r.real for r in rr if abs(r.imag) < 1e-9 and r.real < 0]
                print("  L %5.0f Fr^2 %.1f psi %.3f  sigma %.3e /s  G(dt 1e-3, 1e-2, 0.1, 1 yr) %s  flow A %+.3f"
                      "  negative roots at dt 0.1 yr %s" % (L, Fr2, psi, sig, " ".join(G), A,
                                                             np.round(neg, 3)))
    print("Part 2: over the banks (diag_kink_output.txt), L 100 m, no fit (psi 1/2) and psi 0.65")
    L = 100.0
    for y, e, Ls, m, Qs in ((-0.01, 0.7819, 2.0568, -13.177, 4.643e-4), (0.001, 0.5151, 2.8689, -23.835, 3.997e-4),
                            (0.003, 0.2438, 3.8251, -35.198, 3.765e-4), (0.01, -0.1108, 5.0813, -58.027, 2.692e-4),
                            (0.02, 0.0182, 4.6719, -72.815, 1.383e-4), (0.03, 0.3164, 3.5586, -77.216, 6.492e-5),
                            (0.05, 0.7265, 1.7495, -72.895, 1.422e-05)):
        for psi, fit in ((0.5, None), (0.6465, 10 / 3)):
            wa, wb = parts(fit, psi)
            qq = Qs / 15.0377
            sig = sigma_oe(qq, m, e, Ls, psi, L, wa, wb)
            A = (e - (1 - psi) * Ls) / (e + psi * Ls)
            G = ["%+.3f" % (1 / (1 + sig * d * YR)) for d in (1e-3, 1e-2, 0.1)]
            print("  y %+.3f psi %.3f  e %+.3f  sigma %+.3e /s  G(dt 1e-3, 1e-2, 0.1 yr) %s  flow A %+.3f  depth per odd-even bed %+.1f"
                  % (y, psi, e, sig, " ".join(G), A, -2.0 / (2 * e + Ls * (2 * psi - 1))))
