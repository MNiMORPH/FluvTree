"""Diagnostic (d) with (b)'s check: does a lone uniform reach (no junction, its head supplied at its
capacity, normal flow at its outlet) grow or damp a small odd-even bed perturbation?

The reach of reach.py (30 nodes of 100 m at Beaver Creek's discharge and slope). An odd-even
perturbation a (-1)^j is added to the thalweg at nodes 5-24, either alone ("bed": the bank height
alternates with it) or with the floodplain ("valley"), on the bankfull start (banks + 0) or with the
banks raised 0.3 m (the flow 0.3 m in bank). One backward-Euler step of dt; the odd-even amplitude of
the thalweg's departure from the unperturbed run, over nodes 7-22, after the step over before it:
the measured amplification G. Against it the linear model of NOTES.md (Sect. "Linear analysis"),
    G = 1 / (1 + sigma dt),  sigma = 20 q / (h (1 - lambda) L [2 (1 - Fr^2) + L s (2 psi - 1)]),
q the capacity per unit channel width, s = (10/3) S / h, psi the reach's friction weight.
Run: python diag_d_uniform.py
"""
import warnings
import numpy as np
import reach
from reach import YR, oe_amp
warnings.simplefilter("ignore")
np.set_printoptions(precision=4, suppress=True, linewidth=200)
from fluvtree.solvers.evolving_channel import _fitted_psi

N, P, M = 30, np.arange(5, 25), np.arange(7, 23)


def sigma_model(s, fit):
    sec = s._section(s.h, s.z_f - s.z_t, s.b)
    j = N // 2
    h, S, b, Q = s.h[j], sec["S"][j], s.b[j], s._Qn[j]
    q = (sec["Qc"][j] + sec["Qf"][j]) / b
    Fr2 = (Q / (b * h)) ** 2 / (s.g * h) if hasattr(s, "g") else (Q / (b * h)) ** 2 / (9.805 * h)
    L = s._Ldown[j]
    sl = (10.0 / 3.0) * S / h
    psi = 0.5 if fit is None else float(_fitted_psi(1.0 / (fit * L * S / h))[0])
    return 20.0 * q / (h * (1.0 - s.lambda_p) * L * (2.0 * (1.0 - Fr2) + L * sl * (2.0 * psi - 1.0))), \
        dict(h=h, S=S, q=q, Fr2=Fr2, Ls=L * sl, psi=psi)


def one(dt, a, mode, extra, fit, dx=100.0):
    out = []
    for amp in (0.0, a):
        net, s = reach.build(n=N, dx=dx, extra=extra, fit=fit)
        zt, zf = s.z_t.copy(), s.z_f.copy()
        p = np.zeros(N)
        p[P] = amp * (-1.0) ** P
        s.z_t = zt + p
        if mode == "valley":
            s.z_f = zf + p
        z_before = s.z_t.copy()
        s.evolve(1, dt)
        out.append((z_before, s.z_t.copy(), s.last_substeps))
    (b0, a0, _), (b1, a1, parts) = out
    before, after = oe_amp(b1 - b0, M), oe_amp(a1 - a0, M)
    return after / before, parts, s


if __name__ == "__main__":
    print(__doc__)
    for fit in (None, 10.0 / 3.0):
        _, s = reach.build(n=N, fit=fit)
        sig, par = sigma_model(s, fit)
        print("friction_fit %s: %s  sigma %.3e /s (e-folding %.4f yr)" % (
            fit, {k: round(float(v), 5) for k, v in par.items()}, sig, 1.0 / sig / YR))
        for extra in (0.0, 0.3):
            for mode in ("valley", "bed"):
                for a in (0.001, 0.05):
                    row = []
                    for dt_yr in (1e-4, 1e-3, 1e-2, 0.1, 1.0):
                        try:
                            G, parts, _ = one(dt_yr * YR, a, mode, extra, fit)
                            row.append("%7.4f(%d)" % (G, parts))
                        except Exception as e:
                            row.append("  FAIL   ")
                    model = ["%7.4f" % (1.0 / (1.0 + sig * d * YR)) for d in (1e-4, 1e-3, 1e-2, 0.1, 1.0)]
                    print("  banks +%.1f %-6s a %.3f  G at dt 1e-4..1 yr: %s | model %s" % (
                        extra, mode, a, " ".join(row), " ".join(model)))
