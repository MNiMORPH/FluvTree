"""
Checks of trial_evolve_state.py (the build's fitted depth weight, state-dependent, in evolve with two flows)
on the Beaver Y at the perturbed state of test_two_flow.py's coupled-Jacobian test, normal flow and the level
0.3 m up: (1) its reach rows against the flow solve's rows (`_energy_rows_two`, split_weight "fitted",
friction_fit 10/3) at the same state, rows of the reaches only (the outlet's differs by design: evolve's has
no fitted outlet); (2) its coupled Jacobian against central differences; (3) the same with the terms
through psi_h left out (does the check bite).
Run: PYTHONPATH=../../src:../analysis-two-flow:. python evolve_state_check.py
"""
import warnings
import numpy as np
warnings.simplefilter("ignore")
import beaver_y as BY
import trial_evolve_state as TS

print(__doc__)
for rise in (None, 0.3):
    for bite in (False, True):
        net, s = BY.build("two")
        if rise is not None:
            net.set_water_surface_bl(float(s.z_t[s._out] + s.h[s._out] + rise))
        s._closed = (s.z_f - s.z_t) <= 0
        s._closed_fixed = s._closed.copy()
        n, dt = s._n, 3.15576e5
        k = np.arange(n)
        zt, zf, h = s.z_t.copy(), s.z_f.copy(), s.h * (1.0 + 0.03 * np.sin(k + 0.5))
        sig = s._sigma_dcm(h, zf - zt, s.b) * (1.0 + 0.05 * np.cos(k))
        old = (s.z_t, s.z_f, s.b)
        TS.attach_state(s)
        if bite:
            import trial_evolve_state as T2
            # psi_h's derivative left out: dpsi = 0 through a patched _fitted_weight
            fw = s._fitted_weight
            s._fitted_weight = lambda sec, hh: (lambda r: (r[0], 0.0 * r[1]) + r[2:])(fw(sec, hh))
        s._sig_now = sig
        res, b, J = s._reduced(zt, zf, h, s.b.copy(), old, dt, True)
        if not bite:
            s._friction_fit, s._outlet_fit = 10 / 3, True
            G2 = s._energy_rows_two(zt, zf, h, sig, b)[0]
            s._friction_fit, s._outlet_fit = None, False
            i = s._inn
            rows = np.concatenate([i, n + np.unique(s._down[i])])
            ev = res[2 * n:][rows]
            fl = G2[rows]
            print("rise %s: reach rows, evolve trial less flow solve: max %.3e (max |row| %.3e)" % (
                rise, np.max(np.abs(ev - fl)), np.max(np.abs(fl))))
        J = J.toarray()
        v = np.concatenate([zt, zf, h, sig])

        def residual(v):
            s._sig_now = v[3 * n:]
            return s._reduced(v[:n], v[n:2 * n], v[2 * n:3 * n], s.b.copy(), old, dt, False)[0]
        Jn = np.zeros_like(J)
        for c in range(4 * n):
            d = 1e-6 * max(abs(v[c]), 1e-3)
            vp, vm = v.copy(), v.copy()
            vp[c] += d
            vm[c] -= d
            Jn[:, c] = (residual(vp) - residual(vm)) / (2 * d)
        print("rise %s%s: coupled Jacobian against central differences: max |J - Jn| / max |Jn| %.3e" % (
            rise, " (psi_h's derivative left out)" if bite else "", np.max(np.abs(J - Jn)) / np.max(np.abs(Jn))))
