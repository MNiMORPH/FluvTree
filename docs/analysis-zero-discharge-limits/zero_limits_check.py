"""
The terms of Job A along a sequence of discharges falling to zero, on the
model's own path: the confluence of tests/test_discharge_each_step.py (gravel,
tributaries 100 and 20 m3/s, 10 km each, trunk 10 km), one step of 20 yr with
its discharge, then tributary 1 at f times its own (the trunk carrying the
sum), f = 1, 1e-3, 1e-6, 1e-9, 1e-12 and 0, the flow alone solved on that bed
(``_flow_only``, tol 1e-13 m) by a solver that takes up the state
(``resume=True``). At the depths reached, under ``numpy.errstate(all="raise",
under="ignore")`` (an underflow to zero is the value meant: the Rouse profile's
((1 - e) / e)**P at a large Rouse number P, at every discharge, and exp(-r) of
a long reach):

1. the fitted weight (friction_fit 10/3) of the reach below tributary 1's
   middle node (j = 5 of 10): rho, psi, d psi / d rho and c_u (S - h dS/dh)
   (the factor of d psi / d h through rho) from ``_fitted_weight``; and the old
   form, r = kappa L (S_u / h_u + S_d / h_d) / 2 with psi(r) as it was
   (``old_psi``, copied from 2726f1f), evaluated under the same errstate;
2. the Rouse layer at that node: the bank height as a part of the depth as
   now passed, Hp / max(h, Hp), and the old Hp / h; ``top`` and ``lift`` from
   ``_section``, at the node's own bank height and, the same section with the
   bank height replaced, at no bank (Hp = 0) and at half the node's depth at
   f = 1 (overbank there).

    PYTHONPATH=src:tests python zero_limits_check.py
"""

import warnings

import numpy as np

from test_discharge_each_step import _confluence, _tributary_at, _channel, _quiet, YR


def old_psi(r):
    """psi(r) and d psi / d r as at 2726f1f."""
    r = np.asarray(r, float)
    small = r < 1e-2
    rs = np.where(small, 1.0, r)
    e, e1 = np.exp(-rs), -np.expm1(-rs)
    psi = np.where(small, 0.5 + r / 12.0 - r ** 3 / 720.0, 1.0 / e1 - 1.0 / rs)
    dpsi = np.where(small, 1.0 / 12.0 - r ** 2 / 240.0, -e / e1 ** 2 + 1.0 / rs ** 2)
    return psi, dpsi


def taken_up(s, f):
    net = _confluence()
    for seg in range(3):
        for name in ("z", "thalweg", "b", "h", "no_channel", "cut_without_channel"):
            try:
                value = s.network.get_segment_field(seg, name)
            except KeyError:
                continue
            net.set_segment_field(seg, name, np.array(value).copy())
    _tributary_at(net, f)
    return _channel(net, resume=True, friction_fit=10.0 / 3.0)


def main():
    s0 = _channel(_confluence(), friction_fit=10.0 / 3.0)
    _quiet(s0.evolve, 1, 20 * YR)
    j = s0._starts[1] + 5
    print("node j = %d (tributary 1, 6th of 10), the reach below it %.0f m" % (j, s0._Ldown[j]))
    print("%-7s %-10s %-10s | %-10s %-12s %-10s %-12s | %-12s %-12s | %-10s %-10s %-10s %-10s"
          % ("f", "h_j [m]", "S_j", "rho", "psi", "dpsi/drho", "c_u(S-hdS)",
             "old r", "old psi", "Hp/max", "old Hp/h", "top", "lift"))
    rouse = []
    for f in (1.0, 1e-3, 1e-6, 1e-9, 1e-12, 0.0):
        s = taken_up(s0, f)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            h, ok = s._flow_only(tol=1e-13, max_iter=400)
        H = s.z_f - s.z_t
        with np.errstate(all="raise", under="ignore"):
            s_partials, dsec = None, None
            sec = s._section(h, H, s.b)
            psi, dpsi, c_u, c_d, lam, S = s._fitted_weight(sec, h)
            rho = lam[j] * lam[s._down[j]] / ((lam[j] + lam[s._down[j]])
                                             * s._friction_fit * s._Ldown[j] * 0.5) \
                if lam[j] > 0 else 0.0
            # the derivative of S by h at node j, by a forward difference of
            # a 1e-7 part of the depth (as _section_with_partials)
            dh = 1e-7 * h[j] if h[j] > 0 else 1e-7
            h1 = h.copy()
            h1[j] += dh
            dS = (s._section(h1, H, s.b)["S"][j] - sec["S"][j]) / dh
            factor = c_u[j] * (sec["S"][j] - h[j] * dS)
            Hp = max(H[j], 0.0)
            eta = Hp / max(h[j], Hp) if Hp > 0 else 0.0
            if f == 1.0:
                half = 0.5 * h[j]
            row = [f]
            for Hj in (0.0, half):
                H2 = H.copy()
                H2[j] = Hj
                s2 = s._section(h, H2, s.b)
                row += [Hj / max(h[j], Hj) if Hj > 0 else 0.0, s2["top"][j], s2["lift"][j]]
            rouse.append(row)
        try:
            with np.errstate(all="raise", under="ignore"):
                dn = s._down[j]
                r_old = s._friction_fit * s._Ldown[j] * 0.5 * (sec["S"][j] / h[j]
                                                               + sec["S"][dn] / h[dn])
                p_old = "%.6e" % old_psi(r_old)[0]
                r_old = "%.4e" % r_old
        except FloatingPointError as err:
            r_old, p_old = "raises", str(err).split()[-1]
        try:
            with np.errstate(all="raise", under="ignore"):
                eta_old = "%.4e" % (Hp / h[j])
        except FloatingPointError as err:
            eta_old = "raises"
        print("%-7g %-10.4e %-10.4e | %-10.4e %-12.9f %-10.6f %-12.4e | %-12s %-12s | %-10.6f %-10s %-10.3e %-10.3e"
              % (f, h[j], sec["S"][j], rho, psi[j], dpsi[j], factor, r_old, p_old,
                 eta, eta_old, sec["top"][j], sec["lift"][j]))
        print("        flow converged to 1e-13 m: %s; every value finite: %s" % (ok, all(np.all(np.isfinite(v)) for v in (
            psi, dpsi, c_u, c_d, lam, sec["top"], sec["lift"]))))
    print()
    print("the Rouse layer at node j with its bank height replaced: Hp = 0, and Hp = %.4f m" % half)
    print("%-7s | %-10s %-10s %-10s | %-10s %-10s %-10s" % ("f", "Hp/max", "top", "lift",
                                                           "Hp/max", "top", "lift"))
    for row in rouse:
        print("%-7g | %-10.6f %-10.6f %-10.6f | %-10.6f %-10.3e %-10.3e" % tuple(row))


if __name__ == "__main__":
    main()
