"""Prototype (no change to src): the fitted friction weight's length taken from the energy row's own
section. The standard step passes a departure of the depth node to node with
A = (e - (1 - psi) L s)/(e + psi L s), e = dE/dh, s = -dS/dh of the section in that row (the divided
section: one energy with its velocity-distribution coefficient). The fitted weight makes the decay
exact for the length X / (kappa S); the decay length of the row itself is e / s, so
    X = kappa S max(e, 0) / s .
In a wide Manning channel in bank s = (10/3) S / h and X = (1 - Fr^2) h: the "exact" length of
`_fit_ratio` now. Over the banks the two part: `_fit_ratio` takes the channel's Froude number
(1 - Fr_c^2 near 0.8 on Beaver Creek), the section's e falls to 0 and below (diag_kink.py), where the
weight should go to 1 (A >= 0) and stays near 0.65. Here `_fit_ratio` is replaced by this X / h, its
derivative in h by central differences (the Jacobian approximate: a prototype).
Cases: the light Y's one 0.1-yr step and 0.1 yr in 200 steps; the lone reach's bankfull fill
(diag_d_fill.py), 0.2 yr in 200 steps and in one.
Run: python proto_fit_length.py
"""
import warnings
import numpy as np
import reach
from reach import YR, oe_amp
import beaver_y as Y
warnings.simplefilter("ignore")
np.set_printoptions(precision=4, suppress=True, linewidth=220)


def section_ratio(s, h, Hp, b, Q, B):
    kap = s._friction_fit
    d = 1e-6 * np.maximum(h, 1e-3)
    dry = None

    def ES(hh):
        r = s._hydraulics_plain(hh, Hp, b, Q, B, dry, True)
        return hh + r["head"], r["S"]
    Ep, Sp = ES(h + d)
    Em, Sm = ES(h - d)
    E0, S0 = ES(h)
    e = (Ep - Em) / (2 * d)
    sl = -(Sp - Sm) / (2 * d)
    with np.errstate(divide="ignore", invalid="ignore"):
        X = np.where((sl > 0) & (h > 0), kap * S0 * np.maximum(e, 0.0) / sl, 0.0)
        return np.where(h > 0, X / h, 0.0)


def patch(s):
    def fit_ratio(h, Hp, b, Q, B):
        h = np.asarray(h, float)
        f = section_ratio(s, h, Hp, b, Q, B)
        dd = 1e-5 * np.maximum(h, 1e-3)
        df = (section_ratio(s, h + dd, Hp, b, Q, B) - section_ratio(s, h - dd, Hp, b, Q, B)) / (2 * dd)
        return f, df
    s._fit_ratio = fit_ratio


def run(s, T, N):
    z0 = s.z_t.copy()
    tot = 0
    for _ in range(N):
        s.evolve(1, T * YR / N)
        tot += s.last_substeps
    return s.z_t - z0, tot


if __name__ == "__main__":
    print(__doc__)
    for proto in (False, True):
        for N in (1, 200):
            net, s = Y.build("divided")
            s._friction_fit = 10.0 / 3.0
            if proto:
                patch(s)
            try:
                d, tot = run(s, 0.1, N)
                print("Y     fit 10/3 %-9s N %3d (%3d parts) dz_t 4-9 %s oe %+.4f" % (
                    "section X" if proto else "as is", N, tot, d[4:10], oe_amp(d, np.arange(5, 10))))
            except Exception as e:
                print("Y     %s N %d FAILED %s" % (proto, N, str(e)[:80]))
    LAST = np.arange(22, 30)
    for proto in (False, True):
        for N in (200, 1):
            net, s = reach.build(n=30, rise=0.3, fit=10.0 / 3.0)
            if proto:
                patch(s)
            try:
                d, tot = run(s, 0.2, N)
                print("fill  fit 10/3 %-9s N %3d (%3d parts) dz_t 22-29 %s oe %+.4f" % (
                    "section X" if proto else "as is", N, tot, d[LAST], oe_amp(d, LAST[:-1])))
            except Exception as e:
                print("fill  %s N %d FAILED %s" % (proto, N, str(e)[:80]))
