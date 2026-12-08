"""
The Jacobians of the scaled form (``hydraulics_form="scaled"``) against central
differences of the residuals (the pattern of ``_jacobian_miss`` in
tests/test_base_level_fields.py), beside the plain form's.

Network: tests/test_scaled_depth.py's (gravel D = 0.03 m, Xi 0.1, k_w 4.880e-4,
two tributaries of 20 km and a trunk of 20 km, slope 0.005, valley 500 m,
normal flow at base level), after one step of 20 yr in the plain form; the
state then perturbed by a random 1e-4 m (thalweg, floodplain) and a relative
1e-4 (depth), seed 0. "in bank": the state so; "over bank": the depth of the
trunk's nodes raised to 1.3 times the larger of its depth and its bank height
(the floodplain wet), the tributaries' left. junction="level" throughout.

Columns
  width     "law": every cell's width on its own law (``_width``, the
            relaxation); "held": the width at the start of the step
            (``width = "fixed"``)
  floor     ``_energy_floor`` (``stability_floor``): - or 0.1
  fit       ``_friction_fit`` (``friction_fit``): - or 10/3
  system    largest |J - central difference| / max|J| over the Jacobian of
            ``_system`` with respect to (z_t, z_f, h); step 1e-6 h of the node
  energy    the same for ``_energy_rows`` with respect to h (bed and width held)
  (plain / scaled)

    PYTHONPATH=src:tests python docs/analysis-scaled-depth/jacobian_check.py
"""
import sys
import warnings

import numpy as np

import test_scaled_depth as T

YR = T.YR
warnings.simplefilter("ignore")


def state(over):
    s = T._solver()
    s.evolve(1, 20 * YR)
    n = s._n
    rng = np.random.default_rng(0)
    zt = s.z_t + 1e-4 * rng.standard_normal(n)
    zf = s.z_f + 1e-4 * rng.standard_normal(n)
    h = s.h * (1.0 + 1e-4 * rng.standard_normal(n))
    if over:
        m = slice(s._starts[2], s._starts[2] + s._lengths[2])
        h[m] = 1.3 * np.maximum(h[m], (zf - zt)[m])
    return s, zt, zf, h


def system_miss(s, zt, zf, h):
    n = s._n
    b, dt = s.b.copy(), 0.1 * YR

    def residual(x):
        a, c, hh = x[:n], x[n:2 * n], x[2 * n:]
        return s._system(a, c, hh, s._width(hh, c - a, b, b, dt), zt, zf, b, dt, False)[0]

    J = s._system(zt, zf, h, s._width(h, zf - zt, b, b, dt), zt, zf, b, dt, True)[2].toarray()
    x = np.concatenate([zt, zf, h])
    miss = 0.0
    for k in range(3 * n):
        dx = 1e-6 * h[k % n]
        xp, xm = x.copy(), x.copy()
        xp[k] += dx
        xm[k] -= dx
        miss = max(miss, np.abs((residual(xp) - residual(xm)) / (2.0 * dx) - J[:, k]).max())
    return miss / np.max(np.abs(J))


def energy_miss(s, zt, zf, h):
    b = s.b.copy()
    J = s._energy_rows(zt, zf, h, b, True)[1].toarray()
    miss = 0.0
    for k in range(s._n):
        dx = 1e-6 * h[k]
        hp, hm = h.copy(), h.copy()
        hp[k] += dx
        hm[k] -= dx
        D = (s._energy_rows(zt, zf, hp, b)[0] - s._energy_rows(zt, zf, hm, b)[0]) / (2.0 * dx)
        miss = max(miss, np.abs(D - J[:, k]).max())
    return miss / np.max(np.abs(J))


if __name__ == "__main__":
    print(__doc__)
    print("state      width  floor  fit    system (plain / scaled)   energy (plain / scaled)")
    worst = 0.0
    for over in (False, True):
        s, zt, zf, h = state(over)
        s.junction = "level"
        for width in ("law", "held"):
            s.width = "dynamic" if width == "law" else "fixed"
            for floor in (None, 0.1):
                for fit in (None, 10.0 / 3.0):
                    s._energy_floor, s._friction_fit, s._floor_key = floor, fit, None
                    r = {}
                    for form in ("plain", "scaled"):
                        s.hydraulics_form, s._floor_key = form, None
                        r[form] = (system_miss(s, zt, zf, h), energy_miss(s, zt, zf, h))
                    worst = max(worst, *r["scaled"])
                    print("%-10s %-5s  %-5s  %-5s  %.2e / %.2e       %.2e / %.2e"
                          % ("over bank" if over else "in bank", width, "-" if floor is None else floor,
                             "-" if fit is None else "10/3", r["plain"][0], r["scaled"][0],
                             r["plain"][1], r["scaled"][1]))
                    sys.stdout.flush()
    print("largest miss of the scaled form: %.2e" % worst)
