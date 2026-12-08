"""Prototype (no change to src): a part of the march is refused, and halved as a part that did not
converge, where it moves the water at any node across that node's bank top by more than `delta`:
the depth over the banks y = h - H changing sign from the part's start to its end with
max(|y_start|, |y_end|) > delta. The light Y's one 0.1-yr step against 0.1 yr in 200 steps.
Run: python proto_crossing.py
"""
import warnings
import numpy as np
from reach import YR, oe_amp
import beaver_y as Y
warnings.simplefilter("ignore")
np.set_printoptions(precision=4, suppress=True, linewidth=200)


def guard(s, delta):
    inner = s._newton

    def newton(dt, tol, max_iter):
        y0 = s.h - (s.z_f - s.z_t)
        zt, zf, h, b, ok, norm = inner(dt, tol, max_iter)
        if ok and delta is not None and dt > 1e-6 * YR:
            y1 = h - (zf - zt)
            crossed = (np.sign(y0) != np.sign(y1)) & (np.maximum(np.abs(y0), np.abs(y1)) > delta)
            if crossed.any():
                return zt, zf, h, b, False, norm
        return zt, zf, h, b, ok, norm
    s._newton = newton


if __name__ == "__main__":
    print(__doc__)
    for parts, fit, dw in (("divided", None, None), ("divided", 10 / 3, None), ("two", 10 / 3, "modal")):
        for delta in (None, 0.01, 0.003):
            for N in (1, 200):
                net, s = Y.build(parts)
                s._friction_fit = fit
                if dw:
                    s.depth_weight = dw
                guard(s, delta)
                z0 = s.z_t.copy()
                tot = 0
                try:
                    for _ in range(N):
                        s.evolve(1, 0.1 * YR / N)
                        tot += s.last_substeps
                    d = s.z_t - z0
                    print("%-7s fit %-5s delta %-5s N %3d (%3d parts) dz_t 4-9 %s oe %+.4f" % (
                        parts, fit and "10/3", delta, N, tot, d[4:10], oe_amp(d, np.arange(5, 10))))
                except Exception as e:
                    print("%-7s fit %-5s delta %-5s N %3d FAILED %s" % (parts, fit and "10/3", delta, N, str(e)[:70]))
