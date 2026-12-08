"""Diagnostic (d), the Y's situation without the Y: a lone uniform reach (reach.py, 30 nodes of 100 m,
Beaver Creek's discharge and slope, head at capacity) whose water level at base level is raised
`rise` above the outlet's normal water surface, so that the channel fills from its lower end, as the
creek does above the trunk. T yr in one step (N = 1) against the same in 200 steps; the change of the
channel bed at the last 8 nodes, its odd-even amplitude there (nodes 22-29), and the depth over the
banks after. Bankfull start (banks + 0) against banks raised 0.6 m (the fill stays in bank).
Run: python diag_d_fill.py
"""
import warnings
import numpy as np
import reach
from reach import YR, oe_amp
warnings.simplefilter("ignore")
np.set_printoptions(precision=4, suppress=True, linewidth=200)
NN = 30
LAST = np.arange(22, 30)

if __name__ == "__main__":
    print(__doc__)
    for fit in (None, 10.0 / 3.0):
        for extra in (0.0, 0.6):
            for rise, T in ((0.3, 0.1), (0.3, 0.5)):
                for N in (1, 200):
                    net, s = reach.build(n=NN, extra=extra, rise=rise, fit=fit)
                    z0 = s.z_t.copy()
                    try:
                        parts = 0
                        for _ in range(N):
                            s.evolve(1, T * YR / N)
                            parts += s.last_substeps
                        d = s.z_t - z0
                        y = s.h - s.z_f + s.z_t
                        print("fit %-5s banks +%.1f rise %.1f T %.1f yr N %3d (%3d parts): dz_t 22-29 %s oe %+.4f | y 22-29 %s" % (
                            fit and "10/3", extra, rise, T, N, parts, d[LAST], oe_amp(d, LAST), y[LAST]))
                    except Exception as e:
                        print("fit %-5s banks +%.1f rise %.1f T %.1f N %3d FAILED %s" % (
                            fit and "10/3", extra, rise, T, N, str(e)[:70]))
