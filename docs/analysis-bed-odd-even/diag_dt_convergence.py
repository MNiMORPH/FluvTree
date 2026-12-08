"""The light Beaver Y at 0.1 yr from the solver's normal-flow start, reached in N equal steps,
N = 1 ... 200: the change of the channel bed dz_t at nodes 4-9, and an odd-even measure of it
over Beaver Creek (nodes 5-9), the second difference
    oe = mean over j = 6..8 of |dz_j - (dz_{j-1} + dz_{j+1}) / 2|
against the same measure of the finest run. Does the pattern converge away as the step falls?
Run: python diag_dt_convergence.py
"""
import os, sys, warnings, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "src"))
sys.path.insert(0, os.path.join(HERE, "..", "analysis-two-flow"))
warnings.simplefilter("ignore")
import beaver_y as Y
np.set_printoptions(precision=4, suppress=True, linewidth=200)
YR = 3.15576e7


def oe(d):
    c = d[5:10]
    return float(np.mean(np.abs(c[1:-1] - 0.5 * (c[:-2] + c[2:]))))


def run(N, fit, parts="divided", dw=None):
    net, s = Y.build(parts)
    s._friction_fit = fit
    if dw:
        s.depth_weight = dw
    z0 = s.z_t.copy()
    tot = 0
    for _ in range(N):
        s.evolve(1, 0.1 * YR / N)
        tot += s.last_substeps
    return s.z_t - z0, tot


if __name__ == "__main__":
    print(__doc__)
    for parts, fit, dw in (("divided", None, None), ("divided", 10 / 3, None), ("two", 10 / 3, "modal")):
        print("%s, friction_fit %s, depth_weight %s" % (parts, fit, dw))
        for N in (1, 2, 5, 10, 20, 50, 200):
            t0 = time.time()
            try:
                d, tot = run(N, fit, parts, dw)
                print("  N %4d (parts %4d) dz_t 4-9 %s  odd-even %.4f m  (%.1f s)" % (
                    N, tot, d[4:10], oe(d), time.time() - t0))
            except Exception as e:
                print("  N %4d FAILED %s" % (N, str(e)[:80]))
            sys.stdout.flush()
