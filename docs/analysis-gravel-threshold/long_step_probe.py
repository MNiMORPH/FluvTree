"""How does holding each cell's state through a solve break a very long step?
The first 250-yr step of tests/test_evolving_channel.py's comparison with the
self-formed solver at half the supply (gravel, Xi = 1, k_w = 1; no channel closes
in it), solved by the solver's Newton iteration (1) with each cell's state decided
at every trial state ("free", the default) and (2) held open through the solve
("held"). For each attempt at the whole step and at its first half and quarter:
whether it converged, iterations, the residual at the end, and, over all the
states the iteration evaluated: how many had any cell on the row "bank height =
the seed's" (free only), the least bank height met, and the largest of F (the
floodplain balance's residual) met.
Run: PYTHONPATH=../../src:../../tests python long_step_probe.py"""
import sys
import numpy as np
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/tests')
import test_evolving_channel as T
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
YR = T.YR
print(__doc__)
for mode in ("free", "held"):
    s = EvolvingChannelSolver(T._net(0.5), T.GRAVEL, Xi=1.0, k_w=1.0)
    n = s._n
    log = []
    orig = s._system
    def system(*a, _orig=orig, **k):
        out = _orig(*a, **k)
        if out[0] is not None:
            aa, F = s._last_a, s._last_F
            log.append((int((aa < F).sum()), float(aa.min() + s._seed_height), float(F.max()), int(np.argmax(F)), float(np.abs(out[0]).max())))
        return out
    s._system = system
    print("\n%s: seed height %.4f m; bank height at the start %.4f m" % (mode, s._seed_height, (s.z_f - s.z_t)[0]))
    for frac in (1.0, 0.5, 0.25, 0.125):
        log.clear()
        s._closed_fixed = np.zeros(n, bool) if mode == "held" else None
        out = s._newton(frac * 250 * YR, 1e-6, 50)
        L = np.array(log)
        print("  step of %6.2f yr: converged %s, iterations %d, residual at the end %.2e m; states evaluated %d; with a cell where (bank - seed) < F: %d (most cells at once: %d); least bank height met %.3f m; largest F met %.2f m (cell %d); largest residual met %.2f m" % (
            frac * 250, out[4], s.last_iterations, out[5], len(L), int((L[:, 0] > 0).sum()), int(L[:, 0].max()), L[:, 1].min(), L[:, 2].max(), int(L[np.argmax(L[:, 2]), 3]), L[:, 4].max()))
