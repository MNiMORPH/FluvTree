"""Does floodplain relief (which removes the divided section's bank-top false control) also remove the
light Y's odd-even bed? One 0.1-yr step from the solver's normal-flow start, light Beaver Y
(docs/analysis-two-flow/beaver_y.py), bed change dz_t at creek nodes 5-9 and the count of sign changes of
its successive differences larger than 1 mm (the bed-odd-even agent's proposed assertion: at most 1).
Methods: divided with fit 10/3 (`_fit_length` default "exact"), two flows with the modal weight.
Relief 0, 0.05, 0.1, 0.2 m; shapes "even" and "exponential" (`_floodplain_shape`).
Run: python relief_cure.py (from this folder; uses ../../src)."""
import os, sys, time, warnings
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "src")); sys.path.insert(0, os.path.join(HERE, "..", "analysis-two-flow"))
import beaver_y as BY
YR = 3.15576e7
np.set_printoptions(precision=4, suppress=True, linewidth=200)
print(__doc__)

def flips(dz):
    d = np.diff(dz)
    d = d[np.abs(d) > 1e-3]
    return int(np.sum(np.sign(d[1:]) != np.sign(d[:-1])))

for parts in ("divided", "two"):
    for shape in ("even", "exponential"):
        for r in (0.0, 0.05, 0.1, 0.2):
            if r == 0.0 and shape == "exponential":
                continue
            net, s0 = BY.build(parts)
            s = BY.E(net, BY.CL, resume=True, flow_parts=parts, floodplain_relief=r, **BY.KW)
            s._floodplain_shape = shape
            s._friction_fit = 10.0 / 3.0
            if parts == "two":
                s.depth_weight = "modal"
            z0 = s.z_t.copy(); t0 = time.time()
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                try:
                    s.evolve(1, 0.1 * YR); msg = "%2d parts" % s.last_substeps
                except Exception as e:
                    msg = "FAILED: %s" % str(e)[:70]
            dz = (s.z_t - z0)[5:10]
            print("%-7s %-11s relief %.2f m: %s  dz_t 5-9 %s  flips %d  (%.0f s)"
                  % (parts, shape, r, msg, dz, flips(dz), time.time() - t0), flush=True)
