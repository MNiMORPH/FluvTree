"""
The evolving channel's runs against stored references (the golden subset's
tests/test_mixed_regime_flow.py, with the fitted weight and the floor): the
depths of the flow-only solves, the bed of the incision at fixed width, and
the valley floor of the face that follows the fitted weight. Writes them to
a file; ``compare`` prints the largest relative change, |a - b| / max|a|.

    PYTHONPATH=<src>:<tests> python golden_mixed.py run <out.npz>
    python golden_mixed.py compare <before.npz> <after.npz>
"""

import sys
import warnings

import numpy as np


def runs():
    import test_mixed_regime_flow as T
    from fluvtree.solvers.evolving_channel import EvolvingChannelSolver
    out = {}
    for bed, dx in (("break", 1000.0), ("jump", 1000.0), ("uniform", 1000.0),
                    ("uniform", 100.0), ("steepens", 100.0)):
        s, ref, far = T._fixed_bed(bed, dx)
        s._energy_floor, s._friction_fit = T.FADE, T.FIT
        h, ok = s._flow_only(tol=1e-9, max_iter=200)
        out["depth_%s_%d" % (bed, dx)] = np.asarray(h)
    r = dict(T.RIVERS["gravel"])
    r["S0"] = 0.04
    b = float(r["c"].channel_width(r["Q"], r["S0"]))
    r["B"] = 5.0 * b
    nw = T.net(r, 0.8)
    nw.set_segment_field(0, "b_engineered", np.full(r["X"].size, b))
    s = EvolvingChannelSolver(nw, r["c"], Xi=0.1, width="fixed")
    s._energy_floor, s._friction_fit = T.FADE, T.FIT
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s.evolve(10, T.YR)
    out["incision_fixed_width"] = np.concatenate([s.z_t, s.h])
    import test_evolving_channel as E
    rn = E._net(2.0)
    s = EvolvingChannelSolver(rn, E.GRAVEL, Xi=1.0, k_w=1.0)
    s._friction_fit, s._face_fit = T.FIT, True
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s.evolve(8, 250 * E.YR)
    out["face_follows_fit"] = np.concatenate([s.z_t, s.z_f, s.b, s.h])
    return out


if __name__ == "__main__":
    if sys.argv[1] == "run":
        np.savez(sys.argv[2], **runs())
    else:
        a, b = np.load(sys.argv[2]), np.load(sys.argv[3])
        worst = 0.0
        for k in sorted(a.files):
            rel = np.max(np.abs(a[k] - b[k])) / np.max(np.abs(a[k]))
            worst = max(worst, rel)
            print("%-26s identical: %-5s  largest relative change %.2e"
                  % (k, np.array_equal(a[k], b[k]), rel))
        print("largest relative change: %.2e" % worst)
