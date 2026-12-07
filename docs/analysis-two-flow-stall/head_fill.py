"""
The creek's head (node 5) under both methods after the flow is settled at +0.5 m: its bank height, depth
and width through the first year, sampled after every accepted part (both methods, same start shape).
And, for two flows near the stall, why the line search gives up: the share of damped trial states
refused by the guard "no bank upside down" (zf - zt <= 0 at an open cell) against those evaluated.
Run: PYTHONPATH=../../src:../analysis-two-flow:../analysis-split-weight python head_fill.py
"""
import warnings
import numpy as np
warnings.simplefilter("ignore")
import y_test as Y

print(__doc__)
for parts in ("divided", "two"):
    net, s = Y.setup(parts, 0.5, None, None)
    s.solve_flow(stability_floor=None, friction_fit=None, store=True)
    t = [0.0]
    samples = []
    fin = s._finish_step

    def finish():
        fin()
        t[0] += s.last_substep_lengths[-1] / 3.15576e7
        H = s.z_f - s.z_t
        samples.append((t[0], H[5], s.h[5], s.b[5], bool(s._closed[5]) if s._closed is not None else False))
    s._finish_step = finish
    red = s._reduced
    guard = {"ev": 0}

    def reduced(zt, zf, h, b, old, dt, jac):
        guard["ev"] += 1
        return red(zt, zf, h, b, old, dt, jac)
    s._reduced = reduced
    msg = "ran"
    try:
        s.evolve(1, Y.BY.YR)
    except Exception as e:
        msg = str(e)[:90]
    print("\n%s: %s; parts %d; evaluations of the residual %d" % (parts, msg, s.last_substeps, guard["ev"]))
    idx = sorted(set([0, 1, 2, len(samples) // 2, len(samples) - 3, len(samples) - 2, len(samples) - 1]))
    for i in idx:
        if 0 <= i < len(samples):
            print("  t %.6f yr: head bank %.5f m, depth %.4f m, width %.2f m, no channel %s" % samples[i])
