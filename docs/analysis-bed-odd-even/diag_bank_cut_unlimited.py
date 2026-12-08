"""Round 3: `_cut_at_bank_top` (private, off): a part may not carry a node's water across its bank
top by more than 1 mm; where it does it is taken again, ending at the crossing. One 0.1-yr step with
the switch off and on, against 0.1 yr in 200 steps (switch off) as the reference: dz_t over the
creek (Y nodes 5-9) or reach, flips (sign changes of successive differences, each > 1 mm), parts,
re-taken parts (bank cuts), wall time, and the difference to the reference per node and its max.
Cases: light Y divided (exact; section), two flows modal; lone 5- and 8-node bankfull fills at
+0.1 and +0.3 m under the same three methods.
Run: python diag_bank_cut_unlimited.py (the cut runs alone, max_parts None; the rest as diag_bank_cut.py)
"""
import time, warnings
import numpy as np
import reach
from reach import YR
import beaver_y as Y
from proto_projector import flips
warnings.simplefilter("ignore")
np.set_printoptions(precision=4, suppress=True, linewidth=220)
METHODS = (("divided", "exact"), ("divided", "section"), ("two", "modal"))


def build(case, parts, length):
    if case == "Y":
        net, s = Y.build(parts)
        s._friction_fit = 10.0 / 3.0
        k = np.arange(5, 10)
    else:
        n, rise = case
        net, s = reach.build(n=n, rise=rise, fit=10.0 / 3.0, flow_parts=parts)
        k = np.arange(n)
    if parts == "two":
        s.depth_weight = "modal"
    else:
        s._fit_length = length
    return s, k


def run(case, parts, length, N, cut):
    s, k = build(case, parts, length)
    s._cut_at_bank_top = cut
    if cut:
        s.max_parts = None             # (round 3: the cut runs passed the 100 parts of the default)
    z0 = s.z_t.copy()
    t0, P, C = time.time(), 0, 0
    for _ in range(N):
        s.evolve(1, 0.1 * YR / N)
        P += s.last_substeps
        C += s.last_bank_cuts
    return (s.z_t - z0)[k], P, C, time.time() - t0


if __name__ == "__main__":
    print(__doc__)
    for case in ("Y", (5, 0.1), (5, 0.3), (8, 0.1), (8, 0.3)):
        for parts, length in METHODS:
            try:
                ref = run(case, parts, length, 200, False)[0]
            except Exception as e:
                print("%s %s %s reference FAILED %s" % (case, parts, length, str(e)[:60]))
                continue
            print("%-9s %-7s %-7s ref (200 steps)  dz %s flips %d" % (case, parts, length, ref, flips(ref)))
            for cut in (True,):
                try:
                    d, P, C, T = run(case, parts, length, 1, cut)
                    print("%-9s %-7s %-7s cut %-5s dz %s flips %d parts %3d cuts %3d %5.1f s  diff %s max %.4f" % (
                        case, parts, length, cut, d, flips(d), P, C, T, d - ref, np.max(np.abs(d - ref))))
                except Exception as e:
                    print("%-9s %-7s %-7s cut %-5s FAILED %s" % (case, parts, length, cut, str(e)[:60]))
