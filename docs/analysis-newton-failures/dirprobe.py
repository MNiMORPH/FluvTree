"""
Is Newton's direction a direction of descent where a solve failed? At the last
iterate of a failed solve (the solver's own `_newton`, run again from the
snapshot), the Newton step p solves J p = -r. If the rows are smooth there and J
is their derivative, r(x + d p) = (1 - d) r + O(d^2), so max|r| must fall for a
small enough d. This prints, for d = 2^-1 ... 2^-40, max|r(x + d p)| / max|r(x)|
and the directional error e(d) = max|(r(x + d p) - r(x)) / d + r(x)| / max|r(x)|,
with the row (block, node) where e is largest. e(d) -> 0 as d -> 0: smooth and J
right; e(d) flat as d -> 0: J wrong in that row (or a kink exactly at x); e
growing like 1/d below some d: a jump in the rows.

    python docs/analysis-newton-failures/dirprobe.py OUT_DIR CASE SID [SID ...]
"""
import os
import pickle
import sys
import warnings

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np                                             # noqa: E402
from scipy import sparse                                       # noqa: E402
from scipy.sparse.linalg import spsolve                        # noqa: E402

import experiments as X                                        # noqa: E402

BLK = ("R_t", "R_f", "G", "Gf")


def probe(s, st, dt, quiet=False):
    zt, zf, h, b = st
    n = s._n
    old = (s.z_t, s.z_f, s.b)
    two = s.flow_parts == "two"
    h_ref = s._depth_scale()
    out = []
    with warnings.catch_warnings(), np.errstate(all="ignore"):
        warnings.simplefilter("ignore")
        if two:
            s_ref = s._sigma_scale()
            sig = s._sig_now.copy()
            columns = sparse.diags(np.concatenate([np.ones(2 * n), h_ref, s_ref]))
        else:
            columns = sparse.diags(np.concatenate([np.ones(2 * n), h_ref]))
        res, b0, J = s._reduced(zt, zf, h, b.copy(), old, dt, True)
        p = spsolve((J @ columns).tocsc(), -res)
        r0 = np.max(np.abs(res))
        for k in list(range(1, 41, 3)):
            d = 2.0 ** -k
            zt2, zf2, h2 = zt + d * p[:n], zf + d * p[n:2 * n], h + d * h_ref * p[2 * n:3 * n]
            if two:
                s._sig_now = sig + d * s_ref * p[3 * n:]
            r = s._reduced(zt2, zf2, h2, b0.copy(), old, dt, False)[0]
            if two:
                s._sig_now = sig
            if r is None:
                out.append((k, None))
                continue
            e = np.abs((r - res) / d + res)
            i = int(np.argmax(e))
            neg = bool(np.any(h2[s._Qn > 0] <= 0) or np.any((zf2 - zt2)[~s._closed_fixed] <= 0))
            out.append((k, float(np.max(np.abs(r)) / r0), float(e[i] / r0), BLK[i // n], i % n, neg))
            if not quiet:
                print("d=2^-%-2d  max|r|/r0 %.6f  e %.3g at %s %d%s" % (
                    k, out[-1][1], out[-1][2], BLK[i // n], i % n, "  (refused: h or H <= 0)" if neg else ""))
    return out, res, p


def main():
    out, name = sys.argv[1], sys.argv[2]
    snaps = dict(pickle.load(open(os.path.join(out, name + ".snaps.pkl"), "rb")))
    log = {r["sid"]: r for r in pickle.load(open(os.path.join(out, name + ".log.pkl"), "rb"))}
    for sid in map(int, sys.argv[3:]):
        dt = log[sid]["dt"]
        s, st = X.solve(snaps[sid], dt)[:2]
        print("case %s solve %d, part %.4g yr, end %s, max|r| %.3g" % (
            name, sid, dt / 3.15576e7, log[sid]["end"], log[sid]["norm"]))
        probe(s, st, dt)


if __name__ == "__main__":
    main()
