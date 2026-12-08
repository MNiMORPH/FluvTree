"""
The cause of each failed solve, read at its last iterate x (snapshots of
newtonlog.py; the solver's own `_newton` run again).

    python docs/analysis-newton-failures/classify.py OUT_DIR CASE

Rules, in order:
  fill      an open cell's bank height at x is below 1e-6 m and Newton's full step
            would take it below zero (the iterate pinned at H = 0: the channel fills
            inside the part)
  then, along Newton's step p, the smallest damping d = 2^-k (k <= 26) at which the
  linear model fails, e(d) = max|(r(x + d p) - r(x)) / d + r(x)| / max|r(x)| > 0.5,
  the row where it fails (node j), and what changes at nodes j-1 .. j+1 between x and
  x + 4 d p:
  width     a width moves by more than 1 cm and more than 1e3 m per unit d, or the
            width's derivative in h or H at x (`_section_with_partials`) is above
            1e3 m per m (a width as steep as that is the relaxation crossing the
            threshold of motion at b_old: a bound for this reading only)
  bank top  the depth over the bank top changes sign (or is within 1e-6 m of zero)
  closed    j or a neighbor is a cell with no channel
  other     none of these
  smooth    e(d) <= 0.5 for every k: the linear model holds down to 2^-26
Writes OUT_DIR/CASE.class.pkl, one row a failed snapshot.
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


def classify(s, st, dt):
    zt, zf, h, b = st
    n = s._n
    old = (s.z_t, s.z_f, s.b)
    two = s.flow_parts == "two"
    h_ref = s._depth_scale()
    cf = s._closed_fixed
    with warnings.catch_warnings(), np.errstate(all="ignore"):
        warnings.simplefilter("ignore")
        if two:
            s_ref = s._sigma_scale()
            sig = s._sig_now.copy()
            columns = sparse.diags(np.concatenate([np.ones(2 * n), h_ref, s_ref]))
        else:
            columns = sparse.diags(np.concatenate([np.ones(2 * n), h_ref]))
        res, b0, J = s._reduced(zt, zf, h, b.copy(), old, dt, True)
        if res is None:
            return dict(cause="no width at x")
        p = spsolve((J @ columns).tocsc(), -res)
        H = zf - zt
        Hfull = H + p[n:2 * n] - p[:n]
        pin = np.flatnonzero(~cf & (H < 1e-6) & (Hfull < 0))
        if pin.size:
            return dict(cause="fill", node=int(pin[0]), H=float(H[pin[0]]))
        r0 = np.max(np.abs(res))

        def at(d):
            zt2, zf2, h2 = zt + d * p[:n], zf + d * p[n:2 * n], h + d * h_ref * p[2 * n:3 * n]
            if two:
                s._sig_now = sig + d * s_ref * p[3 * n:]
            r, b2, _ = s._reduced(zt2, zf2, h2, b0.copy(), old, dt, False)
            if two:
                s._sig_now = sig
            return r, zt2, zf2, h2, b2

        brk = None
        for k in range(26, 0, -1):
            d = 2.0 ** -k
            r = at(d)[0]
            if r is None:
                continue
            e = np.abs((r - res) / d + res) / r0
            if np.max(e) > 0.5:
                brk = (k, int(np.argmax(e)))
                break
        if brk is None:
            return dict(cause="smooth", r0=float(r0))
        k, i = brk
        j = i % n
        d4 = 2.0 ** -(k - 2)
        r4, zt4, zf4, h4, b4 = at(d4)
        nb = [m for m in (j - 1, j, j + 1) if 0 <= m < n]
        y0, y4 = h - H, h4 - (zf4 - zt4)
        db = np.abs(b4 - b0)
        Jr = np.abs(J.getrow(i).toarray().ravel())
        _, dd = s._section_with_partials(h, H, b0, old[2], dt)
        steep = max(float(np.max(np.abs(dd["h"]["b"][nb]))), float(np.max(np.abs(dd["H"]["b"][nb]))))
        info = dict(k=k, row=BLK[i // n], node=j, r0=float(r0), Jmax=float(Jr.max()), dbdx=steep,
                    db=float(db[nb].max()), y0=[float(y0[m]) for m in nb],
                    y4=[float(y4[m]) for m in nb])
        if np.any((db[nb] > 0.01) & (db[nb] / d4 > 1e3)) or steep > 1e3:
            info["cause"] = "width"
        elif np.any((np.sign(y0[nb]) != np.sign(y4[nb])) | (np.abs(y0[nb]) < 1e-6)):
            info["cause"] = "bank top"
        elif np.any(cf[nb]):
            info["cause"] = "closed"
        else:
            info["cause"] = "other"
        return info


def main():
    out, name = sys.argv[1], sys.argv[2]
    snaps = pickle.load(open(os.path.join(out, name + ".snaps.pkl"), "rb"))
    log = {r["sid"]: r for r in pickle.load(open(os.path.join(out, name + ".log.pkl"), "rb"))}
    rows = []
    for sid, snap in snaps:
        dt = log[sid]["dt"]
        s, st = X.solve(snap, dt)[:2]
        c = classify(s, st, dt)
        c.update(sid=sid, dt_yr=dt / 3.15576e7, nres=log[sid]["nres"], secs=log[sid]["secs"])
        rows.append(c)
        print(c, flush=True)
        with open(os.path.join(out, name + ".class.pkl"), "wb") as f:
            pickle.dump(rows, f)


if __name__ == "__main__":
    main()
