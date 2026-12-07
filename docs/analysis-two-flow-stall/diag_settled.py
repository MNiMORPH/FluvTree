"""
After settling the flow alone (two flows, +0.5 m), evolve one year and log the failed Newton solves near the
stall: per failed solve, dt, the final residual's block and node, and the state there (h, H, y = h - H,
phi, Fr_c, Fr_f), plus how often the failing node sits within 5 mm of bank top.
Blocks of n rows in _reduced's residual: 0 channel bed, 1 floodplain, 2 channel energy, 3 floodplain energy
(as the two-flow agent built them; check: printed sizes).
Run: PYTHONPATH=../../src:../analysis-two-flow:../analysis-split-weight python diag_settled.py
"""
import warnings
import numpy as np
warnings.simplefilter("ignore")
import y_test as Y

print(__doc__)
net, s = Y.setup("two", 0.5, None, None)
n = s._n
s.solve_flow(stability_floor=None, friction_fit=None, store=True)
red = s._reduced
last = {}


def reduced(zt, zf, h, b, old, dt, jac):
    out = red(zt, zf, h, b, old, dt, jac)
    if out[0] is not None:
        last.update(res=out[0].copy(), zt=zt.copy(), zf=zf.copy(), h=h.copy(), b=out[1].copy())
    return out


s._reduced = reduced
newton = s._newton
rows, cnt = [], {"n": 0}


def counted(dt, tol, max_iter):
    r = newton(dt, tol, max_iter)
    cnt["n"] += 1
    if not r[4] and "res" in last:
        res, h, H = last["res"], last["h"], last["zf"] - last["zt"]
        k = int(np.argmax(np.abs(res)))
        blk, j = divmod(k, n)
        Kf = s._geometry_two(h, np.maximum(H, 0), last["b"], s._Bn)["K_f"]
        phi = s._sig_now * Kf / s._Qn
        Fc, Ff = s._froude_parts(h, H, last["b"])
        rows.append((dt / 3.15576e7, abs(res[k]), blk, j, h[j], H[j], h[j] - H[j], phi[j], Fc[j], Ff[j],
                     int(np.sum(np.abs(h - H) < 5e-3))))
    return r


s._newton = counted
try:
    s.evolve(1, Y.BY.YR)
    print("step ran in %d parts" % s.last_substeps)
except Exception as e:
    print("FAILED: %s" % str(e)[:120])
print("solves %d, failed %d; the last 15 failed:" % (cnt["n"], len(rows)))
print("%10s %9s %3s %3s %7s %7s %8s %7s %6s %6s %s" % ("dt [yr]", "|res|", "blk", "j", "h", "H", "y", "phi", "Fr_c", "Fr_f", "nodes within 5 mm of bank top"))
for r in rows[-15:]:
    print("%10.3e %9.3e %3d %3d %7.4f %7.4f %8.4f %7.3f %6.3f %6.3f %d" % r)
from collections import Counter
print("failing node counts:", Counter(r[3] for r in rows).most_common(5), " blocks:", Counter(r[2] for r in rows).most_common(4))
