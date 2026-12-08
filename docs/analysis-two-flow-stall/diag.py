"""
Why the two-flow evolve stalls on the light Y with the base level raised 0.5 m
(docs/analysis-split-weight/y_test.py evolve; two-1/2: step 1 stalls at 100 parts).
Logs, for the first N Newton solves of the first step: dt, each iteration's residual norm, the block and
node of the largest residual (blocks of n rows in the order of _reduced's residual), and at that node:
h, bank height H, over-bank depth, phi (floodplain share), the channel's and floodplain's Froude numbers.
Run: PYTHONPATH=../../src:../analysis-two-flow:../analysis-split-weight python diag.py [split]
"""
import sys, warnings
import numpy as np
warnings.simplefilter("ignore")
import y_test as Y

split = "fitted" if (len(sys.argv) > 1 and sys.argv[1] == "split") else None
net, s = Y.setup("two", 0.5, None, split)
n = s._n
print(__doc__)
print("n %d; split weight %s; start h %s" % (n, split, np.array2string(s.h, precision=3, max_line_width=200)))
print("bank H %s" % np.array2string(s.z_f - s.z_t, precision=3, max_line_width=200))
red = s._reduced
log = {"calls": 0}


def reduced(zt, zf, h, b, old, dt, jac):
    out = red(zt, zf, h, b, old, dt, jac)
    if jac:
        res = out[0]
        if res is not None:
            k = int(np.argmax(np.abs(res)))
            blk, j = divmod(k, n)
            H = zf - zt
            try:
                Kf = s._geometry_two(h, np.maximum(H, 0), b, s._Bn)["K_f"]
                phi = s._sig_now * Kf / s._Qn
            except Exception:
                phi = np.full(n, np.nan)
            Fc, Ff = s._froude_parts(h, H, b)
            print("   iter: |res| %.3e  block %d node %2d  h %.4f H %.4f y %.4f phi %.4f Fr_c %.3f Fr_f %.3f  len(res) %d" % (
                abs(res[k]), blk, j, h[j], H[j], h[j] - H[j], phi[j], Fc[j], Ff[j], res.size), flush=True)
    return out


s._reduced = reduced
newton = s._newton
count = {"n": 0}


def counted(dt, tol, max_iter):
    count["n"] += 1
    print("Newton solve %d, dt %.4g yr" % (count["n"], dt / 3.15576e7), flush=True)
    r = newton(dt, tol, max_iter)
    print("  -> ok %s norm %.3e iterations %d" % (r[4], r[5], s.last_iterations), flush=True)
    if count["n"] >= 6:
        raise SystemExit("stopped after 6 solves")
    return r


s._newton = counted
try:
    s.evolve(1, Y.BY.YR)
except SystemExit as e:
    print(e)
