"""Follow-up to line_scan.py wong_parker 4: is the width that the solver holds for
the head cell at the failed iterate a root of the width equation?
Run: PYTHONPATH=../../src python width_probe.py"""
import sys, io, contextlib
import numpy as np
sys.argv = ["line_scan.py", "wong_parker", "4", "1e-9"]
with contextlib.redirect_stdout(io.StringIO()):
    exec(open("line_scan.py").read())
print(__doc__)
H = zf - zt
def g_all(bvec):
    return (bvec - old[2]) - dt * YR * s._section(h, H, bvec, rouse=False)["dbdt"]
w = 1.0 / (1.0 + dt * YR * s.intermittency * 1.2 * s.k_w * s._tau_c / old[2])
print("cell 0 at the failed iterate: h %.6f m, H %.6f m, b_old %.4f m, dt %.4e yr; the solver's weight on its width residual %.3e" % (h[0], H[0], old[2][0], dt, w[0]))
print("width held by the solver: %.6f m; g there: %.6e m (weighted %.3e)" % (b[0], g_all(b)[0], (w * g_all(b))[0]))
for guess in (b[0], 50.0, 100.0, 103.0, 103.687, 2.0):
    bg = b.copy(); bg[0] = guess
    out = s._width(h, H, bg, old[2], dt * YR)
    print("  _width from the guess %8.3f m returns %.6f m, g there %.3e m" % (guess, out[0], g_all(np.where(np.arange(n) == 0, out, b))[0]))
print("g of cell 0 near the width held (b, g, widening, narrowing, channel stress / threshold):")
for x in (90.0, 93.0, 94.0, b[0] - 1e-3, b[0], b[0] + 1e-3, 94.2, 95.0, 100.0, 103.0, 103.3, 103.4, 103.687):
    bv = b.copy(); bv[0] = x
    sc = s._section(h, H, bv, rouse=False)
    print("  %10.4f  %+.4e  %.3e  %.3e  %.4f" % (x, g_all(bv)[0], sc["widening"][0], sc["narrowing"][0], h[0] * sc["S"][0] / (c.R * D) / c.tau_star_c))
print("how the solver reached that width: the widths of cell 0 at each iterate of this failed solve, from _reduced, are not stored;")
print("the same solve is repeated here printing them:")
zt_, zf_, h_ = s.z_t.copy(), s.z_f.copy(), s.h.copy()
res_, b_, J_ = s._reduced(zt_, zf_, h_, s.b.copy(), old, dt * YR, True)
print("  start: b %.4f, H %.5f, h %.5f, norm %.3e" % (b_[0], (zf_ - zt_)[0], h_[0], np.max(np.abs(res_))))
for it in range(30):
    st = spsolve(J_, -res_); damp = 1.0; okk = False
    for _ in range(30):
        z1, z2, h2 = zt_ + damp * st[:n], zf_ + damp * st[n:2 * n], h_ + damp * st[2 * n:]
        if np.all(h2 > 0):
            r2, b2, _ = s._reduced(z1, z2, h2, b_, old, dt * YR, False)
            if r2 is not None and np.max(np.abs(r2)) < np.max(np.abs(res_)): okk = True; break
        damp *= 0.5
    if not okk: print("  iterate %d: no descent" % it); break
    zt_, zf_, h_ = z1, z2, h2
    res_, b_, J_ = s._reduced(zt_, zf_, h_, b2, old, dt * YR, True)
    gg = (b_ - old[2]) - dt * YR * s._section(h_, zf_ - zt_, b_, rouse=False)["dbdt"]
    print("  iterate %2d: damping %.2e, b %.4f, g %.2e, H %.5f, h %.5f, norm %.3e" % (it, damp, b_[0], gg[0], (zf_ - zt_)[0], h_[0], np.max(np.abs(res_))))
