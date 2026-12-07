"""Vertical frame check between the hourly DEMs: in a small flood with no feed, much of the bar surface is
not reworked, so the MODE of dz over a 0.5 m band of x should be ~0 everywhere if the DEMs share one frame.
A mode that trends with x means a relative tilt (SfM / GCP referencing), not sediment.
Mode = center of the most populated 0.25 mm bin of dz within +-10 mm. Run: python -I dodcheck.py > dodcheck.out"""
import importlib.util, numpy as np
spec = importlib.util.spec_from_file_location('rg', 'regime.py'); rg = importlib.util.module_from_spec(spec); spec.loader.exec_module(rg)
print(__doc__)
Z = {t: rg.load(t) for t in ['H1', 'H2', 'H3', 'H4']}
x = Z['H1'][1]
bins = np.arange(-10, 10.01, 0.25)
def mode(v):
    v = v[np.isfinite(v)] * 1e3
    h, e = np.histogram(v, bins)
    return 0.5 * (e[h.argmax()] + e[h.argmax() + 1]), np.mean(np.abs(v - 0.5 * (e[h.argmax()] + e[h.argmax() + 1])) < 1.0)
for a, b in (('H1', 'H2'), ('H2', 'H3'), ('H3', 'H4'), ('H1', 'H4')):
    d = Z[b][0] - Z[a][0]
    xs, ms = [], []
    print('%s -> %s: x band [m], mode of dz [mm], fraction of cells within 1 mm of the mode' % (a, b))
    for x0 in np.arange(0.5, 7.0, 0.5):
        m = (x >= x0) & (x < x0 + 0.5)
        mo, fr = mode(d[:, m])
        xs.append(x0 + 0.25); ms.append(mo)
        print('   %.2f-%.2f  %6.2f  %.2f' % (x0, x0 + 0.5, mo, fr))
    p = np.polyfit(xs, ms, 1)
    print('   linear fit of the mode on x: %.3f mm/m (= slope change %.5f), intercept %.2f mm' % (p[0], -p[0] / 1e3, p[1]))
