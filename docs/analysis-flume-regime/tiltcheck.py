"""Are the four DEMs in one vertical frame? Section-median z along x for each DEM, and the z of the
cells beyond the bed (flume edges, rows outside y 0.01-1.49 m), which should not change between scans.
Run: python -I tiltcheck.py > tiltcheck.out"""
import numpy as np, rasterio
from scipy.ndimage import median_filter
print(__doc__)
P = {}
for tag in ['H1', 'H2', 'H3', 'H4']:
    with rasterio.open('data/raw/UC1_C1_SF_02_%s_DEM.tiff' % tag) as s:
        k = 6
        a = s.read(1, out_shape=(s.height // k, s.width // k)).astype(float); a[a == s.nodata] = np.nan
        b = s.bounds
    x = np.linspace(b.left, b.right, a.shape[1]); y = np.linspace(b.top, b.bottom, a.shape[0])
    P[tag] = (x, y, a)
    print(tag, 'shape', a.shape, 'bounds', ['%.4f' % v for v in b])
xs = np.arange(0.5, 7.01, 0.5)
print('\nsection median z [mm] at x (bed y 0.03-1.46 m):')
print('   x  ' + ' '.join('%7s' % t for t in P))
for xx in xs:
    row = []
    for t, (x, y, a) in P.items():
        j = np.argmin(abs(x - xx)); m = (y > 0.03) & (y < 1.46)
        row.append(np.nanmedian(a[m, j]) * 1e3)
    print('%5.2f ' % xx + ' '.join('%7.1f' % v for v in row))
print('\nedge rows (y < 0.012 or y > 1.485 m): median z [mm] and valid fraction, by x')
for xx in xs:
    row = []
    for t, (x, y, a) in P.items():
        j = np.argmin(abs(x - xx))
        for m in ((y < 0.012), (y > 1.485)):
            v = a[m, max(j-5,0):j+5]
            row.append('%7.1f/%.2f' % (np.nanmedian(v) * 1e3 if np.isfinite(v).any() else np.nan, np.isfinite(v).mean()))
    print('%5.2f ' % xx + ' '.join(row))
# slope of differences
x, y, a1 = P['H1']; m = (y > 0.03) & (y < 1.46); jx = (x > 0.5) & (x < 7)
for t in ['H2', 'H3', 'H4']:
    _, _, a2 = P[t]
    n = min(a1.shape[1], a2.shape[1])
    d = np.nanmedian((a2[:, :n] - a1[:, :n])[m], axis=0)
    ok = jx[:n] & np.isfinite(d)
    p = np.polyfit(x[:n][ok], d[ok], 1)
    print('%s - H1: section-median dz, linear fit on x 0.5-7 m: slope %.5f, intercept %.2f mm' % (t, p[0], p[1] * 1e3))
