"""Quick look at one DEM: decimated map (shaded by z minus a planar fit along x) and the section-median long profile.
Run: python -I overview.py data/raw/UC1_C1_SF_02_H1_DEM.tiff > overview.out"""
import sys
import numpy as np
import rasterio
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
f = sys.argv[1]
with rasterio.open(f) as s:
    k = 6
    a = s.read(1, out_shape=(s.height // k, s.width // k)).astype(float)
    a[a == s.nodata] = np.nan
    b = s.bounds
ny, nx = a.shape
x = np.linspace(b.left, b.right, nx); y = np.linspace(b.top, b.bottom, ny)
med = np.nanmedian(a, axis=0); p10 = np.nanpercentile(a, 10, axis=0); valid = np.mean(np.isfinite(a), axis=0)
for xx in np.arange(-0.4, 8.6, 0.5):
    j = np.argmin(abs(x - xx))
    print('x %.2f  valid %.2f  median z %.4f  p10 %.4f  p90 %.4f' % (x[j], valid[j], med[j], p10[j], np.nanpercentile(a[:, j], 90)))
ok = np.isfinite(med) & (x > 0.5) & (x < 8)
S = -np.polyfit(x[ok], med[ok], 1)[0]
print('slope of section median, x 0.5-8 m: %.4f (positive = z falls with x)' % S)
d = a - np.polyval(np.polyfit(x[ok], med[ok], 1), x)[None, :]
fig, ax = plt.subplots(figsize=(16, 3.2))
ax.imshow(d, extent=[b.left, b.right, b.bottom, b.top], cmap='gray', vmin=-0.03, vmax=0.02, aspect='equal')
ax.set_xlabel('x [m]', fontweight='bold'); ax.set_ylabel('y [m]', fontweight='bold')
fig.tight_layout(); fig.savefig(sys.argv[2] if len(sys.argv) > 2 else 'overview.png', dpi=110)
