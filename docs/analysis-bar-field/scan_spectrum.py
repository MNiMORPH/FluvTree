"""Down-valley wavelength of the bed relief on the scanned reach, to choose the bar wavelength
of the schematic field.

Run: /home/awickert/anaconda3/envs/anuga/bin/python -I scan_spectrum.py > scan_spectrum.out

INPUT: ~/Dropbox/151210_T_and_MC_IW_DW_01__DEM__0008.tif (read only), 1 mm pixels; reach x = 0.45
to 1.50 m (scan_geometry.py); valley floor taken as y = 1.05 to 1.52 m (PROPOSED: holds the thalweg of
scan_sections.csv, which stays in y 1.05 to 1.51; includes some wall foot where the valley is narrow).
METHOD: detrend the floor by a plane (least squares), then
 (1) the down-valley autocorrelation of the detrended bed, averaged over the rows of the floor,
     and its first zero crossing (a quarter wavelength for a periodic bed: L = 4 x lag);
 (2) the cross-valley position of the lowest point of each 1-cm-wide column band (the thalweg)
     and the zero crossings of its deviation from its mean: two crossings per wavelength.
Also printed: percentiles of the detrended floor and of its cross slope |dz/dy| after a Gaussian
smoothing of 5 mm (PROPOSED; the vertical resolution is 1 mm).
"""
import numpy as np
import rasterio
from scipy.ndimage import gaussian_filter

DEM = "/home/awickert/Dropbox/151210_T_and_MC_IW_DW_01__DEM__0008.tif"
X0, X1, Y0, Y1 = 0.45, 1.50, 1.05, 1.52
print(__doc__)
with rasterio.open(DEM) as src:
    z = src.read(1).astype(float)
    tr = src.transform
dx = tr.a
x = tr.c + dx * (np.arange(z.shape[1]) + 0.5)
y = tr.f + tr.e * (np.arange(z.shape[0]) + 0.5)
jx = np.where((x >= X0) & (x <= X1))[0]
iy = np.sort(np.where((y >= Y0) & (y <= Y1))[0])[::-1]
Z = z[np.ix_(iy, jx)]
X, Y = np.meshgrid(x[jx], y[iy])
A = np.c_[X.ravel(), Y.ravel(), np.ones(X.size)]
c, *_ = np.linalg.lstsq(A, Z.ravel(), rcond=None)
Zd = Z - (A @ c).reshape(Z.shape)
print("plane fit: dz/dx = %.4f, dz/dy = %.4f" % (c[0], c[1]))
Zs = gaussian_filter(Zd, 5)
dzdy = np.gradient(Zs, dx, axis=0)
print("detrended floor, percentiles 5/50/95 [mm]: %.2f %.2f %.2f; range 5-95: %.2f mm" % (
    *(np.percentile(Zd, [5, 50, 95]) * 1e3), (np.percentile(Zd, 95) - np.percentile(Zd, 5)) * 1e3))
print("|dz/dy| (5 mm smoothed), percentiles 25/50/75/90: %.4f %.4f %.4f %.4f" % tuple(np.percentile(np.abs(dzdy), [25, 50, 75, 90])))

n = Zd.shape[1]
ac = np.zeros(n // 2)
for row in Zd:
    r = row - row.mean()
    f = np.fft.rfft(r, 2 * n)
    a = np.fft.irfft(f * np.conj(f))[:n // 2]
    ac += a / a[0]
ac /= Zd.shape[0]
lag = np.arange(n // 2) * dx
i0 = int(np.argmax(ac < 0))
print("autocorrelation down-valley: first zero at lag %.3f m -> L = 4 x lag = %.2f m; smallest r over lags to %.2f m: %.2f at %.3f m" % (
    lag[i0], 4 * lag[i0], lag[-1], ac.min(), lag[np.argmin(ac)]))
for L in (0.1, 0.2, 0.3, 0.4, 0.5):
    print("  r(lag %.1f m) = %.2f" % (L, ac[int(L / dx)]))

band = 10
yth = []
for k in range(0, n - band, band):
    col = Zs[:, k:k + band].mean(axis=1)
    yth.append(y[iy][np.argmin(col)])
yth = np.array(yth)
dev = yth - yth.mean()
nc = np.sum(np.sign(dev[1:]) != np.sign(dev[:-1]))
print("thalweg y every 1 cm: mean %.3f m, sd %.3f m; zero crossings of its deviation: %d over %.2f m -> wavelength %.2f m" % (
    yth.mean(), yth.std(), nc, X1 - X0, 2 * (X1 - X0) / max(nc, 1)))
