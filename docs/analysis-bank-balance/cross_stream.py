"""
Downstream and cross-stream bed-load transport across scanned sections, and where
the net cross-stream input matches the downstream export (AW, 2026-12-06).

INPUT: the DEM of a tributary run of the same setup (Savi et al.; AW: likely
statistically like Tofelde's), ~/Dropbox/151210_T_and_MC_IW_DW_01__DEM__0008.tif,
1 mm pixels, 1 mm vertical resolution; the reach x = 0.45 to 1.50 m and the valley
window of docs/analysis-tofelde-2019/scan_geometry.py; one section every 2 cm.
Each section is smoothed across the flume by a Gaussian of SIGMA (the depths are
a few times the vertical resolution, so derivatives of the raw section are noise).

PER SECTION, in this order:
1. Stage: the water level at which the wetted part connected to the thalweg
   carries Q = 95 mL/s by Manning-Strickler, u = 8.1 (h/k_s)^(1/6) sqrt(g h S),
   k_s = 6.8 D, S = 0.0704 (the reach's slope along the thread), local depth h(y).
2. Stress from the local depth (AW: wide section): theta(y) = h S / (R D).
3. DOWNSTREAM flux per unit width, solids [m2/s]:
   q_x = 3.97 sqrt(R g D^3) (theta - 0.0495)^1.5 (Wong and Parker, as in GRLP).
4. CROSS-STREAM flux [m2/s]: q_y = - l_d dq_x/dy - G q_x dz/dy
   (diffusion down the gradient of q_x; gravity down the bed), l_d = LAMBDA G,
   LAMBDA = 0.12 D (Abramian et al. 2019 as read by an agent; not read by me);
   G = 1/mu: two values, 0.25 (l_d = 0.03 D, the diffusion length the agent
   reports) and 0.88 (r / sqrt(theta) with r = 0.5 at theta 0.32, the usual
   bed-slope form). The two fluxes are also given apart.
5. NET CROSS-STREAM INPUT per unit bed area [m/s of solids]: - dq_y/dy.
6. The matching: the downstream distance over which the net cross-stream input
   to a strip equals the downstream flux through it, L = q_x / |dq_y/dy| [m];
   and the places where the net input is zero (dq_y/dy = 0), given as local
   depth over the section's greatest depth.
Printed: medians over the sections, by band of relative depth h / h_max; and
where, cell by cell, the diffusion flux is at least the gravity flux.
Run: python cross_stream.py
"""
import numpy as np
import rasterio
from scipy.ndimage import gaussian_filter1d

DEM = "/home/awickert/Dropbox/151210_T_and_MC_IW_DW_01__DEM__0008.tif"
D, R, g = 144e-6, 1.65, 9.81
Q, S, KS = 95e-6, 0.0704, 6.8 * 144e-6
LAMBDA = 0.12 * D
SIGMA = 0.010          # m, PROPOSED smoothing across the section
X0, X1, Y0, Y1, DXS = 0.45, 1.50, 0.80, 1.70, 0.02

with rasterio.open(DEM) as src:
    z = src.read(1).astype(float)
    tr = src.transform
dxp = tr.a
x = tr.c + dxp * (np.arange(z.shape[1]) + 0.5)
y = tr.f + tr.e * (np.arange(z.shape[0]) + 0.5)
iy = np.sort(np.where((y >= Y0) & (y <= Y1))[0])[::-1]
print(__doc__)
print("pixel %.1f mm; sigma %.0f mm; lambda %.3g m; Q %.3g m3/s; S %.4f; k_s %.3g m" % (dxp * 1e3, SIGMA * 1e3, LAMBDA, Q, S, KS))


def qx_of(h):
    th = h * S / (R * D)
    return 3.97 * np.sqrt(R * g * D ** 3) * np.maximum(th - 0.0495, 0.0) ** 1.5, th


bands = [(0.0, 0.25), (0.25, 0.5), (0.5, 0.75), (0.75, 1.01)]
out = {G: {b: [] for b in bands} for G in (0.25, 0.88)}
zero_at, totals = {0.25: [], 0.88: []}, []
balance, near, dist = [], [], []
for xs in np.arange(X0, X1 + 1e-9, DXS):
    j = int(np.argmin(np.abs(x - xs)))
    zs = z[iy, j]
    if not np.all(np.isfinite(zs)):
        continue
    zs = gaussian_filter1d(zs, SIGMA / dxp)
    k0 = int(np.argmin(zs))
    lo, hi = zs[k0], zs[k0] + 0.05
    for _ in range(60):
        eta = 0.5 * (lo + hi)
        wet = zs < eta
        l = k0
        while l > 0 and wet[l - 1]:
            l -= 1
        r = k0
        while r < len(zs) - 1 and wet[r + 1]:
            r += 1
        h = np.clip(eta - zs[l:r + 1], 0, None)
        Qc = np.sum(8.1 * (np.maximum(h, 1e-12) / KS) ** (1 / 6) * np.sqrt(g * h * S) * h) * dxp
        lo, hi = (eta, hi) if Qc < Q else (lo, eta)
    zz = zs[l:r + 1]
    qx, th = qx_of(h)
    if qx.max() <= 0 or h.size < 20:
        continue
    dqx, dz = np.gradient(qx, dxp), np.gradient(zz, dxp)
    rel = h / h.max()
    Qx = qx.sum() * dxp
    for G in (0.25, 0.88):
        qd, qg = -LAMBDA * G * dqx, -G * qx * dz
        qy = qd + qg
        net = -np.gradient(qy, dxp)                 # net cross-stream input [m/s]
        with np.errstate(divide="ignore", invalid="ignore"):
            L = np.where(np.abs(net) > 0, qx / np.abs(net), np.inf)
        for b in bands:
            m = (rel >= b[0]) & (rel < b[1]) & (qx > 0)
            if m.any():
                out[G][b].append((np.median(qx[m]), np.median(np.abs(qd[m])), np.median(np.abs(qg[m])),
                                  np.median(net[m]), np.median(L[m]), np.mean(net[m] > 0), np.median(th[m])))
        if G == 0.25:                               # where diffusion is at least the gravity term
            m = qx > 0
            hold = m & (np.abs(qd) >= np.abs(qg))
            hc = 0.0495 * R * D / S                # depth at the threshold of motion
            if hold.any():
                near += list(h[hold] - hc)          # depth of those cells above the threshold depth
                dist += list((h[hold] - hc) / np.maximum(np.abs(dz[hold]), 1e-6))   # and their distance from it across the bed
            balance.append((hold.sum() / m.sum(), np.median(rel[hold]) if hold.any() else np.nan,
                            np.median(np.abs(dz[hold])) if hold.any() else np.nan, np.median(np.abs(dz[m]))))
        s = np.sign(net[qx > 0])
        zero_at[G] += list(rel[qx > 0][1:][s[1:] != s[:-1]])
        if G == 0.25:
            totals.append((Qx, h.max(), (r - l + 1) * dxp, np.max(np.abs(qg)), np.max(np.abs(qd))))
T = np.array(totals)
print("sections used: %d; downstream load of a section, solids: median %.3g m3/s (the run's supply: 1.29 mL/s bulk = %.3g m3/s solids)" % (
    len(T), np.median(T[:, 0]), 1.29e-6 * 0.65))
print("greatest depth %.2f mm, wetted width %.1f cm (medians)" % (np.median(T[:, 1]) * 1e3, np.median(T[:, 2]) * 100))
for G in (0.25, 0.88):
    print("\nG = %.2f (l_d = %.3f D)" % (G, LAMBDA * G / D))
    print("%-12s %7s %11s %11s %11s %12s %10s %9s" % ("h / h_max", "Shields", "q_x m2/s", "|diff| m2/s", "|grav| m2/s", "net in m/s", "L m", "share net>0"))
    for b in bands:
        a = np.array(out[G][b])
        if len(a):
            print("%4.2f to %4.2f %7.2f %11.3g %11.3g %11.3g %12.3g %10.3g %9.2f" % (
                b[0], min(b[1], 1.0), np.median(a[:, 6]), np.median(a[:, 0]), np.median(a[:, 1]), np.median(a[:, 2]),
                np.median(a[:, 3]), np.median(a[:, 4]), np.median(a[:, 5])))
    zc = np.array(zero_at[G])
    print("places of no net cross-stream input: %d over the sections; their h / h_max quartiles %.2f %.2f %.2f" % (
        len(zc), *np.percentile(zc, [25, 50, 75])))
print("\ngravity over diffusion, greatest values per section (G 0.25): median %.0f" % np.median(T[:, 3] / T[:, 4]))

B = np.array(balance)
print("\nWhere the diffusion flux (outward) is at least the gravity flux (inward), cell by cell (the ratio of the two does not")
print("depend on G): share of the transporting width, median over sections %.3f; those cells lie at h / h_max %.2f (median);" % (
    np.nanmedian(B[:, 0]), np.nanmedian(B[:, 1])))
print("their cross slope |dz/dy| is %.4f (median) against %.4f over the whole transporting width." % (
    np.nanmedian(B[:, 2]), np.nanmedian(B[:, 3])))

hc = 0.0495 * R * D / S
print("\nAgainst the threshold of motion: threshold depth h_c = theta_c R D / S = %.3f mm (%.2f D). The cells where diffusion" % (hc * 1e3, hc / D))
print("is at least the gravity term (%d cells in all) stand %.3f mm deeper than that (median; quartiles %.3f, %.3f), which is" % (
    len(near), np.median(near) * 1e3, *(np.percentile(near, [25, 75]) * 1e3)))
print("%.1f mm across the bed from the threshold line (median; quartiles %.1f, %.1f); the pixel is %.1f mm, the smoothing %.0f mm," % (
    np.median(dist) * 1e3, *(np.percentile(dist, [25, 75]) * 1e3), dxp * 1e3, SIGMA * 1e3))
print("the wetted width %.0f mm (median)." % (np.median(T[:, 2]) * 1e3))
