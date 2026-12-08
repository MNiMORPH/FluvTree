"""Map of the scan reach with sections, and four cross-sections with the computed stage.

Run after scan_geometry.py:  /home/awickert/anaconda3/bin/python -I fig_scan.py
Stage: Q = 95 mL/s, S = reach-mean thalweg slope along the thread (0.0704, scan_geometry.out),
Manning-Strickler k_s = 6.8 D (black dashed) and laminar (gray dashed); from scan_stage.csv.
Elevations in the cross-sections are relative to the section's thalweg.
"""
import os, sys
import numpy as np
import rasterio
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.ndimage import median_filter
sys.path.insert(0, os.path.expanduser('~/.claude/skills/wickert-figures/scripts'))
try:
    from figstyle import use_style
    from figcheck import check_figure
    use_style()
except ImportError:
    check_figure = None

DEM = '/home/awickert/Dropbox/151210_T_and_MC_IW_DW_01__DEM__0008.tif'
with rasterio.open(DEM) as src:
    z = src.read(1); tr = src.transform
x = tr.c + tr.a * (np.arange(z.shape[1]) + 0.5)
y = tr.f + tr.e * (np.arange(z.shape[0]) + 0.5)
A = np.loadtxt('scan_sections.csv', delimiter=',')
B = np.loadtxt('scan_stage.csv', delimiter=',')
XS = [0.49, 0.81, 1.01, 1.27]   # sections drawn (x [m]); nearest 2-cm section is used

plt.rcParams.update({'axes.labelweight': 'bold', 'font.size': 10})
fig = plt.figure(figsize=(9, 9.5), constrained_layout=True)
gs = fig.add_gridspec(3, 2, height_ratios=[1.25, 1, 1])
ax0 = fig.add_subplot(gs[0, :])
j0, j1 = np.searchsorted(x, 0.40), np.searchsorted(x, 1.60)
i0, i1 = np.searchsorted(-y, -1.70), np.searchsorted(-y, 0.85)
sub = z[i0:i1, j0:j1]
# detrended: elevation minus a line fitted to the thalweg (column minimum) along x, mm
xx = x[j0:j1]
trend = np.polyval(np.polyfit(xx, sub.min(axis=0), 1), xx)
ax0.imshow((sub - trend) * 1000, cmap='gray', vmin=-5, vmax=25,
           extent=[x[j0], x[j1-1], y[i1-1], y[i0]], aspect='equal', interpolation='nearest')
for xs in A[:, 0]:
    ax0.plot([xs, xs], [0.88, 0.91], color='k', lw=1)
ax0.plot(A[:, 0], A[:, 1], 'o', ms=3, color='w', mec='k', mew=0.6)
for m, xs in enumerate(XS):
    k = np.argmin(np.abs(A[:, 0] - xs))
    ax0.plot([A[k, 0]] * 2, [0.88, 1.62], color='k', lw=2)
    ax0.text(A[k, 0], 1.635, f'{A[k,0]:.2f} m', fontsize=9, fontweight='bold', va='bottom', ha='center',
             bbox=dict(fc='w', ec='none', pad=1))
ax0.set_xlim(0.40, 1.60); ax0.set_ylim(0.85, 1.70)
ax0.set_xlabel('Distance along box, x [m]'); ax0.set_ylabel('Across box, y [m]')
ax0.text(1.555, 0.95, 'tributary\njunction', ha='right', fontsize=9, bbox=dict(fc='w', ec='none', pad=1))

iy = np.where((y >= 0.80) & (y <= 1.70))[0][::-1]
for n, xs in enumerate(XS):
    ax = fig.add_subplot(gs[1 + n // 2, n % 2])
    k = np.argmin(np.abs(A[:, 0] - xs)); xsec = A[k, 0]
    j = np.argmin(np.abs(x - xsec))
    zs = median_filter(z[iy, j], size=5, mode='nearest')
    zt = zs.min(); yy = y[iy]
    # gid clip-ok: the valley walls rise far above the floor; the panel is zoomed on the floor on purpose
    ax.plot(yy, (zs - zt) * 1000, color='k', lw=2, gid='clip-ok')
    ytl = A[k, 1]
    for law, col, name in [(0, 'k', 'Manning-Strickler stage'), (2, '0.5', 'laminar stage')]:
        b = B[(B[:, 0] == 95) & (B[:, 1] == 1) & (B[:, 2] == law) & np.isclose(B[:, 3], xsec)][0]
        hmax = b[5]; W = b[6] / 100
        eta = hmax  # mm above thalweg
        wet = (zs - zt) * 1000 < eta
        # connected wetted part around the thalweg
        k0 = np.argmin(zs); l = k0; r = k0
        while l > 0 and wet[l-1]: l -= 1
        while r < len(zs) - 1 and wet[r+1]: r += 1
        ax.plot([yy[l], yy[r]], [eta, eta], color=col, lw=2.5, ls='--')
        # no room on the line itself (the stage is a few mm above a bed with mm-scale relief):
        # label in open water-free space above, with a thin leader to the end of its line
        ax.text(0.50, 0.92 if law == 0 else 0.82, f'{name}: {hmax:.1f} mm',
                transform=ax.transAxes, color=col, fontsize=8, fontweight='bold', va='top', ha='center')
    ax.set_xlim(0.90, 1.60); ax.set_ylim(-2, 30)
    ax.set_xlabel(f'Across box, y [m], section at x = {xsec:.2f} m'); ax.set_ylabel('Height above thalweg [mm]')

if check_figure:
    check_figure(fig)
fig.savefig('fig_scan.png', dpi=150)
fig.savefig('fig_scan.pdf')
