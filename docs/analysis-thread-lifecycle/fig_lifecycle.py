"""Figures: (1) thread width and relief against normalized age (Savi NC2 scans), (2) map of three scans with
tracked threads, (3) example wet / deep classifications of frames (check by eye).

Run:  /home/awickert/anaconda3/bin/python -I fig_lifecycle.py > fig_lifecycle.out
Same thread rules as savi_scan_tracks.py (chain >= 10 sections). Complete tracks seen in >= 3 scans.
"""
import os, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.expanduser('~/.claude/skills/wickert-figures/scripts'))
import savi_common as C
import lifecycle as L
import savi_scan_tracks as S
try:
    from figstyle import use_style
    from figcheck import check_figure
except ImportError:
    use_style = lambda: None
    check_figure = lambda fig, **k: print('figcheck not available')

use_style()
HERE = C.HERE
rng = np.random.default_rng(1)
NB = 5   # normalized-age bins for the mean line

tracks = {}
for n, (a, b) in S.REACHES.items():
    Z = S.stack(a, b)
    T = L.chain_filter(L.all_threads(Z, 1.0, S.SMOOTH, S.PROM, 30), S.ALONG, 10)
    tr = L.link_time(T, S.MATCH)
    tracks[n] = (Z, T, [t for t in tr if t['k0'] > 0 and t['k1'] < Z.shape[0] - 1 and t['n'] >= 3])

# ---------- figure 1: width and relief against normalized age ----------
fig, axs = plt.subplots(2, 1, figsize=(6.5, 7.0), sharex=True)
up, dn = list(S.REACHES)
print('FIGURE 1 inputs: complete scan tracks with >= 3 scans; upstream', len(tracks[up][2]), 'downstream', len(tracks[dn][2]))
edges = np.linspace(0, 1, NB + 1)
_c = tracks[dn][2]
SAMPLE = [_c[i] for i in rng.choice(len(_c), 40, replace=False)]   # the same 40 threads in both panels
for ax, key, lab in [(axs[0], 'w', 'Width at half relief [mm]'), (axs[1], 'relief', 'Relief below lower bar top [mm]')]:
    comp = tracks[dn][2]
    for t in SAMPLE:
        a = [(k - t['k0']) / (t['k1'] - t['k0']) for k, _ in t['obs']]
        ax.plot(a, [o[key] for _, o in t['obs']], color='0.75', lw=0.8, zorder=1)
    means = {}
    for n, col in [(dn, 'k'), (up, '0.45')]:
        A = np.array([[(k - t['k0']) / (t['k1'] - t['k0']), o[key]] for t in tracks[n][2] for k, o in t['obs']])
        idx = np.clip(np.digitize(A[:, 0], edges) - 1, 0, NB - 1)
        mx = np.array([A[idx == i, 0].mean() for i in range(NB)]); my = np.array([A[idx == i, 1].mean() for i in range(NB)])
        ax.plot(mx, my, color=col, lw=3, zorder=3, solid_capstyle='round')
        means[n] = (mx, my)
        print(f'  {key} mean by bin {n}: ' + ' '.join(f'{v:.1f}' for v in my) + ' (bins ' +
              ' '.join(str(int(np.sum(idx == i))) for i in range(NB)) + ' obs)')
    ax.set_ylabel(lab, fontweight='bold')
    ymax = max(max(max(o[key] for _, o in t['obs']) for t in SAMPLE), max(max(m[1]) for m in means.values()))
    ax.set_ylim(0, ymax * 1.05); ax.set_xlim(-0.03, 1.42)
    ax.set_xticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.spines['bottom'].set_bounds(0, 1)
    (mxd, myd), (mxu, myu) = means[dn], means[up]
    hi_is_dn = myd[-1] >= myu[-1]
    ax.text(1.04, myd[-1], 'Downstream\nmean', ha='left', va='bottom' if hi_is_dn else 'top', fontsize=9, fontweight='bold')
    ax.text(1.04, myu[-1], 'Upstream\nmean', ha='left', va='top' if hi_is_dn else 'bottom', fontsize=9, fontweight='bold', color='0.35')
    ax.text(1.04, 0.92 * ymax, 'Gray: 40\ndownstream\nthreads', ha='left', va='top', fontsize=8, color='0.45')
axs[1].set_xlabel('Age / lifetime [-]', fontweight='bold')
axs[1].xaxis.set_label_coords(0.5 / 1.45 * 1.03 + 0.02, -0.1)
fig.tight_layout()
check_figure(fig)
fig.savefig(os.path.join(HERE, 'fig_width_relief_age.png'), dpi=150); fig.savefig(os.path.join(HERE, 'fig_width_relief_age.pdf'))

# ---------- figure 2: map of three scans, downstream reach, with tracked threads ----------
Z, T, comp = tracks[dn]
tr_all = L.link_time(T, S.MATCH)
ks = [6, 7, 8]          # scan indices (scan 7, 8, 9 -> t = 210, 240, 270 min)
fig, axs = plt.subplots(3, 1, figsize=(7.5, 8.2), sharex=True)
x0 = S.REACHES[dn][0]
xs = x0 + np.arange(Z.shape[2]) * S.DXS
for ax, i in zip(axs, ks):
    z = Z[i]
    det = z - np.nanmedian(z, axis=0)[None, :]
    ax.imshow(det, origin='lower', cmap='gray', vmin=-15, vmax=15, aspect='auto',
              extent=[xs[0] - 5, xs[-1] + 5, -0.5, z.shape[0] - 0.5])
    new = [(t['j'], th['y']) for t in tr_all for k, th in t['obs'] if k == i and t['k0'] == i]
    old = [(t['j'], th['y']) for t in tr_all for k, th in t['obs'] if k == i and t['k0'] < i]
    ax.plot([xs[j] for j, _ in old], [y for _, y in old], 'o', ms=1.6, color='k')
    ax.plot([xs[j] for j, _ in new], [y for _, y in new], 'o', ms=2.2, mfc='w', mec='w')
    ax.set_ylim(150, 1450)
    ax.set_ylabel('y [mm]', fontweight='bold')
    ax.text(0.01, 0.95, f'Scan at {30*(i+1)} min', transform=ax.transAxes, ha='left', va='top', fontsize=9,
            fontweight='bold', bbox=dict(fc='w', ec='none', pad=1.5))
    print(f'FIGURE 2 scan {i+1}: thalweg points of threads present before {len(old)}, new at this scan {len(new)}')
axs[0].text(0.99, 0.95, 'Black: thread seen in the scan before\nWhite: thread new in this scan',
            transform=axs[0].transAxes, ha='right', va='top', fontsize=8, bbox=dict(fc='w', ec='none', pad=1.5))
axs[-1].set_xlabel('Distance down the flume, x [mm]', fontweight='bold')
fig.tight_layout()
check_figure(fig)
fig.savefig(os.path.join(HERE, 'fig_map_threads.png'), dpi=150); fig.savefig(os.path.join(HERE, 'fig_map_threads.pdf'))

# ---------- figure 3: wet / deep classification examples (diagnostic) ----------
ax_, bx_, ay_, by_ = np.loadtxt(os.path.join(HERE, 'savi_register.txt'))
fig, axs = plt.subplots(3, 2, figsize=(12, 8.5))
for r, f in enumerate([58, 238, 418]):
    with C.nc.Dataset(C.IMGS) as d:
        rgb = np.dstack([np.ma.filled(d[c][f], 0) for c in ['red', 'green', 'blue']]).transpose(1, 0, 2)
    s = C.frame_index(f); p75 = np.percentile(s, 75)
    X = ax_ * np.arange(s.shape[0]) * C.PIX + bx_; Y = ay_ * np.arange(s.shape[1]) * C.PIX + by_
    ext = [X[0], X[-1], Y[0], Y[-1]]
    axs[r, 0].imshow(np.clip(rgb, 0, 1), origin='lower', extent=ext, aspect='equal')
    cls = np.zeros(s.shape); cls[s < p75 - 0.12] = 1; cls[s < p75 - 0.25] = 2
    axs[r, 1].imshow(cls.T, origin='lower', extent=ext, cmap='Greys', vmin=0, vmax=2, aspect='equal')
    for a in axs[r]:
        a.set_xlim(0, 3400); a.set_ylim(0, 1700)
    axs[r, 0].text(30, 1650, f'Frame {f}', va='top', fontweight='bold', bbox=dict(fc='w', ec='none', pad=1.5))
    axs[r, 1].text(30, 1650, 'White dry; gray wet; black deep', va='top', fontsize=8, bbox=dict(fc='w', ec='none', pad=1.5))
    print(f'FIGURE 3 frame {f}: wet fraction {np.mean(cls >= 1):.3f}, deep fraction {np.mean(cls == 2):.3f}')
for a in axs[-1]:
    a.set_xlabel('x [mm] (scan frame)', fontweight='bold')
for a in axs[:, 0]:
    a.set_ylabel('y [mm]', fontweight='bold')
fig.tight_layout()
fig.savefig(os.path.join(HERE, 'fig_wet_examples.png'), dpi=110)
