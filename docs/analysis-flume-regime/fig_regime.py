"""Froude number against transport stage of the main threads: Grenoble gravel flume (this run, four DEMs,
each DEM's own slope, Manning-Strickler k_s 2.5 D84; per-section values from regime_main_<H>_S<S>.csv),
against the numbers given for the Tofelde/Savi sand flume and field gravel braided rivers.
Run: python -I fig_regime.py > fig_regime.out"""
import glob
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
print(__doc__)
TC = 0.0495
fig, ax = plt.subplots(figsize=(6.5, 4.6))
own = {'H1': '0.0070', 'H2': '0.0121', 'H3': '0.0107', 'H4': '0.0070'}
allF, allT = [], []
for h, s in own.items():
    A = np.loadtxt('regime_main_%s_S%s.csv' % (h, s), delimiter=',')
    F, T = A[:, 6], A[:, 8] / TC
    allF += list(F); allT += list(T)
    print('%s S %s: n %d, Fr median %.2f, Shields(hbar)/0.0495 median %.2f' % (h, s, len(F), np.median(F), np.median(T)))
allF, allT = np.array(allF), np.array(allT)
ax.scatter(allF, allT, s=6, c='0.6', edgecolors='none', zorder=1)
mF, mT = np.median(allF), np.median(allT)
ax.errorbar([mF], [mT], xerr=[[mF - np.percentile(allF, 25)], [np.percentile(allF, 75) - mF]],
            yerr=[[mT - np.percentile(allT, 25)], [np.percentile(allT, 75) - mT]], fmt='o', color='k', ms=7, lw=2.5, capsize=0, zorder=3)
ax.text(0.22, 0.3, 'gravel flume\n(this run,\nmain threads)', fontweight='bold', fontsize=10)
# sand flume: Shields ~0.3 = 5-6 x critical, Fr ~2 (task brief, from docs/analysis-tofelde-2019)
ax.add_patch(plt.Rectangle((1.8, 5), 0.4, 1, fc='none', ec='k', lw=2.5))
ax.text(1.75, 6.4, 'sand flume', fontweight='bold', fontsize=10)
# field gravel: 1.2-1.8 x critical (FIELD-REPEAT-TOPOGRAPHY.md); Fr 0.56 = 1.09 m/s / sqrt(g 0.38 m), my arithmetic
Ff = 1.09 / np.sqrt(9.81 * 0.38)
print('field: Fr = 1.09 / sqrt(9.81 * 0.38) = %.2f (primary anabranch at 7.3 m3/s, FIELD-REPEAT-TOPOGRAPHY.md l. 296-298)' % Ff)
ax.plot([Ff, Ff], [1.2, 1.8], color='0.35', lw=5, solid_capstyle='butt')
ax.text(Ff + 0.05, 2.0, 'field gravel', fontweight='bold', fontsize=10, color='0.35')
ax.axhline(1, color='k', lw=1.2, ls='--'); ax.axvline(1, color='k', lw=1.2, ls='--')
ax.text(2.35, 1.06, 'threshold', fontsize=9); ax.text(1.02, 0.13, 'Fr = 1', fontsize=9)
ax.set_yscale('log'); ax.set_xlim(0, 2.6); ax.set_ylim(0.1, 10)
ax.set_xlabel('Froude number [-]', fontweight='bold')
ax.set_ylabel('Shields stress / 0.0495 [-]', fontweight='bold')
for sp in ('top', 'right'):
    ax.spines[sp].set_visible(False)
fig.tight_layout()
fig.savefig('fig_regime.png', dpi=200); fig.savefig('fig_regime.pdf')
print('all four DEMs: n %d, Fr median %.2f [%.2f-%.2f], ratio median %.2f [%.2f-%.2f]' % (
    len(allF), mF, *np.percentile(allF, [25, 75]), mT, *np.percentile(allT, [25, 75])))
