"""Thread behavior between the hourly dry-bed DEMs H1..H4 of run UC1_C1_SF_02 (Johannot & Recking 2026).

Run: /home/awickert/anaconda3/bin/python -I behavior.py > behavior.out

Threads at each section are picked exactly as in regime.py (same smoothing, prominence 3.1 mm, chain filter).
Linking in time: lifecycle.link_time (docs/analysis-thread-lifecycle), a thread continues if the next DEM has a
thread at the same section within MATCH x its width (0.5, as for Trento and Savi), one-to-one, nearest first.
Quantities per interval (1 h of flow each; the flow was stopped and restarted between):
- CONTINUING: lateral shift |dy| of the thalweg in units of the thread's width at half relief; change of
  thalweg elevation; change of relief.
- ENDED (no match in the next DEM): fill at the old thalweg position = z_next(y_old) - z_old(y_old) (smoothed
  sections), in units of the old relief; distance from the old thalweg to the nearest thread in the next DEM,
  in old widths ("moved" if <= 1.5 widths, PROPOSED, else "abandoned or switched").
- The deepest thread of each section (MAIN, largest relief) followed the same way.
- DoD over the reach: fraction of cells with |dz| > 2 x sqrt(SDE1^2 + SDE2^2) (PROPOSED level of detection).
Same comparisons as docs/analysis-thread-lifecycle (Savi: death fill / max relief, nearest thread in the
next scan in widths), but intervals here are 60 min against 30 min there.
"""
import sys
import numpy as np
from scipy.ndimage import median_filter
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-thread-lifecycle')
sys.path.insert(0, '/home/awickert/models/FluvTree-backwater/docs/analysis-flume-regime')
import lifecycle  # noqa: E402
import importlib.util  # noqa: E402

spec = importlib.util.spec_from_file_location('rg', '/home/awickert/models/FluvTree-backwater/docs/analysis-flume-regime/regime.py')
rg = importlib.util.module_from_spec(spec); spec.loader.exec_module(rg)

MATCH = 0.5
MOVED = 1.5
TAGS = ['H1', 'H2', 'H3', 'H4']
print(__doc__)
Zs, Ts = [], []
for tag in TAGS:
    Z, x, y, dx = rg.load(tag)
    js, T = rg.threads_of(Z, y, dx)
    T = lifecycle.chain_filter([T], 1.0, rg.LMIN)[0]
    Zs.append(Z); Ts.append(T)
    print('%s: sections %d, threads %d' % (tag, len(T), sum(len(t) for t in T)))
dy = y[1] - y[0]

# FRAME CORRECTION (dodcheck.out: the DEMs are tilted against each other by up to ~10 mm over the reach).
# For each pair, the mode of dz (0.25 mm bins within +-30 mm) in 0.25 m bands of x, linearly interpolated
# in x, is taken as the frame offset and subtracted from every elevation difference below (PROPOSED: assumes
# the most common dz in a band is unchanged bed).
bins = np.arange(-30, 30.01, 0.25) * 1e-3
CORR = []
for k in range(3):
    d = Zs[k + 1] - Zs[k]
    xc, mc = [], []
    for x0 in np.arange(rg.X0, rg.X1 - 0.01, 0.25):
        m = (x >= x0) & (x < x0 + 0.25)
        v = d[:, m].ravel(); v = v[np.isfinite(v)]
        h, e = np.histogram(v, bins)
        xc.append(x0 + 0.125); mc.append(0.5 * (e[h.argmax()] + e[h.argmax() + 1]))
    CORR.append(np.interp(x, xc, mc))
    print('frame offset %s->%s [mm] at x 0.6, 2, 3.5, 5, 6.9 m: %s' % (TAGS[k], TAGS[k + 1], ' '.join(
        '%.1f' % (np.interp(xx, xc, mc) * 1e3) for xx in (0.6, 2, 3.5, 5, 6.9))))


def smooth_sec(Z, j):
    c = Z[:, j]
    return median_filter(np.where(np.isfinite(c), c, np.nanmedian(c)), size=rg.SMOOTH, mode='nearest')


def pct(v):
    v = np.asarray(v, float); v = v[np.isfinite(v)]
    return ('%.2f [%.2f-%.2f] (n %d)' % (np.median(v), *np.percentile(v, [25, 75]), len(v))) if len(v) else 'n 0'


tracks = lifecycle.link_time(Ts, MATCH)
print('\nTRACKS (thread at a section followed in time): %d; seen in 1/2/3/4 DEMs: %s' % (
    len(tracks), ' '.join(str(sum(t['n'] == k for t in tracks)) for k in range(1, 5))))
allshift, allfill, alldist, alldz = [], [], [], []
for k in range(3):
    shift, dzt, drel, fill, dist, moved = [], [], [], [], [], []
    nend = ncont = 0
    for tr in tracks:
        obs = dict(tr['obs'])
        if k not in obs:
            continue
        a = obs[k]; j = js[tr['j']]
        if k + 1 in obs:
            b = obs[k + 1]; ncont += 1
            shift.append(abs(b['y'] - a['y']) / a['w']); dzt.append((b['z'] - a['z'] - CORR[k][j]) * 1e3); drel.append((b['relief'] - a['relief']) * 1e3)
        else:
            nend += 1
            c1 = smooth_sec(Zs[k + 1], j) - CORR[k][j]
            i = int(round((a['y'] - y[0]) / dy))
            fill.append((c1[i] - a['z']) / a['relief'])
            nxt = Ts[k + 1][tr['j']]
            d = min(abs(t['y'] - a['y']) for t in nxt) / a['w'] if nxt else np.nan
            dist.append(d)
    nb = sum(1 for tr in tracks if tr['k0'] == k + 1)
    print('\nINTERVAL %s -> %s (60 min of flow): threads %d; continue %d (%.2f); end %d (%.2f); born in %s %d' % (
        TAGS[k], TAGS[k + 1], ncont + nend, ncont, ncont / (ncont + nend), nend, nend / (ncont + nend), TAGS[k + 1], nb))
    print('  continuing: lateral shift / width  %s;  thalweg dz [mm] %s;  d relief [mm] %s' % (pct(shift), pct(dzt), pct(drel)))
    fill = np.array(fill); dist = np.array(dist)
    print('  ended: fill at old thalweg / relief %s;  fraction filled >= 0.5: %.2f, >= 1: %.2f; scoured (fill < 0): %.2f' % (
        pct(fill), np.mean(fill >= 0.5), np.mean(fill >= 1), np.mean(fill < 0)))
    print('  ended: nearest thread in next DEM / old width %s; <= %.1f widths ("moved", PROPOSED) %.2f' % (
        pct(dist), MOVED, np.nanmean(dist <= MOVED)))
    mv = dist <= MOVED
    print('  ended and moved: fill %s;  ended and not moved: fill %s' % (pct(fill[mv]), pct(fill[~mv])))
    allshift += shift; allfill += list(fill); alldist += list(dist); alldz += dzt
    # main (deepest) thread
    ms, mf = [], []
    for jj in range(len(js)):
        A, B = Ts[k][jj], Ts[k + 1][jj]
        if not A or not B:
            continue
        a = max(A, key=lambda t: t['relief']); b = max(B, key=lambda t: t['relief'])
        ms.append(abs(b['y'] - a['y']) / a['w'])
        c1 = smooth_sec(Zs[k + 1], js[jj]) - CORR[k][js[jj]]; i = int(round((a['y'] - y[0]) / dy))
        mf.append((c1[i] - a['z']) / a['relief'])
    ms = np.array(ms); mf = np.array(mf)
    print('  MAIN (deepest) thread of each section: shift of the deepest thalweg / width %s; same thread (shift <= 0.5) %.2f; '
          '> 3 widths %.2f; fill at old main thalweg / relief %s' % (pct(ms), np.mean(ms <= 0.5), np.mean(ms > 3), pct(mf)))
    # DoD
    lod = 2 * np.hypot(rg.SDE[TAGS[k]], rg.SDE[TAGS[k + 1]])
    d = Zs[k + 1] - Zs[k] - CORR[k][None, :]
    print('  DoD: median dz after frame correction %.2f mm; |dz| > %.1f mm (LoD) in %.3f of cells; '
          'erosion %.3f, deposition %.3f; net volume %.2f L (bulk)' % (
              np.nanmedian(d) * 1e3, lod * 1e3, np.nanmean(np.abs(d) > lod), np.nanmean(d < -lod), np.nanmean(d > lod),
              np.nansum(d) * dx * dx * 1e3))
print('\nALL INTERVALS: continuing shift / width %s; ended fill / relief %s; nearest next thread / width %s' % (
    pct(allshift), pct(allfill), pct(alldist)))
