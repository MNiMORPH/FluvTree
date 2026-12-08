"""Life cycle statistics of section-tracked threads in a DEM stack. Imported by trento_tracks.py and savi_tracks.py.

Definitions (printed by the caller via describe()):
- complete track: born after the first DEM and gone before the last (both ends observed).
- lifetime: number of DEMs in which the thread is present times the interval (true lifetime lies
  between (n - 1) and (n + 1) intervals).
- birth: z_prev = bed (same smoothing) at the new thalweg position in the DEM before birth.
  cut = z_prev - z_thalweg at birth; 'cut' birth if cut >= 0.5 x relief at birth (PROPOSED), else 'built'
  (relief made mostly by deposition beside it). 'on bar' if z_prev was above the section median then.
  'reoccupied' if a thread dead before k0 - 1 had its last thalweg within MATCH x its width.
- death: fill = z (DEM after the last) at the last thalweg position minus the last thalweg z; reported
  in units of the track's maximum relief; also from the deepest thalweg z of the life.
- jump: distance from the dead thread to the nearest thread born in the next DEM at the same section,
  in units of the dead thread's mean width; only where such a thread exists.
- age-normalized geometry: complete tracks with n >= 3; age = (k - k0) / (k1 - k0).
- elevation: thalweg z minus the median of the smoothed section (the mean bed at that section); slope: local thalweg slope (lifecycle.local_slopes)
  minus the reach slope of the DEM (least squares of section-mean z on x).
"""
import numpy as np
from lifecycle import zsmooth_at

CUT_FRAC = 0.5


def pct(v):
    v = np.asarray([a for a in v if np.isfinite(a)])
    if not len(v):
        return 'n 0'
    return f'median {np.median(v):.2f} (IQR {np.percentile(v,25):.2f}-{np.percentile(v,75):.2f}; n {len(v)})'


def analyze(Z, T, tracks, dt, dx, dy, smooth, match, label, out_rows=None):
    nk, ny, nx = Z.shape
    zmean = np.array([np.nanmean(z) for z in Z])
    xs = np.arange(nx) * dx
    Sreach = np.array([-np.polyfit(xs[np.isfinite(np.nanmean(z, 0))],
                                   np.nanmean(z, 0)[np.isfinite(np.nanmean(z, 0))], 1)[0] for z in Z])
    print(f'\n--- {label}: {nk} DEMs, interval {dt} min; threads per DEM ' +
          ' '.join(str(sum(len(s) for s in T[k])) for k in range(nk)))
    print(f'  reach slope of the given z per DEM (detrended data: add the removed trend): ' +
          ' '.join(f'{s:.4f}' for s in Sreach))
    comp = [t for t in tracks if t['k0'] > 0 and t['k1'] < nk - 1]
    lc = [t for t in tracks if t['k0'] == 0]; rc = [t for t in tracks if t['k1'] == nk - 1]
    print(f'  tracks {len(tracks)}; complete {len(comp)}; present in first DEM {len(lc)}; present in last {len(rc)}')
    n = np.array([t['n'] for t in comp])
    print('  LIFETIME of complete tracks [DEMs present]: ' +
          ', '.join(f'{v}: {np.sum(n==v)}' for v in range(1, nk - 1)) + f'  (x {dt} min)')
    print(f'  lifetime [min] {pct(n * dt)}')
    # births
    cuts, onbar, reocc, rel0 = [], [], [], []
    dead_by_j = {}
    for t in tracks:
        dead_by_j.setdefault(t['j'], []).append(t)
    births = [t for t in tracks if t['k0'] > 0]
    for t in births:
        k0, th = t['obs'][0]
        c = Z[k0 - 1][:, t['j']]
        zp = zsmooth_at(c, th['y'], dy, smooth)
        cuts.append((zp - th['z']) / th['relief'] if np.isfinite(zp) else np.nan)
        rel0.append(th['relief'])
        onbar.append(zp > np.nanmedian(c) if np.isfinite(zp) else np.nan)
        reocc.append(any(d['k1'] < k0 - 1 and abs(d['obs'][-1][1]['y'] - th['y']) <= match * d['obs'][-1][1]['w']
                         for d in dead_by_j[t['j']]))
    cuts = np.array(cuts)
    ok = np.isfinite(cuts)
    print(f'  BIRTHS (all tracks born after DEM 0, n {len(births)}): incision at birth / relief at birth {pct(cuts)}; '
          f'"cut" (>= {CUT_FRAC}) {np.mean(cuts[ok] >= CUT_FRAC):.2f}; previous bed above section median '
          f'{np.nanmean(np.array(onbar, float)):.2f}; reoccupied {np.mean(reocc):.2f}')
    # geometry against normalized age
    rows = []
    for tid, t in enumerate(comp):
        if t['n'] < 3:
            continue
        for k, th in t['obs']:
            a = (k - t['k0']) / (t['k1'] - t['k0'])
            rows.append([tid, a, th['w'], th['relief'], th['w'] / th['relief'], th['z'] - th['zsec'],
                         th.get('S', np.nan) - Sreach[k], th['relief'] / max(o['relief'] for _, o in t['obs'])])
    R = np.array(rows) if rows else np.zeros((0, 8))
    print(f'  GEOMETRY vs normalized age (complete tracks with n >= 3: {len(set(R[:,0])) if len(R) else 0}):')
    print('    age bin   width [mm]          relief [mm]         w/d                  z - mean bed [mm]    S - S_reach')
    for lo, hi in [(0, 0.01), (0.01, 0.5), (0.5, 0.99), (0.99, 1.01)]:
        m = (R[:, 1] >= lo) & (R[:, 1] < hi) if len(R) else []
        if not np.any(m):
            continue
        print(f'    {lo:.2f}-{hi:.2f}  ' + '  '.join(f'{np.nanmedian(R[m, c]):7.2f} (n {np.sum(np.isfinite(R[m, c])):4d})'
                                               for c in [2, 3, 4, 5]) +
              f'  {np.nanmedian(R[m, 6]):+.4f} (n {np.sum(np.isfinite(R[m, 6])):4d})')
    # deaths
    fills, fillmin, jumps, kinds = [], [], [], []
    for t in [t for t in tracks if t['k1'] < nk - 1]:
        k1, th = t['obs'][-1]
        zr = zsmooth_at(Z[k1 + 1][:, t['j']], th['y'], dy, smooth)
        rmax = max(o['relief'] for _, o in t['obs']); zmin = min(o['z'] for _, o in t['obs'])
        fills.append((zr - th['z']) / rmax); fillmin.append((zr - zmin) / rmax)
        wmean = np.mean([o['w'] for _, o in t['obs']])
        newb = [u for u in tracks if u['j'] == t['j'] and u['k0'] == k1 + 1]
        if newb:
            jumps.append(min(abs(u['obs'][0][1]['y'] - th['y']) for u in newb) / wmean)
    print(f'  DEATHS (all tracks gone before the last DEM, n {len(fills)}): fill at the last thalweg position, '
          f'in units of max relief: {pct(fills)}; fraction >= 0.5: {np.nanmean(np.array(fills) >= 0.5):.2f}; '
          f'>= 1: {np.nanmean(np.array(fills) >= 1):.2f}')
    print(f'    fill from the deepest thalweg of the life / max relief: {pct(fillmin)}')
    print(f'    nearest thread born in the next DEM at the same section, distance / mean width: {pct(jumps)}')
    if out_rows is not None:
        out_rows.extend([[label] + list(r[1:]) + [r[0]] for r in rows])  # track_id = index within this run
    return R
