"""When was each scanned thread carrying water? Frame timing of the births and deaths of scan-tracked threads.

Run:  /home/awickert/anaconda3/bin/python -I savi_activity.py > savi_activity.out

Why this and not frame-only tracking: savi_frames.out shows that minima of the frame index flicker (median
life 1-2 min) and sit near scan thalwegs only a little more often than chance, so frame minima are not
threads. Instead each SCAN thread (savi_scan_tracks.py rules, chain >= 10 sections) is followed in the
frames AT ITS OWN THALWEG.

ACTIVE: a thread at a section is active in a frame if the frame index s (savi_common.frame_index) at its
thalweg, taken as the minimum of s within +-TOLA mm across (registration slack), is below the frame's 75th
percentile minus DROP. Two levels: DROP = 0.12 ('wet', = savi_common.WET_DROP) and DROP = 0.25 ('deep',
strongly dyed water). Frames 30 k - 30 .. 30 k + 28 around scan k.

BIRTH FRAME of a scan track first seen in scan k0 (absent in scan k0 - 1): the first frame of the last
unbroken active run that reaches frame 30 k0 - 2; if the position was active in every frame since
30 (k0 - 1), the birth is 'flow before relief' and the birth frame is set to 30 (k0 - 1) (a lower bound
on age). If inactive at 30 k0 - 2: 'not active at birth'.
DEATH FRAME of a scan track last seen in scan k1 (absent in k1 + 1): at its k1 thalweg, the first frame after
30 k1 that begins an inactive run lasting to 30 (k1 + 1) - 2; if still active at 30 (k1 + 1) - 2, the thread
'filled while active' (relief gone, water still there).
"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import savi_common as C
import lifecycle as L
import savi_scan_tracks as S

TOLA = 20.0      # mm, PROPOSED
DROPS = {'wet': 0.12, 'deep': 0.25}   # PROPOSED
NF = 489
ax_, bx_, ay_, by_ = np.loadtxt(os.path.join(C.HERE, 'savi_register.txt'))
dyf = ay_ * C.PIX


def pct(v):
    v = np.asarray([a for a in v if np.isfinite(a)], float)
    if not len(v):
        return 'n 0'
    return f'median {np.median(v):.2f} (IQR {np.percentile(v,25):.2f}-{np.percentile(v,75):.2f}; n {len(v)})'


if __name__ == '__main__':
    print('=' * 78); print(__doc__)
    print(f'TOLA {TOLA} mm, DROPS {DROPS} (PROPOSED); registration {ax_:.3f} {bx_:.0f} {ay_:.3f} {by_:.0f}.')
    xs_all = {n: np.arange(a, b, S.DXS) for n, (a, b) in S.REACHES.items()}
    # frame profiles at the section columns, relative to each frame's 75th percentile
    pxs = {n: np.round((xs_all[n] - bx_) / ax_ / C.PIX).astype(int) for n in S.REACHES}
    PRO = {n: np.zeros((NF, len(xs_all[n]), 480), np.float32) for n in S.REACHES}
    for f in range(NF):
        s = C.frame_index(f); p75 = np.percentile(s, 75)
        for n in S.REACHES:
            PRO[n][f] = (s[pxs[n], :] - p75).astype(np.float32)
    rows = []
    for n, (a, b) in S.REACHES.items():
        Z = S.stack(a, b)
        T = L.all_threads(Z, 1.0, S.SMOOTH, S.PROM, 30)
        T = L.chain_filter(T, S.ALONG, 10)
        L.local_slopes(T, S.DXS, S.ALONG, S.NSLOPE)
        tr = L.link_time(T, S.MATCH)
        Sreach = [-np.polyfit(np.arange(Z.shape[2]) * S.DXS, np.nanmean(Z[k], 0), 1)[0] for k in range(Z.shape[0])]
        nk = Z.shape[0]      # index i = scan i + 1

        def act(f, j, y, drop):
            p0 = int(np.floor((y - TOLA - by_) / dyf)); p1 = int(np.ceil((y + TOLA - by_) / dyf))
            p0 = max(p0, 0); p1 = min(p1, 479)
            return PRO[n][f, j, p0:p1 + 1].min() < -drop

        print('\n' + '=' * 78 + f'\n{n}')
        for lev, drop in DROPS.items():
            # activity of live threads around each scan
            fr = []
            for t in tr:
                for i, th in t['obs']:
                    k = i + 1
                    fs = [f for f in range(30 * k - 15, 30 * k + 14) if 0 <= f < NF]
                    fr.append(np.mean([act(f, t['j'], th['y'], drop) for f in fs]))
            fr = np.array(fr)
            print(f'  [{lev}] scan threads (all observations): fraction of frames active within +-15 min of the scan: '
                  f'{pct(fr)}; fraction of threads active >= 90 % of frames {np.mean(fr >= 0.9):.2f}; <= 10 % {np.mean(fr <= 0.1):.2f}')
            # births
            kinds, bframe = {'run': 0, 'flow before relief': 0, 'not active at birth': 0}, {}
            for tid, t in enumerate(tr):
                i0, th = t['obs'][0]
                if i0 == 0:
                    continue
                k0 = i0 + 1
                fs = list(range(30 * (k0 - 1), 30 * k0 - 1))
                A = [act(f, t['j'], th['y'], drop) for f in fs]
                if not A[-1]:
                    kinds['not active at birth'] += 1; continue
                if all(A):
                    kinds['flow before relief'] += 1; bframe[tid] = fs[0]; continue
                last_off = max(q for q, v in enumerate(A) if not v)
                kinds['run'] += 1; bframe[tid] = fs[last_off + 1]
            nb = sum(kinds.values())
            print(f'  [{lev}] BIRTHS (scan tracks first seen after scan 1, n {nb}): ' +
                  ', '.join(f'{k} {v} ({v/nb:.2f})' for k, v in kinds.items()))
            ages = [30 * (t['obs'][0][0] + 1) - bframe[tid] for tid, t in enumerate(tr) if tid in bframe]
            print(f'    time from the onset of flow to the first scan showing the thread [min]: {pct(ages)}')
            # deaths
            dk = {'abandoned': 0, 'filled while active': 0, 'not active at last scan': 0}
            dframe, tail = {}, []
            for tid, t in enumerate(tr):
                i1, th = t['obs'][-1]
                if i1 == nk - 1:
                    continue
                k1 = i1 + 1
                if not act(30 * k1 - 2, t['j'], th['y'], drop):
                    dk['not active at last scan'] += 1; continue
                fs = list(range(30 * k1 + 1, 30 * (k1 + 1) - 1))
                A = [act(f, t['j'], th['y'], drop) for f in fs]
                if A[-1]:
                    dk['filled while active'] += 1; continue
                last_on = max([q for q, v in enumerate(A) if v], default=-1)
                dk['abandoned'] += 1; dframe[tid] = fs[last_on + 1]; tail.append(fs[last_on + 1] - 30 * k1)
            nd = sum(dk.values())
            print(f'  [{lev}] DEATHS (scan tracks gone before scan 16, n {nd}): ' +
                  ', '.join(f'{k} {v} ({v/nd:.2f})' for k, v in dk.items()))
            print(f'    abandoned: minutes after the last scan showing it until the water left: {pct(tail)}')
            life = [dframe[tid] - bframe[tid] for tid in bframe if tid in dframe]
            print(f'    LIFETIME (birth frame to abandonment frame, both timed) [min]: {pct(life)}; percentiles 10/90 '
                  + (' '.join(f'{v:.0f}' for v in np.percentile(life, [10, 90])) if life else ''))
            # fill at death, by kind
            for kind_name, cond in [('abandoned', lambda tid: tid in dframe), ('all deaths', lambda tid: True)]:
                fills = []
                for tid, t in enumerate(tr):
                    i1, th = t['obs'][-1]
                    if i1 == nk - 1 or not cond(tid):
                        continue
                    za = L.zsmooth_at(Z[i1 + 1][:, t['j']], th['y'], 1.0, S.SMOOTH)
                    rmax = max(o['relief'] for _, o in t['obs'])
                    fills.append((za - th['z']) / rmax)
                print(f'    fill at death / max relief, {kind_name}: {pct(fills)}; >= 1: {np.nanmean(np.array(fills) >= 1):.2f}')
            # geometry vs age in minutes
            if lev == 'wet':
                for tid, t in enumerate(tr):
                    if tid not in bframe:
                        continue
                    for i, th in t['obs']:
                        k = i + 1
                        rows.append([list(S.REACHES).index(n), tid, bframe[tid], dframe.get(tid, -1), 30 * k,
                                     30 * k - bframe[tid], th['w'], th['relief'], th['w'] / th['relief'],
                                     th['z'] - th['zsec'], th.get('S', np.nan) - Sreach[i],
                                     int(t['obs'][0][1] is th)])
    R = np.array(rows)
    np.savetxt(os.path.join(C.HERE, 'savi_activity_age_rows.csv'), R, delimiter=',', fmt='%.6g',
               header='reach(0=up,1=down),track_id,birth_frame,death_frame(-1=not timed),scan_time_min,age_min,width_mm,'
                      'relief_mm,w_over_d,z_minus_sectionmedian_mm,S_minus_Sreach,first_observation(1)')
    print('\n' + '=' * 78)
    print("GEOMETRY AGAINST AGE [min since the onset of flow at the thalweg, 'wet' level] (scan threads with a timed birth):")
    for r, n in enumerate(S.REACHES):
        m = R[:, 0] == r
        print(f'  {n}: rows {m.sum()}, tracks {len(set(R[m,1]))}')
        print('    age [min]   n     width [mm]  relief [mm]  w/d     z - section median [mm]  S - S_reach (median, IQR)')
        for lo, hi in [(0, 10), (10, 20), (20, 30), (30, 60), (60, 120), (120, 500)]:
            mm = m & (R[:, 5] >= lo) & (R[:, 5] < hi)
            if mm.sum() == 0:
                continue
            sv = R[mm, 10]; sv = sv[np.isfinite(sv)]
            print(f'    {lo:3d}-{hi:3d}   {mm.sum():4d}  ' + '  '.join(f'{np.nanmedian(R[mm, c]):8.2f}' for c in [6, 7, 8, 9]) +
                  f'   {np.median(sv):+.4f} ({np.percentile(sv,25):+.4f} to {np.percentile(sv,75):+.4f})')
