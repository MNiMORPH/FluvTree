"""Flow threads in the NC2 overhead frames (about 1 min apart), tracked in time, and the scan geometry of each
tracked thread against its age.

Run:  /home/awickert/anaconda3/bin/python -I savi_frames.py > savi_frames.out

FRAME THREAD: the water is dyed blue, so the index s = (R - B)/mean(R, G, B) (median 3 px) is lowest where
the water is deepest. A frame thread at a section is a local minimum of s with prominence >= PS, whose
minimum is wet (savi_common.wet_mask), inside the valley floor of the scan nearest in time. Sections are
the same 10 mm sections as savi_scan_tracks.py, carried into the frame by the registration in
savi_register.txt (scan_mm = a frame_mm + b). Same chain filter (>= LMIN sections), same linking in time
(MATCH x width), same definitions of complete track, birth and death (lifecycle.py, analyze_tracks.py).

Time: frame index = minute (the file's time axis; 1466 video frames over 480 min, every third kept).
Scans at t = 30 k min, taken with the flow stopped.

SCAN GEOMETRY OF A FRAME-TRACKED THREAD: for every scan k inside a frame track's life (first frame <= 30 k - 2
<= last frame), the scan thread (savi_scan_tracks.py rules, chain >= 10 sections) at the same section
nearest to the frame thread's position in frame 30 k - 2, accepted within TOL mm. Age = 30 k - birth frame.
FILL AT DEATH: for a frame track that ends at frame f1, scans kb (30 kb <= f1, the last before the end) and
ka = kb + 1: (z of scan ka at the thread's last position, smoothed as for scan threads) minus (the thalweg z
of its matched scan thread in kb), over that scan thread's relief.
"""
import os, sys
import numpy as np
from scipy.signal import find_peaks, peak_widths
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import savi_common as C
import lifecycle as L
import savi_scan_tracks as S

PS = 0.05        # PROPOSED: prominence of a frame thread in s (pixel noise of s about 0.002-0.004)
LMIN = 10        # sections (10 cm), as the scans
MATCH = 0.5
TOL = 30.0       # mm, PROPOSED: frame thread to scan thread acceptance distance
NF = 489

P = np.loadtxt(os.path.join(C.HERE, 'savi_register.txt'))
ax_, bx_, ay_, by_ = P
dyf = ay_ * C.PIX     # scan mm per frame pixel across


def frame_threads(f, floors, xsec):
    s = C.frame_index(f)
    thr = np.percentile(s, 75) - C.WET_DROP
    out, prof = [], []
    for j, x in enumerate(xsec):
        px = int(round((x - bx_) / ax_ / C.PIX))
        r = floors[j]
        prof.append((s[px].astype(np.float32) if 0 <= px < s.shape[0] else None, thr))
        if r is None or not (0 <= px < s.shape[0]):
            out.append([]); continue
        p0 = max(int(np.ceil((r[0] - by_) / dyf)), 0); p1 = min(int(np.floor((r[1] - by_) / dyf)), s.shape[1] - 1)
        if p1 - p0 < 5:
            out.append([]); continue
        c = s[px, p0:p1 + 1]
        pk, pr = find_peaks(-c, prominence=PS)
        keep = [i for i, p in enumerate(pk) if c[p] < thr]
        if not keep:
            out.append([]); continue
        w = peak_widths(-c, pk, rel_height=0.5, prominence_data=(pr['prominences'], pr['left_bases'], pr['right_bases']))[0]
        out.append([dict(y=by_ + dyf * (p0 + pk[i]), z=c[pk[i]], relief=pr['prominences'][i], w=w[i] * dyf,
                         wetfrac=np.mean(c < thr)) for i in keep])
    return out, prof


def scan_floors(k, xsec):
    e = C.scan(k)
    return [C.floor_run(e[int(x)]) for x in xsec]


if __name__ == '__main__':
    print('=' * 78); print(__doc__)
    print(f'Registration a_x {ax_:.3f} b_x {bx_:.0f} a_y {ay_:.3f} b_y {by_:.0f}; frame pixel across = {dyf:.2f} mm. '
          f'PS {PS}, LMIN {LMIN}, MATCH {MATCH}, TOL {TOL} mm (PROPOSED). Wet: {C.WET_DROP} below the 75th percentile.')
    xs_all = {n: np.arange(a, b, S.DXS) for n, (a, b) in S.REACHES.items()}
    # scan threads (same as savi_scan_tracks, chain >= 10)
    scanT, scanZ = {}, {}
    for n, (a, b) in S.REACHES.items():
        Z = S.stack(a, b); scanZ[n] = Z
        T = L.all_threads(Z, 1.0, S.SMOOTH, S.PROM, 30)
        T = L.chain_filter(T, S.ALONG, 10)
        L.local_slopes(T, S.DXS, S.ALONG, S.NSLOPE)
        scanT[n] = T                       # index 0 = scan 1
    floors = {k: {n: scan_floors(k, xs_all[n]) for n in S.REACHES} for k in range(1, 17)}
    # frames
    FT = {n: [] for n in S.REACHES}
    PR = {n: [] for n in S.REACHES}
    for f in range(NF):
        k = int(np.clip(round(f / 30), 1, 16))
        for n in S.REACHES:
            th, prof = frame_threads(f, floors[k][n], xs_all[n])
            FT[n].append(th); PR[n].append(prof)
    for n in S.REACHES:
        FT[n] = L.chain_filter(FT[n], S.ALONG, LMIN)
    # registration check
    print('\nREGISTRATION CHECK: frame 30k-2 threads vs scan k threads at the same sections: distance to the nearest '
          'scan thread [mm]; chance = same with the scan threads of a section 300 mm away')
    for n in S.REACHES:
        d, dn = [], []
        nj = len(xs_all[n])
        for k in range(4, 17):
            for j in range(nj):
                for t in FT[n][30 * k - 2][j]:
                    if scanT[n][k - 1][j]:
                        d.append(min(abs(u['y'] - t['y']) for u in scanT[n][k - 1][j]))
                    jj = (j + 30) % nj
                    if scanT[n][k - 1][jj]:
                        dn.append(min(abs(u['y'] - t['y']) for u in scanT[n][k - 1][jj]))
        print(f'  {n}: median {np.median(d):.0f} mm (IQR {np.percentile(d,25):.0f}-{np.percentile(d,75):.0f}, n {len(d)}); '
              f'within {TOL:.0f} mm {np.mean(np.array(d) <= TOL):.2f}; chance: median {np.median(dn):.0f} mm, within '
              f'{np.mean(np.array(dn) <= TOL):.2f}')

    rows_age, rows_death = [], []
    for n in S.REACHES:
        Z = scanZ[n]; Ts = scanT[n]
        nj = len(xs_all[n])
        tr = L.link_time(FT[n], MATCH)
        comp = [t for t in tr if t['k0'] > 0 and t['k1'] < NF - 1]
        bysec = {}
        for t in tr:
            bysec.setdefault(t['j'], []).append(t)
        nfr = [sum(len(s) for s in FT[n][f]) for f in range(NF)]
        print(f'\n--- FRAMES, {n}: frame threads per frame median {np.median(nfr):.0f}; tracks {len(tr)}; complete {len(comp)}')
        life = np.array([t['k1'] - t['k0'] + 1 for t in comp])
        print('  LIFETIME of complete frame tracks [min], percentiles 10/25/50/75/90: ' +
              ' '.join(f'{v:.0f}' for v in np.percentile(life, [10, 25, 50, 75, 90])) + f'  (n {len(life)}); '
              f'fraction <= 2 min {np.mean(life <= 2):.2f}; >= 30 min {np.mean(life >= 30):.2f}; >= 60 min {np.mean(life >= 60):.2f}')
        for lmin_life in [5, 30]:
            sub = [t for t in comp if t['k1'] - t['k0'] + 1 >= lmin_life]
            # births
            wetb, reocc, split = [], [], []
            for t in sub:
                f0, th = t['obs'][0]
                c, thr = PR[n][f0 - 1][t['j']]
                py = int(round((th['y'] - by_) / dyf))
                wetb.append(c is not None and 0 <= py < len(c) and c[py] < thr)
                reocc.append(any(d['k1'] < f0 - 1 and abs(d['obs'][-1][1]['y'] - th['y']) <= MATCH * d['obs'][-1][1]['w']
                                 for d in bysec[t['j']]))
                split.append(any(d['k0'] < f0 and d['k1'] >= f0 and abs(d['obs'][0][1]['y'] - th['y']) <= 2 * th['w']
                                 for d in bysec[t['j']] if d is not t))
            print(f'  BIRTHS of tracks living >= {lmin_life} min (n {len(sub)}): position wet in the frame before {np.mean(wetb):.2f}; '
                  f'beside an older live thread (within 2 widths) {np.mean(split):.2f}; reoccupied (a thread ended there earlier) '
                  f'{np.mean(reocc):.2f}')
            jumps = []
            for t in sub:
                f1, th = t['obs'][-1]
                wm = np.mean([o['w'] for _, o in t['obs']])
                nb = [u for u in tr if u['j'] == t['j'] and f1 + 1 <= u['k0'] <= f1 + 5 and (u['k1'] - u['k0'] + 1) >= lmin_life]
                if nb:
                    jumps.append(min(abs(u['obs'][0][1]['y'] - th['y']) for u in nb) / wm)
            print(f'  tracks living >= {lmin_life} min: n {len(sub)}; lifetime median {np.median([t["k1"]-t["k0"]+1 for t in sub]):.0f} min; '
                  f'jump to the nearest thread (same lifetime class) born within 5 frames after the end, in mean frame widths: '
                  + (f'median {np.median(jumps):.2f} (IQR {np.percentile(jumps,25):.2f}-{np.percentile(jumps,75):.2f}; n {len(jumps)})' if jumps else 'n 0'))
        # scan geometry against age
        for tid, t in enumerate(tr):
            if t['k0'] == 0:
                continue          # birth not seen
            pos = {f: th for f, th in t['obs']}
            done = t['k1'] < NF - 1
            for k in range(1, 17):
                f = 30 * k - 2
                if f not in pos:
                    continue
                cand = Ts[k - 1][t['j']]
                if not cand:
                    continue
                u = min(cand, key=lambda q: abs(q['y'] - pos[f]['y']))
                if abs(u['y'] - pos[f]['y']) > TOL:
                    continue
                rows_age.append([list(S.REACHES).index(n), tid, t['k0'], t['k1'] - t['k0'] + 1, int(done), 30 * k,
                                 30 * k - t['k0'], u['w'], u['relief'], u['w'] / u['relief'], u['z'] - u['zsec'],
                                 u.get('S', np.nan) - (-np.polyfit(np.arange(Z.shape[2]) * S.DXS,
                                                                   np.nanmean(Z[k - 1], 0), 1)[0])])
        # fill at death
        for t in comp:
            f1, th = t['obs'][-1]
            kb = f1 // 30
            if kb < 1 or kb + 1 > 16 or 30 * kb < t['k0']:
                continue
            cand = Ts[kb - 1][t['j']]
            if not cand:
                continue
            u = min(cand, key=lambda q: abs(q['y'] - th['y']))
            if abs(u['y'] - th['y']) > TOL:
                continue
            za = L.zsmooth_at(Z[kb][:, t['j']], th['y'], 1.0, S.SMOOTH)
            rows_death.append([list(S.REACHES).index(n), t['k0'], f1, f1 - t['k0'] + 1, kb, u['relief'], u['w'],
                               (za - u['z']) / u['relief'] if np.isfinite(za) else np.nan])
    RA = np.array(rows_age); RD = np.array(rows_death)
    np.savetxt(os.path.join(C.HERE, 'savi_frame_age_rows.csv'), RA, delimiter=',', fmt='%.6g',
               header='reach(0=up,1=down),track_id,birth_frame,life_frames,complete(1),scan_time_min,age_min,width_mm,'
                      'relief_mm,w_over_d,z_minus_sectionmedian_mm,S_minus_Sreach')
    np.savetxt(os.path.join(C.HERE, 'savi_frame_death_rows.csv'), RD, delimiter=',', fmt='%.6g',
               header='reach,birth_frame,last_frame,life_frames,scan_before,relief_mm_before,width_mm_before,fill_over_relief')
    print('\n' + '=' * 78)
    print('SCAN GEOMETRY AGAINST AGE (frame-tracked threads whose birth was seen; one row per scan inside the life):')
    for r, n in enumerate(S.REACHES):
        m = RA[:, 0] == r
        print(f'  {n}: rows {m.sum()}, tracks {len(set(RA[m,1]))}')
        print('    age [min]   n     width [mm]  relief [mm]  w/d     z - section median [mm]  S - S_reach')
        for lo, hi in [(0, 5), (5, 15), (15, 30), (30, 60), (60, 120), (120, 500)]:
            mm = m & (RA[:, 6] >= lo) & (RA[:, 6] < hi)
            if mm.sum() == 0:
                continue
            print(f'    {lo:3d}-{hi:3d}   {mm.sum():4d}  ' + '  '.join(f'{np.nanmedian(RA[mm, c]):8.2f}' for c in [7, 8, 9, 10]) +
                  f'   {np.nanmedian(RA[mm, 11]):+.4f}')
    print('\nFILL AT DEATH (complete frame tracks matched to a scan thread in the scan before the end):')
    for r, n in enumerate(S.REACHES):
        m = RD[:, 0] == r
        for lmin_life in [1, 5, 30]:
            mm = m & (RD[:, 3] >= lmin_life) & np.isfinite(RD[:, 7])
            if mm.sum() == 0:
                continue
            v = RD[mm, 7]
            print(f'  {n}, life >= {lmin_life} min: n {mm.sum()}; fill / relief median {np.median(v):.2f} '
                  f'(IQR {np.percentile(v,25):.2f}-{np.percentile(v,75):.2f}); >= 0.5: {np.mean(v>=0.5):.2f}; >= 1: {np.mean(v>=1):.2f}; '
                  f'relief before {np.median(RD[mm,5]):.1f} mm')
