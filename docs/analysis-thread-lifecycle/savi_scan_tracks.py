"""Thread life cycle in the NC2 scans alone (16 scans, 30 min apart), with the same section tracking as Trento.

Run:  /home/awickert/anaconda3/bin/python -I savi_scan_tracks.py > savi_scan_tracks.out

Scans 1-16 (t = 30-480 min); scan 0 (t = 0) is the bed before the run and is not used for threads.
Sections every DXS mm across the valley floor (savi_common.floor_run; cells outside the floor set to NaN),
in two reaches of the main valley that avoid the tributary junction and fan.
"""
import os, sys
import numpy as np
from scipy.ndimage import median_filter
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import savi_common as C
import lifecycle as L
import analyze_tracks as A

DXS = 10                 # mm between sections, PROPOSED
REACHES = {'upstream (x 200-1100 mm)': (200, 1100), 'downstream (x 2000-3200 mm)': (2000, 3200)}   # PROPOSED
SMOOTH = 5               # mm running median across (as scan_geometry.py)
PROM = 2.0               # mm (2 x the 1 mm resolution, as scan_geometry.py)
MATCH = 0.5
ALONG, NSLOPE = 1.0, 5   # chain within 1 width per 10 mm step; up to 5 sections (50 mm) each way
LMIN_LIST = [1, 10]      # sections; 10 = 10 cm, PROPOSED (about 5 median widths; see output)


def stack(x0, x1):
    ks = range(1, 17)
    Z = []
    for k in ks:
        e = C.scan(k)
        sub = e[x0:x1:DXS, :].copy()
        for i in range(sub.shape[0]):
            r = C.floor_run(sub[i])
            m = np.ones(sub.shape[1], bool)
            if r:
                m[r[0]:r[1] + 1] = False
            sub[i, m] = np.nan
        Z.append(sub.T)          # (y across, x along)
    return np.array(Z)


if __name__ == '__main__':
    print('=' * 78); print(__doc__)
    print(f'Floor: run below section min + {C.HF} mm, trimmed {C.TRIM} mm (PROPOSED). Sections every {DXS} mm. '
          f'SMOOTH {SMOOTH} mm, PROM {PROM} mm, MATCH {MATCH}, ALONG {ALONG}, NSLOPE {NSLOPE} (PROPOSED). '
          f'Reaches {REACHES} (PROPOSED).')
    print(L.__doc__); print(L.chain_filter.__doc__); print(A.__doc__)
    cache = {}
    for name, (x0, x1) in REACHES.items():
        Z = stack(x0, x1); cache[name] = Z
        fl = np.isfinite(Z)
        print(f'\n{name}: floor width per section median {np.median(fl.sum(1)):.0f} mm; '
              f'mean floor z per scan [mm] ' + ' '.join(f'{np.nanmean(z):.1f}' for z in Z))
        res = []
        for z in Z:
            f = np.where(np.isnan(z), np.nanmedian(z), z)
            res.append(np.nanstd(z - median_filter(f, size=(3, 1))))
        print(f'  noise proxy (std of z - 3 mm running median across, floor cells): median {np.median(res):.2f} mm')
    for LMIN in LMIN_LIST:
        print('\n' + '=' * 78)
        print(f'CHAIN FILTER >= {LMIN} sections ({LMIN*DXS} mm)')
        rows = []
        for name, Z in cache.items():
            T = L.all_threads(Z, 1.0, SMOOTH, PROM, 30)
            T = L.chain_filter(T, ALONG, LMIN)
            L.local_slopes(T, DXS, ALONG, NSLOPE)
            tr = L.link_time(T, MATCH)
            A.analyze(Z, T, tr, 30, DXS, 1.0, SMOOTH, MATCH, f'Savi NC2 scans, {name}', rows)
        np.savetxt(os.path.join(C.HERE, f'savi_scan_age_rows_L{LMIN}.csv'), np.array([r[1:] for r in rows], float),
                   delimiter=',', fmt='%.5g',
                   header='age_norm,width_mm,relief_mm,w_over_d,z_minus_meanbed_mm,S_minus_Sreach,relief_over_maxrelief,'
                          'track_id (upstream reach first, then downstream; id = index of the complete track in its reach)')
