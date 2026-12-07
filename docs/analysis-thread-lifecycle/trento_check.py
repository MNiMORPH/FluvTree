"""Can threads be identified and followed in the Trento DEM series (Pandrin and Bertoldi, Zenodo 8014454)?

Run:  /home/awickert/anaconda3/bin/python -I trento_check.py > trento_check.out

Input: data/trento/DEMs/DEMs/Q=*/survey_[0-9].txt (GRASS-style ASCII grids, detrended, values in mm).
Every chosen threshold is marked PROPOSED and printed above the result that uses it.
"""
import glob, os, sys
import numpy as np
from scipy.ndimage import median_filter
from scipy.signal import find_peaks, peak_widths

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, 'data', 'trento', 'DEMs', 'DEMs')
DT = {'0.7': 47, '1.0': 25, '1.5': 19, '2.0': 15}   # min between DEMs, from TOC.ods
DX, DY = 50.0, 5.0   # mm; TOC.ods (0.05 m streamwise, 0.005 m crosswise) and the survey_9 headers (13900/278, 740/148)
SMOOTH = 3           # cells across (15 mm) running median before picking threads, PROPOSED
MATCH = 0.5          # a thread in DEM k+1 'matches' one in DEM k at the same section if its thalweg lies within
                     # MATCH x (width at half relief of the DEM-k thread), PROPOSED


def load(p):
    hdr = {}
    with open(p) as f:
        lines = f.read().splitlines()
    k = 0
    while ':' in lines[k]:
        a, b = lines[k].split(':', 1); hdr[a.strip()] = float(b); k += 1
    z = np.array([[float(v) for v in ln.split()] for ln in lines[k:] if ln.strip()])
    z[z == hdr['null']] = np.nan
    return hdr, z


def main():
    print('=' * 78)
    print('INPUT:', ROOT)
    print(f'Grid spacing taken as {DX:.0f} mm streamwise (columns) x {DY:.0f} mm across (rows): TOC.ods and the '
          'survey_9 headers. NOTE: survey_0..8 headers give extents (east-west 2790 or 2784 over 278-279 cols = 10 mm; '
          'north-south 710 or 730 over 144-148 rows = 4.93 mm) that disagree with the TOC; the TOC is used.')
    print('Values: mm, detrended (initial slope removed), quantized to 0.1 mm.')
    for q in ['0.7', '1.0', '1.5', '2.0']:
        shapes = set(); hs = set()
        for i in range(10):
            h, z = load(f'{ROOT}/Q={q}/survey_{i}.txt'); shapes.add(z.shape); hs.add((h['rows'], h['cols']))
        print(f'  Q = {q} L/s: shapes {sorted(shapes)}, header rows/cols {sorted(hs)}, interval {DT[q]} min, '
              f'span {9*DT[q]} min')

    print('\n' + '=' * 78)
    print('NOISE PROXY: std of (z - running median over 3 cells across) on valid cells; includes grain roughness (d50 1 mm) '
          'and real small forms, so it is an UPPER bound on instrument noise. Also the same along x (3 cells = 15 cm).')
    res = {}
    for q in ['0.7', '1.0', '1.5', '2.0']:
        Z = [load(f'{ROOT}/Q={q}/survey_{i}.txt')[1] for i in range(10)]
        ny = min(z.shape[0] for z in Z); nx = min(z.shape[1] for z in Z)
        Z = np.array([z[:ny, :nx] for z in Z])
        res[q] = Z
        sy, sx = [], []
        for z in Z:
            f = np.where(np.isnan(z), np.nanmedian(z), z)
            ry = z - median_filter(f, size=(3, 1)); rx = z - median_filter(f, size=(1, 3))
            sy.append(np.nanstd(ry)); sx.append(np.nanstd(rx))
        print(f'  Q = {q}: across {np.median(sy):.2f} mm, along {np.median(sx):.2f} mm (median over 10 DEMs)')

    print('\n' + '=' * 78)
    print('DEM-TO-DEM CHANGE between consecutive DEMs (same grid indices): Pearson r of z, median |dz|, '
          'fraction of cells with |dz| > 5 mm; and r at lag 2 and lag 9.')
    for q, Z in res.items():
        r1, md, f5 = [], [], []
        for k in range(9):
            a, b = Z[k], Z[k+1]; ok = np.isfinite(a) & np.isfinite(b)
            r1.append(np.corrcoef(a[ok], b[ok])[0, 1]); d = np.abs(b - a)[ok]; md.append(np.median(d)); f5.append(np.mean(d > 5))
        def rl(L):
            v = []
            for k in range(10 - L):
                a, b = Z[k], Z[k+L]; ok = np.isfinite(a) & np.isfinite(b); v.append(np.corrcoef(a[ok], b[ok])[0, 1])
            return np.mean(v)
        print(f'  Q = {q} (dt {DT[q]} min): r lag1 median {np.median(r1):.2f} (range {min(r1):.2f}-{max(r1):.2f}); '
              f'median |dz| {np.median(md):.1f} mm; frac |dz|>5 mm {np.median(f5):.2f}; r lag2 {rl(2):.2f}; r lag9 {rl(9):.2f}')

    print('\n' + '=' * 78)
    for PROM in [3.0, 5.0]:
        print(f'THREADS: local minima of each section (every column, {DX:.0f} mm apart), running median {SMOOTH} cells '
              f'({SMOOTH*DY:.0f} mm) across, prominence >= {PROM:.0f} mm (PROPOSED). Width at half relief.')
        print('CHANCE rate: the same test against the next DEM at a section 40 columns (2 m) downstream (wrapping).')
        print(f'MATCH: a DEM-k thread is matched if DEM k+1 has a thread at the same section within {MATCH} x its half-relief '
              'width (PROPOSED).')
        for q, Z in res.items():
            n, rel, wid, mt, tot = [], [], [], 0, 0
            th = []
            for z in Z:
                T = []
                for j in range(z.shape[1]):
                    c = z[:, j]; ok = np.isfinite(c)
                    if ok.sum() < 60:
                        T.append([]); continue
                    cs = median_filter(c[ok], size=SMOOTH, mode='nearest')
                    pk, pr = find_peaks(-cs, prominence=PROM)
                    w = peak_widths(-cs, pk, rel_height=0.5, prominence_data=(pr['prominences'], pr['left_bases'], pr['right_bases']))[0] if len(pk) else []
                    T.append([(p * DY, pr['prominences'][i], w[i] * DY) for i, p in enumerate(pk)])
                    n.append(len(pk)); rel += list(pr['prominences']); wid += list(np.array(w) * DY)
                th.append(T)
            nul, ntot, m9, t9 = 0, 0, 0, 0
            for k in range(9):
                nj = len(th[k])
                for j in range(nj):
                    for (yk, rk, wk) in th[k][j]:
                        tot += 1
                        if any(abs(y2 - yk) <= MATCH * wk for (y2, _, _) in th[k+1][j]):
                            mt += 1
                        ntot += 1
                        if any(abs(y2 - yk) <= MATCH * wk for (y2, _, _) in th[k+1][(j + 40) % nj]):
                            nul += 1
            for j in range(len(th[0])):
                for (yk, rk, wk) in th[0][j]:
                    t9 += 1
                    if any(abs(y2 - yk) <= MATCH * wk for (y2, _, _) in th[9][j]):
                        m9 += 1
            print(f'  Q = {q}: threads per section median {np.median(n):.0f} (IQR {np.percentile(n,25):.0f}-{np.percentile(n,75):.0f}); '
                  f'relief median {np.median(rel):.1f} mm (IQR {np.percentile(rel,25):.1f}-{np.percentile(rel,75):.1f}); '
                  f'width at half relief median {np.median(wid):.0f} mm (IQR {np.percentile(wid,25):.0f}-{np.percentile(wid,75):.0f}); '
                  f'matched in next DEM {mt}/{tot} = {mt/tot:.2f}; chance (next DEM, section 2 m away) {nul/ntot:.2f}; '
                  f'DEM 0 to DEM 9 {m9/t9:.2f}')


if __name__ == '__main__':
    main()
