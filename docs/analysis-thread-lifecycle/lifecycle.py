"""Section-by-section thread tracking through a stack of DEMs (used for Trento and Savi NC2 alike).

A THREAD AT A SECTION (the unit tracked here) is a local minimum of a cross-section, after a running
median of SMOOTH cells across, with prominence >= PROM (depth below the LOWER of its two adjacent bar
tops, as in docs/analysis-tofelde-2019/scan_geometry.py). Width = width at half relief (scipy
peak_widths, rel_height 0.5). These are the same rules as scan_geometry.py; what is new is the
linking in time and along the stream.

LINK IN TIME: a thread at section j in DEM k continues in DEM k+1 if DEM k+1 has a thread at the same
section whose thalweg lies within MATCH x (its DEM-k width); one-to-one, nearest first.

LINK ALONG THE STREAM (for the local thalweg slope only): from a thread at section j, step to the
nearest thread at j+-1 within ALONG x its width, up to NSLOPE sections each way; the slope is a least
squares fit of thalweg z on x over the chain (at least 3 sections).

Every parameter is a PROPOSAL; the caller prints them.
"""
import numpy as np
from scipy.ndimage import median_filter
from scipy.signal import find_peaks, peak_widths


def section_threads(c, dy, smooth, prom, min_valid):
    """Threads in one section c (1-D, NaN at margins). Returns list of dicts, positions in m from the first cell."""
    ok = np.isfinite(c)
    if ok.sum() < min_valid:
        return []
    idx = np.where(ok)[0]
    cs = median_filter(c[ok], size=smooth, mode='nearest')
    pk, pr = find_peaks(-cs, prominence=prom)
    if not len(pk):
        return []
    pdat = (pr['prominences'], pr['left_bases'], pr['right_bases'])
    w = peak_widths(-cs, pk, rel_height=0.5, prominence_data=pdat)[0]
    out = []
    for i, p in enumerate(pk):
        lb, rb = pr['left_bases'][i], pr['right_bases'][i]
        out.append(dict(y=idx[p] * dy, z=cs[p], relief=pr['prominences'][i], w=w[i] * dy,
                        ztop=min(cs[lb], cs[rb]), zsec=np.median(cs)))
    return out


def all_threads(Z, dy, smooth, prom, min_valid):
    """Z: (nt, ny, nx), ny across, nx along. Returns T[k][j] = list of threads."""
    return [[section_threads(Z[k][:, j], dy, smooth, prom, min_valid) for j in range(Z.shape[2])]
            for k in range(Z.shape[0])]


def local_slopes(T, dx, along, nslope):
    """Add 'S' (downstream thalweg slope, positive downhill, of the DETRENDED or raw z as given) to each thread."""
    nk, nj = len(T), len(T[0])
    for k in range(nk):
        for j in range(nj):
            for th in T[k][j]:
                xs, zs = [0.0], [th['z']]
                for step in (-1, 1):
                    cur, jj = th, j
                    for _ in range(nslope):
                        jj += step
                        if jj < 0 or jj >= nj or not T[k][jj]:
                            break
                        nb = min(T[k][jj], key=lambda t: abs(t['y'] - cur['y']))
                        if abs(nb['y'] - cur['y']) > along * cur['w']:
                            break
                        xs.append((jj - j) * dx); zs.append(nb['z']); cur = nb
                th['S'] = -np.polyfit(xs, zs, 1)[0] if len(xs) >= 3 else np.nan
                th['nS'] = len(xs)


def link_time(T, match):
    """Tracks: list of dicts with 'j' (section) and 'obs' = list of (k, thread)."""
    nk, nj = len(T), len(T[0])
    tracks = []
    for j in range(nj):
        open_ = {}   # index of thread in DEM k -> track
        for i, th in enumerate(T[0][j]):
            tr = dict(j=j, obs=[(0, th)]); tracks.append(tr); open_[i] = tr
        for k in range(nk - 1):
            A, B = T[k][j], T[k+1][j]
            pairs = sorted(((abs(b['y'] - a['y']), ia, ib) for ia, a in enumerate(A) for ib, b in enumerate(B)
                            if abs(b['y'] - a['y']) <= match * a['w']))
            usedA, usedB, nxt = set(), set(), {}
            for d, ia, ib in pairs:
                if ia in usedA or ib in usedB:
                    continue
                usedA.add(ia); usedB.add(ib)
                tr = open_[ia]; tr['obs'].append((k + 1, B[ib])); nxt[ib] = tr
            for ib, b in enumerate(B):
                if ib not in usedB:
                    tr = dict(j=j, obs=[(k + 1, b)]); tracks.append(tr); nxt[ib] = tr
            open_ = nxt
    for tr in tracks:
        tr['k0'] = tr['obs'][0][0]; tr['k1'] = tr['obs'][-1][0]; tr['n'] = len(tr['obs'])
    return tracks


def zsmooth_at(c, y, dy, smooth):
    ok = np.isfinite(c)
    if ok.sum() < 3:
        return np.nan
    idx = np.where(ok)[0]
    cs = median_filter(c[ok], size=smooth, mode='nearest')
    i = int(round(y / dy))
    m = np.argmin(np.abs(idx - i))
    return cs[m] if abs(idx[m] - i) <= 1 else np.nan


def chain_filter(T, along, lmin):
    """Keep only threads that belong to a downstream chain of at least lmin sections.
    Chain: thread at section j joins the nearest thread at j+1 whose thalweg lies within along x its width
    (each thread is used once in each direction; components found with union-find). Adds 'chain' (length in
    sections) and 'cid' (chain id) to every thread; returns the filtered T."""
    out = []
    for Tk in T:
        nodes = [(j, i) for j in range(len(Tk)) for i in range(len(Tk[j]))]
        par = {n: n for n in nodes}

        def find(a):
            while par[a] != a:
                par[a] = par[par[a]]; a = par[a]
            return a
        for j in range(len(Tk) - 1):
            A, B = Tk[j], Tk[j+1]
            pairs = sorted((abs(b['y'] - a['y']), ia, ib) for ia, a in enumerate(A) for ib, b in enumerate(B)
                           if abs(b['y'] - a['y']) <= along * a['w'])
            uA, uB = set(), set()
            for d, ia, ib in pairs:
                if ia in uA or ib in uB:
                    continue
                uA.add(ia); uB.add(ib); par[find((j, ia))] = find((j+1, ib))
        size = {}
        for n in nodes:
            r = find(n); size[r] = size.get(r, 0) + 1
        newk = []
        for j in range(len(Tk)):
            keep = []
            for i, th in enumerate(Tk[j]):
                r = find((j, i)); th['chain'] = size[r]; th['cid'] = r
                if size[r] >= lmin:
                    keep.append(th)
            newk.append(keep)
        out.append(newk)
    return out
