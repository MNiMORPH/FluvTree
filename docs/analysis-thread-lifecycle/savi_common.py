"""Shared readers and definitions for Savi et al. 2020 run NC2 (Zenodo 7080126 netCDF repackage).

Scans: T_NC2_scans.nc, eta(time 17, x 3400, y 1700); x, y labeled mm at 1 mm spacing; eta labeled
'millimeter' but its values are 0.23 to 0.47, i.e. METERS (treated as m here, converted to mm).
Frames: T_NC2_images.nc, red/green/blue(time 489, x 852, y 480), 0-1 floats; x, y labeled mm at 3.77 mm
(the repackager's assumption that the frame and scan extents coincide, which the record says they do not).
"""
import os
import numpy as np
import netCDF4 as nc
from scipy.ndimage import median_filter, uniform_filter

HERE = os.path.dirname(os.path.abspath(__file__))
SCANS = os.path.join(HERE, 'data', 'savi', 'T_NC2_scans.nc')
IMGS = os.path.join(HERE, 'data', 'savi', 'T_NC2_images.nc')
PIX = 3.77   # mm per frame pixel as labeled in the file

HF = 20.0    # mm, PROPOSED: valley floor = connected run around the section minimum below min + HF ...
TRIM = 10    # cells (mm), PROPOSED: ... less TRIM mm at each end (wall foot)
SAT_SMOOTH = 3   # px, PROPOSED: median filter of the frame index
WET_DROP = 0.12  # PROPOSED: wet if (R - B)/I is below the frame's 75th percentile by more than this


def scan_times():
    with nc.Dataset(SCANS) as d:
        return np.array(d['time'][:], float)


def scan(k):
    """eta of scan k in mm, array (x, y)."""
    with nc.Dataset(SCANS) as d:
        return np.ma.filled(d['eta'][k], np.nan).astype(float) * 1000.0


def frame_index(k):
    """(R - B) / mean(R, G, B), median-filtered; array (x, y) in frame pixels. Low = water (dyed, blue)."""
    with nc.Dataset(IMGS) as d:
        r = np.ma.filled(d['red'][k], 0).astype(float)
        g = np.ma.filled(d['green'][k], 0).astype(float)
        b = np.ma.filled(d['blue'][k], 0).astype(float)
    I = (r + g + b) / 3
    s = (r - b) / np.maximum(I, 1e-3)
    return median_filter(s, size=SAT_SMOOTH)


def wet_mask(s):
    return s < np.percentile(s, 75) - WET_DROP


def floor_run(c):
    """Indices (lo, hi) inclusive of the valley floor in one section c (mm), or None."""
    ok = np.isfinite(c)
    if ok.sum() < 50:
        return None
    cs = median_filter(np.where(ok, c, np.nanmax(c)), size=5, mode='nearest')
    k0 = int(np.argmin(cs)); lim = cs[k0] + HF
    lo = k0
    while lo > 0 and cs[lo - 1] < lim:
        lo -= 1
    hi = k0
    while hi < len(cs) - 1 and cs[hi + 1] < lim:
        hi += 1
    lo += TRIM; hi -= TRIM
    return (lo, hi) if hi - lo > 20 else None


def floor_mask(eta):
    m = np.zeros(eta.shape, bool)
    for i in range(eta.shape[0]):
        r = floor_run(eta[i])
        if r:
            m[i, r[0]:r[1] + 1] = True
    return m
