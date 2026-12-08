"""Register the NC2 overhead frames to the scans (axis-aligned scale and shift in x and y).

Run:  /home/awickert/anaconda3/bin/python -I savi_register.py > savi_register.out

Model: scan_mm = a * frame_mm + b, separately in x and y (frame_mm = pixel * 3.77 as labeled).
Score: intersection over union of the frame's wet mask (savi_common.wet_mask) and the scan's valley-floor
mask (savi_common.floor_mask), on a 10 mm grid over the whole scan. Frame used for scan k: frame 30 k - 2
(two frame steps before the scan, so that water is still running; scans were taken with the flow stopped).
Coarse grid search, then a finer one around the best. Pairs: scans 4, 8, 12, 16.
"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import savi_common as C

G = 10
print(__doc__)
print(f'Wet: (R-B)/I median {C.SAT_SMOOTH} px below its 75th percentile by > {C.WET_DROP} (PROPOSED). '
      f'Floor: connected run around the section minimum below min + {C.HF} mm, trimmed {C.TRIM} mm at each end (PROPOSED).')


def best(F, W, axs, bxs, ays, bys):
    xs = np.arange(0, 3400, G); ys = np.arange(0, 1700, G)
    Fd = F[::G, ::G]
    out = (-1, None)
    for ax in axs:
        for bx in bxs:
            ix = np.round((xs - bx) / ax / C.PIX).astype(int); okx = (ix >= 0) & (ix < W.shape[0])
            for ay in ays:
                for by in bys:
                    iy = np.round((ys - by) / ay / C.PIX).astype(int); oky = (iy >= 0) & (iy < W.shape[1])
                    Wm = np.zeros_like(Fd)
                    Wm[np.ix_(okx, oky)] = W[np.ix_(ix[okx], iy[oky])]
                    iou = (Wm & Fd).sum() / max((Wm | Fd).sum(), 1)
                    if iou > out[0]:
                        out = (iou, (ax, bx, ay, by))
    return out


res = []
for k in [4, 8, 12, 16]:
    F = C.floor_mask(C.scan(k)); W = C.wet_mask(C.frame_index(30 * k - 2))
    iou, p = best(F, W, np.arange(1.00, 1.31, 0.02), np.arange(-200, 201, 20), np.arange(1.00, 1.31, 0.02),
                  np.arange(-250, 251, 20))
    iou, p = best(F, W, np.arange(p[0] - 0.02, p[0] + 0.021, 0.005), np.arange(p[1] - 20, p[1] + 21, 5),
                  np.arange(p[2] - 0.02, p[2] + 0.021, 0.005), np.arange(p[3] - 20, p[3] + 21, 5))
    iou0, _ = best(F, W, [1.0], [0.0], [1.0], [0.0])
    print(f'scan {k} / frame {30*k-2}: IoU {iou:.3f} (as labeled, a=1 b=0: {iou0:.3f}); a_x {p[0]:.3f} b_x {p[1]:.0f} mm '
          f'a_y {p[2]:.3f} b_y {p[3]:.0f} mm; floor cells {F.sum()}, wet px {W.sum()}')
    res.append(p)
P = np.median(np.array(res), axis=0)
print('ADOPTED (median of the four): a_x %.3f b_x %.0f a_y %.3f b_y %.0f' % tuple(P))
np.savetxt('savi_register.txt', P[None], fmt='%.4f', header='a_x b_x a_y b_y : scan_mm = a * frame_mm + b')
