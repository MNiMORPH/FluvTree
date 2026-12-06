"""Read the mean channel width of run IQs,in_DQs,in off Fig. 6e of Tofelde et al. (2019).

THIS IS READ FROM A FIGURE, NOT MEASURED. The numbers are only as good as the
published raster (404 ppi page image embedded in the article PDF).

Input
    The article PDF in ~/Dropbox/references/ (read only). Page 10 holds Fig. 6
    as one raster image, 2067 x 2864 px; it is extracted with `pdfimages`.

What the plotted quantity is (paper, Sect. 2 and Fig. 6 caption)
    "Channel width was calculated as the mean number of wet pixels in each of
    1200 cross sections" in the orange box of Fig. 2b,d (upstream part of the
    flume), from overhead photos taken every 20 s, binarized wet/dry by a hue
    cutoff on blue-dyed water. So: WETTED width, averaged over 1.2 m of flume
    length; the green line is the mean, the pale green band 1 standard deviation.

Calibration (pixel coordinates in the extracted page image, found by
detecting the tick marks, see CALIB below)
    x: ticks at 100 ... 700 min at 837.5 ... 1252.1 px -> 0.6910 px/min,
       0 min at 768.4 px (= left frame, 768.5 px).
    y: ticks at 10 ... 60 cm at 2312.0 ... 2138.8 px -> 3.464 px/cm,
       0 cm at 2346.6 px (= bottom frame, 2346.5 px).
    One pixel is 1.45 min and 0.29 cm.

Line extraction (a choice of mine: a proposal)
    A pixel belongs to the dark green mean line if 95 <= R <= 135,
    150 <= G <= 185, 25 <= B <= 70 (the dominant green, (110,170,40) +- 20).
    Per pixel column, the width is the MEDIAN row of those pixels. Columns
    with no such pixel are left empty (NaN). The line is drawn several pixels
    thick and its high-frequency wiggle is drawn as vertical strokes, so a
    column median follows the middle of the stroke, not its extremes.

Output
    fig6e_width_digitized.csv: t_min, width_cm (per pixel column), and
    fig6e_width_10min.csv: 10-min bin means of the per-column values.
"""
import subprocess, os, sys, tempfile
import numpy as np
from PIL import Image

HERE = os.path.dirname(os.path.abspath(__file__))
PDF = os.path.expanduser(
    "~/Dropbox/references/Tofelde et al. - 2019 - Alluvial channel response to "
    "environmental perturbations fill-terrace formation and sediment-signal "
    "disruption.pdf")

CALIB = dict(x0_px=768.4, px_per_min=(1252.1 - 837.5) / 600.,
             y0_px=2346.6, px_per_cm=(2312.0 - 2138.8) / 50.)
FRAME = dict(x=(770, 1285), y=(2106, 2345))
RGB_LO = np.array([95, 150, 25]); RGB_HI = np.array([135, 185, 70])


def main():
    tmp = tempfile.mkdtemp()
    subprocess.run(["pdfimages", "-f", "10", "-l", "10", "-png", PDF,
                    os.path.join(tmp, "p10")], check=True)
    a = np.asarray(Image.open(os.path.join(tmp, "p10-000.png"))
                   .convert("RGB")).astype(int)
    print("DIGITIZED FROM FIGURE 6e (not measured). Definitions in docstring.")
    print("calibration:", {k: round(v, 4) for k, v in CALIB.items()})
    print("dark-green RGB box:", RGB_LO.tolist(), "to", RGB_HI.tolist())
    rows = []
    x0, x1 = FRAME["x"]; y0, y1 = FRAME["y"]
    for c in range(x0, x1):
        col = a[y0:y1, c]
        m = np.all((col >= RGB_LO) & (col <= RGB_HI), axis=1)
        t = (c - CALIB["x0_px"]) / CALIB["px_per_min"]
        if m.any():
            r = np.median(np.where(m)[0]) + y0
            w = (CALIB["y0_px"] - r) / CALIB["px_per_cm"]
        else:
            w = np.nan
        rows.append((t, w))
    d = np.array(rows)
    print("columns:", len(d), " with a green-line pixel:",
          int(np.isfinite(d[:, 1]).sum()))
    np.savetxt(os.path.join(HERE, "fig6e_width_digitized.csv"), d,
               delimiter=",", fmt="%.2f", header="t_min,width_cm  (read "
               "from Tofelde et al. 2019 Fig. 6e; wetted width, mean of "
               "1200 cross sections; see digitize_fig6e_width.py)")
    edges = np.arange(0, 730, 10)
    out = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        s = d[(d[:, 0] >= lo) & (d[:, 0] < hi), 1]
        s = s[np.isfinite(s)]
        out.append((lo + 5, s.mean() if s.size else np.nan, s.size))
    out = np.array(out)
    np.savetxt(os.path.join(HERE, "fig6e_width_10min.csv"), out,
               delimiter=",", fmt=["%.0f", "%.1f", "%d"],
               header="t_mid_min,width_cm_mean,n_columns  (10-min bins of "
               "fig6e_width_digitized.csv; read from a figure)")
    print("t_mid[min]  width[cm]  n")
    for r in out:
        print(f"{r[0]:6.0f} {r[1]:9.1f} {int(r[2]):4d}")


if __name__ == "__main__":
    main()
