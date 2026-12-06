"""Read the mean wetted channel width of every run off Fig. 6 of Tofelde et al. (2019).

THESE WIDTHS ARE READ FROM A FIGURE, NOT MEASURED.

Generalizes digitize_fig6e_width.py (earlier agent) to all six width panels:
  (a) Ctrl_2 (dark-gray mean line), (b) IQw, (c) DQw_IQw, (d) DQs,
  (e) IQs_DQs, (f) BLF (dark-green mean line).
Quantity (paper p. 612-613, Fig. 6 caption): WETTED width, mean wet-pixel count
over 1200 cross sections in the upstream box of Fig. 2b,d.

Calibration. Panel e's tick calibration (earlier agent, from tick marks):
0 min at x = 768.4 px, 0.6910 px/min; 0 cm at y = 2346.6 px, 3.464 px/cm.
For every panel the frame lines are detected (centers of the long dark runs);
the axis ranges are the same in all six panels (same tick labels, 0-700 min,
0-60 cm), so each panel is calibrated by scaling panel e's calibration to its
own frame. Check: panel e digitized this way must reproduce the earlier
agent's fig6e_width_10min.csv.

Line extraction (choices of mine; proposals):
  green line: 95 <= R <= 135, 150 <= G <= 185, 25 <= B <= 70 (as earlier).
  gray line (panel a only): R = G = B within 4, 110 <= R <= 135. In panel a,
  rows above 50 cm are excluded so that the label text ("Ctrl_2") is not read.
  Width per pixel column = median row of the matching pixels.

Output: fig6_widths_10min.csv (t_mid_min, one column per run; 10-min bins).
"""
import os, subprocess, tempfile
import numpy as np
from PIL import Image

HERE = os.path.dirname(os.path.abspath(__file__))
PDF = os.path.expanduser(
    "~/Dropbox/references/Tofelde et al. - 2019 - Alluvial channel response to "
    "environmental perturbations fill-terrace formation and sediment-signal "
    "disruption.pdf")
E_CAL = dict(x0=768.4, ppm=(1252.1 - 837.5) / 600., y0=2346.6, ppc=(2312.0 - 2138.8) / 50.)
# approximate boxes (x0, x1, y0, y1) holding each width panel's frame
BOX = {"Ctrl_2": (110, 660, 645, 910), "IQw": (765, 1310, 645, 910),
       "DQw_IQw": (1415, 1960, 645, 910), "DQs": (110, 660, 2095, 2355),
       "IQs_DQs": (760, 1300, 2095, 2355), "BLF": (1415, 1960, 2095, 2355)}
GREEN = (np.array([95, 150, 25]), np.array([135, 185, 70]))


def frame(a, box):
    x0, x1, y0, y1 = box
    dark = a[y0:y1, x0:x1].max(axis=2) < 80
    rows = np.where(dark.sum(axis=1) > 0.8 * (x1 - x0) * 0.9)[0]
    cols = np.where(dark.sum(axis=0) > 0.8 * (y1 - y0) * 0.85)[0]
    def ends(idx):
        idx = np.sort(idx)
        lo = idx[idx < idx.min() + 6]; hi = idx[idx > idx.max() - 6]
        return lo.mean(), hi.mean()
    T, B = ends(rows); L, R = ends(cols)
    return L + x0, R + x0, T + y0, B + y0


def main():
    tmp = tempfile.mkdtemp()
    subprocess.run(["pdfimages", "-f", "10", "-l", "10", "-png", PDF,
                    os.path.join(tmp, "p10")], check=True)
    a = np.asarray(Image.open(os.path.join(tmp, "p10-000.png")).convert("RGB")).astype(int)
    print("WIDTHS READ FROM FIGURE 6 (not measured). Definitions in docstring.")
    fr = {k: frame(a, b) for k, b in BOX.items()}
    Le, Re, Te, Be = fr["IQs_DQs"]
    print("panel e frame centers L R T B:", [round(v, 1) for v in fr["IQs_DQs"]])
    edges = np.arange(0, 730, 10)
    table = {}
    for run, (L, R, T, B) in fr.items():
        ppm = E_CAL["ppm"] * (R - L) / (Re - Le)
        x0 = L + (E_CAL["x0"] - Le) * (R - L) / (Re - Le)
        ppc = E_CAL["ppc"] * (B - T) / (Be - Te)
        y0 = B + (E_CAL["y0"] - Be) * (B - T) / (Be - Te)
        print(f"{run:8s} frame L={L:.1f} R={R:.1f} T={T:.1f} B={B:.1f}; "
              f"0 min at {x0:.1f} px, {ppm:.4f} px/min; 0 cm at {y0:.1f} px, {ppc:.4f} px/cm")
        vals = []
        for c in range(int(L) + 3, int(R) - 2):
            col = a[int(T) + 3:int(B) - 2, c]
            if run == "Ctrl_2":
                m = (np.ptp(col, axis=1) <= 4) & (col[:, 0] >= 110) & (col[:, 0] <= 135)
                rows = np.arange(int(T) + 3, int(B) - 2)
                m &= (y0 - rows) / ppc < 50.
            else:
                m = np.all((col >= GREEN[0]) & (col <= GREEN[1]), axis=1)
            t = (c - x0) / ppm
            if m.any():
                r = np.median(np.where(m)[0]) + int(T) + 3
                vals.append((t, (y0 - r) / ppc))
        d = np.array(vals)
        b = []
        for lo, hi in zip(edges[:-1], edges[1:]):
            s = d[(d[:, 0] >= lo) & (d[:, 0] < hi), 1]
            b.append(s.mean() if s.size >= 3 else np.nan)
        table[run] = np.array(b)
    tm = edges[:-1] + 5
    out = os.path.join(HERE, "fig6_widths_10min.csv")
    runs = list(table)
    with open(out, "w") as f:
        f.write("# Wetted width [cm] READ FROM Tofelde et al. (2019) Fig. 6 by digitize_fig6_widths.py; "
                "10-min bin means of per-pixel-column medians; NaN = fewer than 3 columns.\n")
        f.write("t_mid_min," + ",".join(runs) + "\n")
        for i, t in enumerate(tm):
            f.write(f"{t:.0f}," + ",".join(f"{table[r][i]:.1f}" for r in runs) + "\n")
    print("wrote", out)
    # check against the earlier agent's panel-e digitization
    old = np.loadtxt(os.path.join(HERE, "fig6e_width_10min.csv"), delimiter=",")
    n = min(len(old), len(tm))
    diff = np.abs(old[:n, 1] - table["IQs_DQs"][:n])
    print(f"CHECK panel e vs fig6e_width_10min.csv: max |diff| = {np.nanmax(diff):.2f} cm, "
          f"mean |diff| = {np.nanmean(diff):.3f} cm over {np.isfinite(diff).sum()} bins")
    # check against the paper's text (p. 614-619)
    def win(run, lo, hi):
        s = table[run][(tm > lo) & (tm < hi)]
        return np.nanmean(s)
    print("CHECK against paper text (approximate values in the text):")
    print(f"  IQw: 'narrowing from ~35 to ~15 cm': 220-240 {win('IQw',220,240):.1f}, 250-270 {win('IQw',250,270):.1f}")
    print(f"  DQw_IQw: 'widen from about 25 to about 45 cm': 220-240 {win('DQw_IQw',220,240):.1f}, 460-480 {win('DQw_IQw',460,480):.1f}")
    print(f"  Ctrl_2: 'varied slowly between ca. 20 and 35 cm' (after 240): min {np.nanmin(table['Ctrl_2'][tm>240]):.1f}, max {np.nanmax(table['Ctrl_2'][tm>240]):.1f}")


if __name__ == "__main__":
    main()
