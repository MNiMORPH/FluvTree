"""Schematic of a cell (channel, floodplain, seed) and the head cell's first six
years after the supply doubles (head_collapse_output.txt). Writes schematic.png."""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
C1, C2, C3, INK, MUTED, SURF, WATER = "#2a78d6", "#eb6834", "#1baf7a", "#1a1a19", "#6b6a63", "#fcfcfb", "#cfe1f7"
rows = []
for l in open("head_collapse_output.txt"):
    p = l.split()
    if len(p) == 12:
        try: rows.append([float(x) for x in p])
        except ValueError: pass
d = np.array(rows)
fig = plt.figure(figsize=(12, 8.2), facecolor=SURF)
ax = fig.add_axes([0.04, 0.50, 0.92, 0.46]); ax.set_facecolor(SURF); ax.axis("off")
ax.set_xlim(0, 100); ax.set_ylim(-1.2, 5.2)
B0, B1, c0, c1, zf, zt, ws = 4, 96, 40, 60, 2.6, 0.9, 3.25
# ground
ax.fill([B0, c0, c0, c1, c1, B1, B1, B0], [zf, zf, zt, zt, zf, zf, -1, -1], color="#e9e4d8", ec=INK, lw=1.2)
# floodplain relief
xs = np.linspace(B0, c0, 60); ax.plot(xs, zf + 0.16 * np.sin(xs * 1.9) * np.cos(xs * 0.7), color=MUTED, lw=1)
xs = np.linspace(c1, B1, 60); ax.plot(xs, zf + 0.16 * np.sin(xs * 1.9) * np.cos(xs * 0.7), color=MUTED, lw=1)
# water
ax.fill([B0, B1, B1, c1, c1, c0, c0, B0], [ws, ws, zf, zf, zt, zt, zf, zf], color=WATER, ec="none", zorder=0)
ax.plot([B0, B1], [ws, ws], color=C1, lw=1.5)
# seed
ax.plot([47, 47, 53, 53], [zf, zf - 0.5, zf - 0.5, zf], color=C3, lw=1.5, ls="--")
ax.annotate("seed: the smallest channel a cell keeps\n(depth = floodplain roughness height, width 20x)", (50, zf - 0.5), (50, -0.75), ha="center", fontsize=9, color=C3, arrowprops=dict(arrowstyle="-", color=C3, lw=0.8))
def dim(x0, x1, y, txt, col=INK, va="bottom"):
    ax.annotate("", (x0, y), (x1, y), arrowprops=dict(arrowstyle="<->", color=col, lw=1))
    ax.text((x0 + x1) / 2, y + (0.08 if va == "bottom" else -0.08), txt, ha="center", va=va, fontsize=10, color=col)
dim(c0, c1, 0.45, "channel width $b$  (a state: widening $-$ narrowing)", va="top")
dim(B0, B1, 4.35, "valley width $B$ (given)")
ax.annotate("", (58.5, zt), (58.5, zf), arrowprops=dict(arrowstyle="<->", color=INK, lw=1)); ax.text(58, 1.25, "bank\nheight $H$", fontsize=10, va="center", ha="right", color=INK)
ax.annotate("", (41.5, zt), (41.5, ws), arrowprops=dict(arrowstyle="<->", color=C1, lw=1)); ax.text(42, 1.25, "flow\ndepth $h$", fontsize=10, va="center", ha="left", color=C1)
ax.text(50, zt - 0.28, "channel bed $z_t$", ha="center", fontsize=10, color=INK)
ax.text(20, zf - 0.4, "floodplain $z_f$ (optionally with relief)", ha="center", fontsize=10, color=INK)
ax.text(80, zf - 0.4, "floodplain", ha="center", fontsize=10, color=INK)
# bank processes
ax.annotate("WIDENING: bank retreats\nonly if bank stress > threshold\n(zero below it)", (c1, 1.75), (66, 0.75), fontsize=9, color=C2, ha="left", va="center", arrowprops=dict(arrowstyle="->", color=C2, lw=1.2))
ax.annotate("NARROWING: bed load builds the bank,\nrate ~ (load mid-channel - load at bank) / bank height\n(never zero while the channel moves gravel)", (c0, 1.75), (34, 0.75), fontsize=9, color=C2, ha="right", va="center", arrowprops=dict(arrowstyle="->", color=C2, lw=1.2))
ax.text(50, 4.95, "One cell of the model: a rectangular channel in a valley floor, with two stores of bed material (channel bed, floodplain)", ha="center", fontsize=11, color=INK)
ax.text(18, 3.55, "water over the floodplain takes\nflow, and stress, from the channel", fontsize=9, color=C1, ha="center")
# timeline
a1 = fig.add_axes([0.07, 0.07, 0.40, 0.34]); a2 = fig.add_axes([0.56, 0.07, 0.40, 0.34])
for a in (a1, a2):
    a.set_facecolor(SURF); a.grid(True, color="#e6e5e0", lw=0.6)
    for sp in ("top", "right"): a.spines[sp].set_visible(False)
    a.set_xlabel("Years after the supply doubles", fontsize=10); a.tick_params(labelsize=9)
a1.plot(d[:, 0], d[:, 3], color=C1, lw=2); a1.set_ylabel("Head channel width $b$ [m]", fontsize=10)
a1.set_title("The head channel closes", loc="left", fontsize=10, color=INK)
a1.annotate("fills to the seed's depth\nin 0.05 yr (18 days)", (0.05, 90.2), (1.6, 86), fontsize=9, color=INK, arrowprops=dict(arrowstyle="->", color=MUTED))
a1.annotate("widening is off (bank below threshold);\nnarrowing runs away: 11 to 230 m/yr", (1.25, 42.2), (2.0, 46), fontsize=9, color=INK, arrowprops=dict(arrowstyle="->", color=MUTED))
a1.annotate("at the seed's width (4.1 m) from 1.5 yr;\n97 % of the water over the floodplain", (3.0, 4.1), (2.0, 18), fontsize=9, color=INK, arrowprops=dict(arrowstyle="->", color=MUTED))
a2.semilogy(d[:, 0], np.maximum(d[:, 9], 1e-1), color=C2, lw=2, label="widening")
a2.semilogy(d[:, 0], d[:, 10], color=C3, lw=2, label="narrowing")
a2.set_ylabel("Rate [m of width per year]", fontsize=10); a2.legend(frameon=False, fontsize=9, loc="lower right")
a2.set_title("The two rates that set the width", loc="left", fontsize=10, color=INK)
a2.annotate("at the start they balance\nat 166 m/yr each", (0.0, 166), (0.6, 2.0), fontsize=9, color=INK, arrowprops=dict(arrowstyle="->", color=MUTED))
a2.annotate("widening = 0\n(drawn at 0.1)", (0.6, 0.1), (1.9, 0.35), fontsize=9, color=INK, arrowprops=dict(arrowstyle="->", color=MUTED))
a2.annotate("both above 1,000 m/yr,\nnarrowing ahead: the channel\nstays at its least width", (5.5, 1450), (2.6, 12), fontsize=9, color=INK, arrowprops=dict(arrowstyle="->", color=MUTED))
fig.savefig("schematic.png", dpi=140)
print("written: schematic.png (%d rows of head_collapse_output.txt)" % d.shape[0])
