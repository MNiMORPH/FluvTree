"""
A simplified schematic of FluvTree: the core (the variables on the river
network and the one implicit solve that advances them) and the four process
modules that supply its terms: GRLP and SRLP for the alluvium, no erosion and
stream power for the rock beneath it.

Drawn from the code on feature/door3 (2026-12-09): FiniteVolumeSolver with rock
under alluvium (the cover g = 1 - exp(-h/H) on the alluvial flux; the rock cut
by stream power where exposed, K = 0 for no erosion). Writes
docs/figures/fluvtree_core.{pdf,png}.

    python docs/figures/fluvtree_core.py
"""
import os
import sys

import matplotlib.pyplot as plt

sys.path.insert(0, os.path.expanduser("~/.claude/skills/wickert-figures/scripts"))
try:
    from figstyle import use_style
    from figcheck import check_figure
except ImportError:                                  # the skill is absent
    check_figure = None

    def use_style(fontsize=8):
        plt.rcParams.update({"font.size": fontsize, "pdf.fonttype": 42})

HERE = os.path.dirname(os.path.abspath(__file__))
BLACK, GRAY = "0", "0.5"
W, H = 6.5, 4.6                                      # figure [in]


def rect(ax, x0, y0, w, h, lw=1.4, color=BLACK):
    ax.plot([x0, x0 + w, x0 + w, x0, x0], [y0, y0, y0 + h, y0 + h, y0],
            color=color, lw=lw, solid_joinstyle="miter")


def module(ax, x0, y0, name, role, law, w=1.85, h=0.95):
    rect(ax, x0, y0, w, h)
    xm = x0 + 0.5 * w
    ax.text(xm, y0 + h - 0.17, name, ha="center", va="center", fontsize=9,
            fontweight="bold")
    ax.text(xm, y0 + h - 0.38, role, ha="center", va="center", fontsize=6.5,
            color=GRAY)
    ax.text(xm, y0 + 0.24, law, ha="center", va="center", fontsize=8)
    return x0, y0, w, h


def arrow(ax, xy0, xy1):
    ax.annotate("", xy=xy1, xytext=xy0,
                arrowprops=dict(arrowstyle="-|>", color=GRAY, lw=1.6,
                                shrinkA=0, shrinkB=0, mutation_scale=10))


def main():
    use_style(fontsize=8)
    fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, W)
    ax.set_ylim(0, H)
    ax.axis("off")

    # the core: the variables on the network and the one implicit solve
    cx0, cy0, cw, ch = 2.15, 1.30, 2.20, 2.00
    rect(ax, cx0, cy0, cw, ch, lw=2.6)
    ax.text(cx0 + 0.5 * cw, cy0 + ch - 0.22, "FluvTree core", ha="center",
            va="center", fontsize=10, fontweight="bold")
    iw = cw - 0.30
    rect(ax, cx0 + 0.15, cy0 + 0.98, iw, 0.62, color=GRAY)
    ax.text(cx0 + 0.5 * cw, cy0 + 1.43, "Variables on the network", ha="center",
            va="center", fontsize=7.5, fontweight="bold")
    ax.text(cx0 + 0.5 * cw, cy0 + 1.17,
            r"$z$, $z_r$, $h = z - z_r$, $Q$, $B$, $b$", ha="center",
            va="center", fontsize=7.5)
    rect(ax, cx0 + 0.15, cy0 + 0.15, iw, 0.62, color=GRAY)
    ax.text(cx0 + 0.5 * cw, cy0 + 0.60, "One implicit solve", ha="center",
            va="center", fontsize=7.5, fontweight="bold")
    ax.text(cx0 + 0.5 * cw, cy0 + 0.34, "Newton's method, BDF2", ha="center",
            va="center", fontsize=7.5)

    # the alluvium above, the rock below
    top, bot = 3.55, 0.10
    mods = {
        "grlp": module(ax, 0.15, top, "GRLP", "gravel alluvium",
                       r"$Q_s \propto g\,Q\,S^{7/6}$"),
        "srlp": module(ax, W - 0.15 - 1.85, top, "SRLP", "sand alluvium",
                       r"$Q_s \propto g\,Q\,S^{5/6}$"),
        "none": module(ax, 0.15, bot, "No erosion", "fixed bedrock",
                       r"$\partial z_r / \partial t = 0$"),
        "sp": module(ax, W - 0.15 - 1.85, bot, "Stream power", "erodible bedrock",
                     r"$\partial z_r / \partial t = -K A^m S\,e^{-h/H}$"),
    }
    # each module feeds terms to the one solve
    for key, (x0, y0, w, h) in mods.items():
        left = x0 < cx0
        xs = x0 + w if left else x0
        ys = y0 if y0 > cy0 else y0 + h
        xe = cx0 + (0.0 if left else cw)
        ye = cy0 + ch - 0.30 if y0 > cy0 else cy0 + 0.30
        arrow(ax, (xs, ys), (xe, ye))

    # the cover of alluvium over the rock, which joins the two
    ax.text(0.5 * W, top + 0.62, r"cover  $g = 1 - e^{-h/H}$", ha="center",
            va="center", fontsize=8, color=GRAY)

    if check_figure is not None:
        problems = check_figure(fig, pad_px=5)
        print("figcheck: %d problems" % len(problems))
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(HERE, "fluvtree_core." + ext), dpi=300)


if __name__ == "__main__":
    main()
