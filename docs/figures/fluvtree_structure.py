"""
How FluvTree is structured: the model holds the network and the scheduler;
processes read and write fields on the network; each process runs on a solver;
the solvers that take a transport law share the physics modules.

Drawn from the code on feature/door3 (2026-12-09). Writes
docs/figures/fluvtree_structure.{pdf,png}.

    python docs/figures/fluvtree_structure.py
"""
import os
import sys

import matplotlib.pyplot as plt
import numpy as np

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
NAME, ROLE = 7.5, 6.0                                # font sizes [pt]

# columns [in]: left edge and width
COLS = {"model": (0.10, 1.45), "process": (2.10, 1.55),
        "solver": (4.05, 1.60), "physics": (6.05, 1.38)}
H, GAP, TOP = 0.56, 0.12, 4.85                       # row height, gap, top [in]


def row_y(i, n=1):
    """Bottom and top of a box over rows i .. i + n - 1, counted from the top."""
    top = TOP - i * (H + GAP)
    return top - n * H - (n - 1) * GAP, top


def box(ax, col, i, name, role, n=1, dashed=False, lw=1.4):
    x0, w = COLS[col]
    y0, y1 = row_y(i, n)
    ax.plot([x0, x0 + w, x0 + w, x0, x0], [y0, y0, y1, y1, y0], color=BLACK,
            lw=lw, ls=(0, (3, 2)) if dashed else "-", solid_joinstyle="miter")
    ym = 0.5 * (y0 + y1)
    ax.text(x0 + 0.5 * w, ym + 0.07, name, ha="center", va="bottom",
            fontsize=NAME, fontweight="bold")
    ax.text(x0 + 0.5 * w, ym - 0.04, role, ha="center", va="top",
            fontsize=ROLE, color=GRAY, linespacing=1.15)
    return x0, x0 + w, y0, y1


def arrow(ax, xy0, xy1, color=BLACK, lw=1.2, both=False):
    ax.annotate("", xy=xy1, xytext=xy0,
                arrowprops=dict(arrowstyle="<|-|>" if both else "-|>",
                                color=color, lw=lw, shrinkA=0, shrinkB=0,
                                mutation_scale=8))


def main():
    use_style(fontsize=NAME)
    fig = plt.figure(figsize=(7.5, 5.3))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 7.5)
    ax.set_ylim(0, 5.3)
    ax.axis("off")

    # column heads
    for col, text in (("model", "Model"), ("process", "Processes"),
                      ("solver", "Solvers"), ("physics", "Physics")):
        x0, w = COLS[col]
        ax.text(x0 + 0.5 * w, 5.08, text, ha="center", va="center",
                fontsize=9, fontweight="bold")

    # model: FluvTree holds the network and the scheduler
    x0, w = COLS["model"]
    yb, yt = row_y(6)[0], TOP
    ax.plot([x0, x0 + w, x0 + w, x0, x0], [yb, yb, yt, yt, yb], color=BLACK,
            lw=2.2, solid_joinstyle="miter")
    ax.text(x0 + 0.5 * w, yt - 0.17, "FluvTree", ha="center", va="center",
            fontsize=NAME + 0.5, fontweight="bold")
    inner = (x0 + 0.12, 1.21)
    COLS["inner"] = inner
    net = box(ax, "inner", 1, "RiverNetwork", "convergent graph\nand its fields", n=2)
    box(ax, "inner", 4, "Scheduler", "process order\nand the clock", n=2)

    # processes, each beside the solver it runs on
    proc = {
        "bed": box(ax, "process", 0, "GravelBed, SandBed",
                   "transport-limited long\nprofile (GRLP, SRLP),\nover rock if given", n=2),
        "ec": box(ax, "process", 2, "EvolvingChannel", "bed, banks, width,\nfloodplain"),
        "sp": box(ax, "process", 3, "StreamPower", "bedrock incision"),
        "rule": box(ax, "process", 4, "Rule", "any rate, explicit"),
        "fixed": box(ax, "process", 5, "FixedBed", "bed held as it is"),
        "grlp": box(ax, "process", 6, "GRLP", "the published grlp"),
    }
    solv = {
        "fv": box(ax, "solver", 0, "FiniteVolumeSolver",
                  "Exner in flux form;\nrock under alluvium"),
        "diff": box(ax, "solver", 1, "DiffusionSolver", "nonlinear diffusion"),
        "ecs": box(ax, "solver", 2, "EvolvingChannelSolver",
                   "extends FiniteVolumeSolver"),
        "adv": box(ax, "solver", 3, "Advection sweep", "n = 1, implicit"),
        "fe": box(ax, "solver", 4, "Forward Euler", "explicit step"),
        "ext": box(ax, "solver", 6, "grlp.Network", "external package",
                   dashed=True),
    }
    phys = [
        box(ax, "physics", 0, "GravelClosure", "gravel transport law"),
        box(ax, "physics", 1, "SandClosure", "sand transport law"),
        box(ax, "physics", 2, "Hydraulics", "backwater and\nfloodplain flow"),
        box(ax, "physics", 3, "ValleyGeometry", "valley storage"),
        box(ax, "physics", 4, "Channel width", "self-formed,\nvalley, or imposed"),
    ]

    # processes read and write the network's fields: a bus on their left
    xb = COLS["process"][0] - 0.22
    ymid = [0.5 * (p[2] + p[3]) for p in proc.values()]
    ax.plot([xb, xb], [min(ymid), max(ymid)], color=GRAY, lw=1.2)
    for y in ymid:
        arrow(ax, (xb, y), (COLS["process"][0], y), color=GRAY)
    yn = 0.5 * (net[2] + net[3])
    arrow(ax, (COLS["model"][0] + COLS["model"][1], yn), (xb, yn), color=GRAY,
          both=True)
    ax.text(0.5 * (COLS["model"][0] + COLS["model"][1] + xb), 0.5 * (min(ymid) + yn), "read and write fields",
            rotation=90, ha="center", va="center", fontsize=ROLE, color=GRAY)

    # each process to its solver
    xp, xs = proc["bed"][1], COLS["solver"][0]
    for key in ("fv", "diff"):
        y = 0.5 * (solv[key][2] + solv[key][3])
        arrow(ax, (xp, y), (xs, y))
    for p, s in (("ec", "ecs"), ("sp", "adv"), ("rule", "fe"), ("grlp", "ext")):
        y = 0.5 * (proc[p][2] + proc[p][3])
        arrow(ax, (xp, y), (xs, y))

    # solvers that take a transport law share the physics: a bus on the right
    xr = COLS["solver"][0] + COLS["solver"][1]
    xq = COLS["physics"][0] - 0.20
    ys = [0.5 * (solv[k][2] + solv[k][3]) for k in ("fv", "diff", "ecs")]
    yp = [0.5 * (p[2] + p[3]) for p in phys]
    ax.plot([xq, xq], [min(ys + yp), max(ys + yp)], color=GRAY, lw=1.2)
    for y in ys:
        ax.plot([xr, xq], [y, y], color=GRAY, lw=1.2)
    for y in yp:
        arrow(ax, (xq, y), (COLS["physics"][0], y), color=GRAY)

    if check_figure is not None:
        problems = check_figure(fig, pad_px=5)
        print("figcheck: %d problems" % len(problems))
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(HERE, "fluvtree_structure." + ext), dpi=300)


if __name__ == "__main__":
    main()
