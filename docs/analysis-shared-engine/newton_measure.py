"""DiffusionSolver's Newton cases of hash_runs.py, run on one source tree: the bed
and the number of Newton iterations (linear solves inside ``_newton_step``),
saved to compare two trees (change (3), the Newton on engine.newton).

    PYTHONPATH=<src of one tree> /home/awickert/anaconda3/bin/python \\
        docs/analysis-shared-engine/newton_measure.py run <out.npz>
    /home/awickert/anaconda3/bin/python \\
        docs/analysis-shared-engine/newton_measure.py compare <before.npz> <after.npz>
"""
import sys
import warnings

import numpy as np

CASES = ("diff capped Newton", "diff floor auto", "diff floor Newton")


def run(out):
    sys.path.insert(0, "docs/analysis-shared-engine")
    import hash_runs as H
    from fluvtree.solvers import diffusion, engine
    warnings.simplefilter("ignore")
    solves = [0]
    inside = [False]

    def counted(module):
        orig = module.spsolve

        def spsolve(*a, **k):
            solves[0] += inside[0]
            return orig(*a, **k)
        module.spsolve = spsolve

    counted(diffusion)
    counted(engine)
    step = diffusion.DiffusionSolver._newton_step

    def newton_step(*a, **k):
        inside[0] = True
        try:
            return step(*a, **k)
        finally:
            inside[0] = False
    diffusion.DiffusionSolver._newton_step = newton_step
    cases, saved = dict(H.CASES), {}
    for name in CASES:
        solves[0] = 0
        rn, _ = cases[name]({})
        saved[name] = np.concatenate([rn.get_segment_field(s, "z")
                                      for s in rn.segment_ids])
        saved[name + "|iterations"] = np.array(solves[0])
    np.savez(out, **saved)


def compare(before, after):
    a, b = np.load(before), np.load(after)
    for name in CASES:
        print("%-20s max|dz| = %.3e m   Newton iterations %d -> %d"
              % (name, np.max(np.abs(a[name] - b[name])),
                 a[name + "|iterations"], b[name + "|iterations"]))


if __name__ == "__main__":
    {"run": run, "compare": compare}[sys.argv[1]](*sys.argv[2:])
