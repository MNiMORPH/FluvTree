"""
Do roots of the rows with the exchange cost (both terms) exist where measure.py's solves fail, and are
they clean? Homotopy in the strength lam of the exchange's terms (a wrapper of _exchange_two; nothing in
src): from the root without the cost (the solver's start), lam from 0 to 1, each solve from the last,
the step in lam halved on a failure (at most 40 solves). Same cases and modes as measure.py; columns as
there.
Run from this folder: PYTHONPATH=../../src:../analysis-two-flow:../analysis-creek-backflow python homotopy.py
"""
import sys, warnings
import numpy as np
warnings.simplefilter("ignore")
import measure as M
from fluvtree.solvers.evolving_channel import _Fwd


def run(case, rise, fit, split, depth):
    s = M.make(case, rise, split, depth, True)
    s._exchange_terms = ("head", "route")
    level_given = float(s.water_level)
    orig = s._exchange_two
    lam = [0.0]
    s._exchange_two = lambda *a: tuple(_Fwd(lam[0] * T.v, lam[0] * T.d) for T in orig(*a))
    done, step, solves = 0.0, 0.05, 0
    state = None
    while solves < 40:
        trial = 0.0 if state is None else min(1.0, done + step)
        lam[0] = trial
        if state is not None:
            s.h, s._sig = state[0].copy(), state[1].copy()
        solves += 1
        try:
            o = s.solve_flow(stability_floor=None, friction_fit=fit, store=False)
        except RuntimeError:
            if state is None:
                return "FAILED at lam 0"
            step *= 0.5
            continue
        state = (o["h"].copy(), s._sig_trial.copy())
        done = trial
        if done >= 1.0:
            return "lam 1 in %2d solves | %s" % (solves, M.report(s, o, case, level_given))
        step *= 1.5
    return "FAILED (stopped at lam %.4f)" % done


if __name__ == "__main__":
    print(__doc__)
    for case, rises in (("level", (0.5, 0.75, 1.0)), ("energy", (0.5, 0.75, 1.0)),
                        ("alone", (0.25, 0.5, 0.75, 1.0))):
        for rise in rises:
            print("\n=== %s, base level +%.2f m" % (case, rise), flush=True)
            for tag, fit, split, depth in M.MODES:
                print("    new %-24s %s" % (tag, run(case, rise, fit, split, depth)), flush=True)
