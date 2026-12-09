"""
A step cut short to end on ``dt`` does not shorten the steps that follow it.

The step control covers each ``dt`` in steps that grow by a factor per step. Before
the fix, the last step was cut to land on ``dt`` and the next ``dt`` grew from that
remainder, so a march that had once been halved never recovered: the Whitewater
veneer took 25,426 steps for 2,428 of ``dt`` (75.7 s), against 2,508 (15.0 s) with
the fix. Now a ``dt`` ends in two equal steps, and the next ``dt`` starts from the
length the control chose, at most twice the last step (variable-step BDF2 is stable
to a ratio of 1 + sqrt(2)). What the test reads is what the march sets: the lengths
of the steps it attempts and the length it returns for the next ``dt``.
"""

import numpy as np

from fluvtree.solvers.engine import MAX_BDF2_STEP_RATIO, march


def _lengths(dt, sub, growth, converged=lambda step: True):
    taken = []

    def attempt(step):
        return None, converged(step)

    def accept(result, ok, step):
        taken.append(step)

    nxt, steps = march(dt, sub, attempt, accept, True, 12, growth)
    return taken, nxt, steps


def test_remainder_does_not_set_the_next_step():
    taken, nxt, steps = _lengths(1.0, 0.3, 1.0)
    assert steps == 4 and np.allclose(taken, [0.3, 0.3, 0.2, 0.2])
    assert nxt == 0.3                                  # before the fix: 0.1


def test_growth_within_and_across_dt():
    for sub in np.linspace(0.01, 0.9, 90):
        taken, nxt, _ = _lengths(1.0, sub, 1.1)
        r = np.array(taken[1:]) / np.array(taken[:-1])
        assert abs(sum(taken) - 1.0) < 1e-12
        assert r.max() <= 1.1 * (1 + 1e-12)            # within dt
        assert nxt / taken[-1] <= 2.0 * (1 + 1e-12) < MAX_BDF2_STEP_RATIO


def test_halving_still_sets_the_next_step():
    # a step longer than 0.2 does not converge: halved once, then 0.15 onward
    taken, nxt, _ = _lengths(1.0, 0.3, 1.0, converged=lambda step: step <= 0.2)
    assert taken[0] == 0.15 and nxt == 0.15
