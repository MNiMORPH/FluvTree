"""
A step cut short to end on ``dt`` does not shorten the steps that follow it.

The step control covers each ``dt`` in steps that grow by a factor per step; the last
is cut to land on ``dt``. Before the fix, the next ``dt`` grew from that remainder, so
a march that had once been halved never recovered: the Whitewater veneer took 25,426
steps for 2,428 of ``dt`` (75.7 s), against 2,508 (15.0 s) with the fix. What the
test reads is what the march sets: the lengths of the steps it attempts and the length
it returns for the next ``dt``.
"""

from fluvtree.solvers.engine import march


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
    assert steps == 4 and abs(taken[-1] - 0.1) < 1e-12
    assert nxt == 0.3                                  # before the fix: 0.1


def test_growth_from_the_chosen_step():
    taken, nxt, _ = _lengths(1.0, 0.3, 1.1)
    assert abs(nxt - 0.3 * 1.1 ** len(taken)) < 1e-12


def test_halving_still_sets_the_next_step():
    # a step longer than 0.2 does not converge: halved once, then grows from 0.15
    taken, nxt, _ = _lengths(1.0, 0.3, 1.0, converged=lambda step: step <= 0.2)
    assert taken[0] == 0.15 and nxt == 0.15
