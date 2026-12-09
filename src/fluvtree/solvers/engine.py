"""
The implicit engine that the long-profile solvers share.

What is here does not know what a field means: the time weights of BDF2, the damped
Newton iteration, the per-row backward-Euler fallback that keeps a bound under
BDF2, and the control of the step length. A solver supplies its physics -- the
residual of every row, its Jacobian, what it stores and where its bounds lie -- and
the engine solves. See docs/PLAN-shared-engine.md and
docs/DESIGN-coupled-implicit-engine.md.
"""

import numpy as np
from scipy.sparse.linalg import spsolve

#: Largest step ratio dt_n / dt_(n-1) taken by BDF2: variable-step BDF2 is zero-stable
#: for ratios up to 1 + sqrt(2) (Soderlind, Fekete and Farago, 2018, arXiv:1804.04553,
#: Sect. 4: the extraneous root r**2 / (1 + 2 r) stays <= 1; they give it as the
#: classical bound of Hairer, Norsett and Wanner, 1993, pp. 405-406). A longer step
#: is taken as backward Euler, which restarts BDF2.
MAX_BDF2_STEP_RATIO = 1.0 + np.sqrt(2.0)


def bdf2_weights(dt, dt_prev):
    """``(a, b, c)`` of ``a y^{n+1} - b y^n + c y^{n-1}`` for a step ``dt``:
    variable-step BDF2 after a step ``dt_prev``, or, where there is none
    (``None``) or ``dt`` is more than ``MAX_BDF2_STEP_RATIO`` times it, the
    first-order step ``(1, 1, 0)``, which restarts BDF2."""
    if dt_prev is None or dt / dt_prev > MAX_BDF2_STEP_RATIO:
        return 1.0, 1.0, 0.0
    w = dt / dt_prev
    return (1.0 + 2.0 * w) / (1.0 + w), 1.0 + w, w * w / (1.0 + w)


def newton(x, residual, linearize, tol, max_iter, admissible=None, measure=None,
           project=None, merit=None):
    """Damped Newton iteration on ``residual(x) = 0``.

    - ``residual(x)``: the residual ``R`` of every row;
    - ``linearize(x)``: ``(J, scale)``, the Jacobian ``dR/dx`` (sparse) and the
      factor, per row, that turns ``R`` into the measure of convergence: ``x``
      has converged when ``max|R scale| < tol``;
    - ``admissible(x)`` (optional): whether a trial state may be evaluated at all;
    - ``measure(x, R)`` (optional): the measure at the last state when the
      iteration stops short of ``tol`` (default ``max|R|``);
    - ``project(x)`` (optional): a trial state moved onto the set the solution
      lies in (a lower bound), before it is evaluated;
    - ``merit(r)`` (optional): the size of the scaled residual ``r = R scale``
      that a step must decrease (default ``max|r|``, the measure); ``np.linalg.norm``
      where the Jacobian is not exact and a Newton step need not decrease every
      row (DiffusionSolver's secant on faces with ``d ln K / d ln S <= 1``).

    Each iterate takes the full Newton step, halved (up to 30 times) until the
    merit falls below its value at the present state, with the present
    state's ``scale``. The iteration ends at convergence, after ``max_iter``
    iterates, or where no halving improves (the rounding floor). Returns ``(x,
    R, norm, iterations)``; it has converged if ``norm < tol``."""
    R = residual(x)
    iterations = 0
    for k in range(int(max_iter)):
        J, scale = linearize(x)
        norm = np.max(np.abs(R * scale))
        if norm < tol:
            return x, R, norm, iterations
        step = spsolve(J, -R)
        merit0 = norm if merit is None else merit(R * scale)
        damp, improved = 1.0, False
        for _ in range(30):                         # shorten until it improves
            x_try = x + damp * step
            if project is not None:
                x_try = project(x_try)
            if admissible is None or admissible(x_try):
                R_try = residual(x_try)
                if (np.max(np.abs(R_try * scale)) if merit is None
                        else merit(R_try * scale)) < merit0:
                    improved = True
                    break
            damp *= 0.5
        if not improved:                            # at the rounding floor
            break
        x, R = x_try, R_try
        iterations = k + 1
    norm = np.max(np.abs(R)) if measure is None else measure(x, R)
    return x, R, norm, iterations


def euler_where_below(solve, a, history, history_euler, below):
    """One step under BDF2 with its bounds kept: BDF2 is not bound-preserving (a
    row whose outflow has shut off still moves by the extrapolated history term),
    backward Euler is. ``solve(a, history)`` solves the step from its start with
    time weight ``a`` and history ``history`` per row, and returns a tuple whose
    first item is the state; ``below(x)`` flags the rows that a state leaves past
    their bound. Rows flagged are stepped as backward Euler (weight 1, history
    ``history_euler``) and the step is solved again from its start, whether or
    not the solve converged; the set only grows within a step. Returns the last
    solve's result and the rows stepped as backward Euler."""
    out = solve(a, history)
    euler = None
    while True:
        under = below(out[0])
        if euler is None:
            euler = np.zeros(under.shape, bool)
        if not (under & ~euler).any():
            return out, euler
        euler |= under
        a, history = np.where(euler, 1.0, a), np.where(euler, history_euler, history)
        out = solve(a, history)


def march(dt, sub, attempt, accept, step_control, max_halvings, growth,
          shorten=None):
    """Cover a time ``dt`` in steps, the first of length ``sub`` at most.

    ``attempt(sub)`` takes one step of length ``sub`` from the present state and
    returns ``(result, converged)``; ``accept(result, converged, sub)`` makes it
    the present state. With ``step_control``, a step that does not converge is
    retaken at half its length, up to ``max_halvings`` times, and then accepted
    as it is; each step may be ``growth`` times the one before it; the last step
    is not left shorter than ``1e-9 dt`` (it is joined to the one before);
    ``shorten(sub)`` (optional) chooses a step ahead. Without it, ``sub = dt`` is
    one step. A ``dt`` ends in two equal steps, not in a remainder, and a step
    cut short to end on ``dt`` does not set the length of the next: that is the
    length the control chose, at most twice the step before it. Returns the
    length for the next step and the number of steps taken."""
    left, steps = dt, 0
    while left > 0:
        step = min(sub, left)
        if sub < left < 2.0 * sub:                   # end on dt in two equal steps
            step = 0.5 * left
        if left - step < 1e-9 * dt:                  # do not leave a sliver
            step = left
        if shorten is not None:
            short = shorten(step)
            if short < step:                         # chosen ahead
                sub = short
            step = short
        halvings = 0
        while True:
            result, converged = attempt(step)
            if converged or not step_control or halvings >= max_halvings:
                break
            step, halvings = 0.5 * step, halvings + 1
            sub = step
        accept(result, converged, step)
        left -= step
        steps += 1
        # grows from the length chosen; after a step cut short, to at most twice it
        sub = sub * growth if step >= sub else min(sub * growth, 2.0 * step)
    return sub, steps
