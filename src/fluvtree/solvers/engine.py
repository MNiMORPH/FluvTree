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

#: Largest step ratio dt_n / dt_(n-1) taken by BDF2: variable-step BDF2 is zero-stable
#: for ratios up to 1 + sqrt(2) (Soderlind, Fekete and Farago, 2018, arXiv:1804.04553,
#: Sect. 4: the extraneous root r**2 / (1 + 2 r) stays <= 1; they give it as the
#: classical bound of Hairer, Norsett and Wanner, 1993, pp. 405-406). A longer step
#: is taken as backward Euler, which restarts BDF2.
MAX_BDF2_STEP_RATIO = 1.0 + np.sqrt(2.0)


def bdf2_weights(dt, dt_prev):
    """``(a, b, c)`` of ``a y^{n+1} - b y^n + c y^{n-1}`` for a step ``dt``:
    variable-step BDF2 after a step ``dt_prev``, or, where there is none
    (``None``), the self-starting first-order step ``(1, 1, 0)``."""
    if dt_prev is None:
        return 1.0, 1.0, 0.0
    w = dt / dt_prev
    return (1.0 + 2.0 * w) / (1.0 + w), 1.0 + w, w * w / (1.0 + w)
