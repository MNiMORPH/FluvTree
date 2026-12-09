"""
restart_history(): a jump in a forcing, marked by the caller, is a new start.

A forcing changed between steps keeps the BDF2 history (it is taken as smooth). Where
it jumps, the caller drops the history: the next step is the self-starting
first-order step. What each test reads is what that sets:
- the bed after a step: with the history dropped, it is the bed a solver with no
  history takes from the same state, to the bit;
- the error at the end of a run whose source switches on halfway, against a run
  with a step 16 times shorter: marking the jump makes it much smaller.
"""

import numpy as np

from fluvtree.processes import build_network
from fluvtree.solvers import FiniteVolumeSolver
from fluvtree.closures.sand import SandClosure

SAND = SandClosure(D=0.5e-3, n=0.035, tau_crit_bank=6.0)
YR = 3.15e7
T = 100 * YR                      # about two of the reach's diffusive times
X = 500.0 * np.arange(40)


def _reach(z_bl=0.0):
    """40 nodes, dx 500 m, slope 1.5e-4, in equilibrium with its head supply
    (and with base level at 0 m)."""
    return build_network([[]], [[]], x=[X.copy()], z=[1.5e-4 * (2e4 - X)],
                         Q=[np.full(X.size, 300.0)], B=[np.full(X.size, 1500.0)],
                         x_bl=2e4, z_bl=z_bl, Q_s_0=0.0144312)


def _z(rn):
    return rn.get_segment_field(rn.segment_ids[0], "z").copy()


def test_a_restarted_step_is_a_first_step():
    rn = _reach(z_bl=-1.0)                       # incising, so the bed moves
    s = FiniteVolumeSolver(rn, SAND)
    s.evolve(nt=3, dt=2 * YR, step_control=False)
    fresh = _reach(z_bl=-1.0)
    fresh.set_segment_field(fresh.segment_ids[0], "z", _z(rn))
    s.restart_history()
    s.evolve(nt=1, dt=2 * YR, step_control=False)
    FiniteVolumeSolver(fresh, SAND).evolve(nt=1, dt=2 * YR, step_control=False)
    assert np.array_equal(_z(rn), _z(fresh))


def _run(n, mark):
    """T in n steps; a source of 1 cm/yr switched on at T / 2."""
    rn = _reach()
    s = FiniteVolumeSolver(rn, SAND)
    dt = T / n
    for k in range(n):
        on = (k + 1) * dt > T / 2
        if mark and on and k * dt <= T / 2:
            s.restart_history()
        rn.set_source(1e-2 / YR if on else 0.0)
        s.evolve(nt=1, dt=dt, tol=1e-10, step_control=False)
    return _z(rn)


def test_marking_a_jump_removes_its_error():
    ref = _run(640, mark=True)
    kept = np.max(np.abs(_run(40, mark=False) - ref))
    marked = np.max(np.abs(_run(40, mark=True) - ref))
    assert marked < 0.2 * kept


def test_the_model_and_its_processes_pass_it_on():
    import fluvtree as ft
    rn = _reach(z_bl=-1.0)
    p = ft.SandBed(D=0.5e-3, n=0.035, tau_crit_bank=6.0)
    model = ft.FluvTree(rn, [p])
    model.run(2 * YR, nt=2)
    assert p.solver._zold2 is not None
    model.restart_history()
    assert p.solver._zold2 is None
