"""
Forcing set on the network between calls keeps the BDF2 history, so a coupler
that sets base level, discharge or a source before every step (the BMI's
set_value) keeps the scheme second order (docs/analysis-forcing-history).

What each test reads is what the change acts on:
- the bed at the end of a run in which one forcing, varying smoothly, is set on
  the network before every call of one step, at its value at the step's end:
  its error against the same run at a step 16 times shorter falls by about 4
  when the step is halved (by about 2 when every change restarted BDF2);
- base level: ``z_bl`` set between calls against ``evolve(base_level=f)``,
  which takes the same value at each step's end (an identity, to the bit).
"""

import warnings

import numpy as np
import pytest

from fluvtree.closures.sand import SandClosure
from fluvtree.processes import build_network
from fluvtree.solvers import FiniteVolumeSolver
from fluvtree.solvers.diffusion import DiffusionSolver

YR = 3.15e7
SAND = SandClosure(D=0.5e-3, n=0.035, tau_crit_bank=6.0)
T = 100 * YR                                  # about twice the reach's L^2 / D
N = 40
X = 500.0 * np.arange(N)
X_BL = 500.0 * N
Z0 = 1.5e-4 * (X_BL - X)
QS0 = 0.014431227959882931                    # the closure's supply at 1.5e-4
SOLVERS = {"finite-volume": FiniteVolumeSolver, "diffusion": DiffusionSolver}


def _z_bl(t):
    return -2.0 * t / T - 1.5 * np.sin(2 * np.pi * t / T)


FORCING = {
    "base level": lambda net, t: net.set_z_bl(_z_bl(t)),
    "discharge": lambda net, t: net.set_segment_field(
        0, "Q", np.full(N, 300.0 * (1.0 + 0.5 * np.sin(2 * np.pi * t / T)))),
    "source": lambda net, t: net.set_source(1e-2 / YR * np.sin(2 * np.pi * t / T)),
}


def _run(solver, forcing, nt, base_level=None):
    """The bed at T after ``nt`` calls of one step, ``forcing`` set before each
    at its value at the step's end."""
    net = build_network([[]], [[]], [X], [Z0.copy()], [np.full(N, 300.0)],
                        [np.full(N, 1500.0)], x_bl=X_BL, z_bl=0.0, Q_s_0=QS0)
    s = SOLVERS[solver](net, SAND)
    dt = T / nt
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for k in range(nt):
            if forcing is not None:
                FORCING[forcing](net, (k + 1) * dt)
            if solver == "diffusion":
                s.evolve(1, dt, tol=1e-10)
            else:
                s.evolve(1, dt, tol=1e-10, step_control=False, base_level=base_level)
    return np.asarray(net.get_segment_field(0, "z"), float)


@pytest.mark.parametrize("forcing", list(FORCING))
@pytest.mark.parametrize("solver", list(SOLVERS))
def test_forcing_set_between_calls_is_second_order(solver, forcing):
    # measured: ratios 3.94-4.06 on both solvers; 2.14-2.18 when every change
    # of forcing restarted BDF2 (docs/analysis-forcing-history/NOTES.md)
    ref = _run(solver, forcing, 320)
    e20, e40 = (np.max(np.abs(_run(solver, forcing, nt) - ref)) for nt in (20, 40))
    assert e20 / e40 > 3.0


def test_base_level_set_between_calls_is_base_level_in_time():
    assert np.array_equal(_run("finite-volume", "base level", 10),
                          _run("finite-volume", None, 10, base_level=_z_bl))
