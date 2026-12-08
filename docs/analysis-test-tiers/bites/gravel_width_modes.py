"""Bites of the unit-like tests of tests/test_gravel_width_modes.py."""

from fluvtree.solvers.diffusion import DiffusionSolver
from patches import wrap

F = "tests/test_gravel_width_modes.py::"


def flux_off(factor):
    return lambda: wrap(DiffusionSolver, "_face_flux_law",
                        lambda f: lambda self, *a, **k: factor * f(self, *a, **k))


BITES = [
    ("the face's transport law x(1 + 1e-4) in the solve",
     flux_off(1 + 1e-4),
     [F + "test_capped_gravel_at_the_predicted_slopes_stays_there_and_switches_regime_at_the_walls",
      F + "test_valley_gravel_at_the_predicted_slopes_is_wall_bound_and_stays_there"]),
]
