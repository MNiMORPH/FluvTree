"""Bite of the 26-node Jacobian test of tests/test_mixed_regime_flow.py (it also
carries its own: its second half)."""

from fluvtree.solvers import evolving_channel as ec

F = "tests/test_mixed_regime_flow.py::"


def no_weight_derivative():
    fitted = ec._fitted_psi
    ec._fitted_psi = lambda r: (fitted(r)[0], 0.0 * fitted(r)[1])

    def undo():
        ec._fitted_psi = fitted
    return undo


BITES = [
    ("the fitted weight's derivative left out of the Jacobian", no_weight_derivative,
     [F + "test_jacobian_with_the_fitted_weight_on_26_nodes"]),
]
