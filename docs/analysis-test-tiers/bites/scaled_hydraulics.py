"""Bites of the unit-like form of the no-discharge test of tests/test_scaled_hydraulics.py."""

from patches import scaled_friction_off, widening_where

F = "tests/test_scaled_hydraulics.py::"
DRY = [F + "test_at_no_discharge_the_energy_row_is_depth_zero_and_the_step_is_the_plain_one[off_0.01yr]"]

BITES = [
    ("a dry node's width: 1e-9 m/s of widening where there is no discharge", widening_where(1e-9, lambda q: q == 0), DRY),
    ("the scaled form: its friction slope x(1 + 1e-8)", scaled_friction_off(1 + 1e-8), DRY),
]
