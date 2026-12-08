"""Bite of the unit-like golden test of tests/test_floodplain_relief.py."""

from patches import plain_friction_off

BITES = [
    ("the plain form's friction slope x(1 + 1e-12)", plain_friction_off(1 + 1e-12),
     ["tests/test_floodplain_relief.py::test_relief_zero_starts_and_solves_the_flow_bit_identical_to_4143c3c"]),
]
