"""Bite of the unit-like guard test of tests/test_dynamic_guard.py."""

from patches import width_asks_the_closure

BITES = [
    ("the width equation asks the closure for its equilibrium width", width_asks_the_closure(),
     ["tests/test_dynamic_guard.py::test_evolving_channel_solver_does_not_call_the_equilibrium_relation_in_a_step"]),
]
