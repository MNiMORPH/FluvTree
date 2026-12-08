"""Bite of the tightened conservation test (main session, 2026-12-08): what arrives at every cell
x(1 + 1e-5), the error the old tolerance (1e-9 of the stored volume) could not see."""

from patches import arriving_off

F = "tests/test_discharge_each_step.py::"

BITES = [
    ("conservation across the faces: what arrives at every cell x(1 + 1e-5)",
     arriving_off(1.0 + 1e-5),
     [F + "test_sediment_is_conserved_with_a_tributary_switched_off[steps_0.1yr]",
      F + "test_sediment_is_conserved_with_a_tributary_switched_off[steps_20yr]"]),
]
