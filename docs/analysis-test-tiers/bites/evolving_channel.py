"""Bites of the unit-like tests of tests/test_evolving_channel.py."""

from patches import arriving_off, width_change_off

F = "tests/test_evolving_channel.py::"
CONSERVE = [F + "test_a_step_in_parts_conserves_bed_material[%s]" % p
            for p in ("1.0-0.01-2.0", "1.0-0.01-0.5", "0.1-0.0001-2.0", "0.1-0.0001-0.5")]

BITES = [
    ("conservation across the faces: what arrives at every cell times 1 + 1e-5 of what left the cell above",
     arriving_off(1 + 1e-5), CONSERVE),
    ("the width relaxation: each trial step's change of width times 1.2",
     width_change_off(1.2), [F + "test_the_relaxed_width_approaches_the_laws_rate_as_the_step_shrinks_unit"]),
]
