"""Bites of the unit-like test of tests/test_dynamic_runs.py."""

from patches import faces_see_closed_cells

F = "tests/test_dynamic_runs.py::"
LAYER = [F + "test_a_cell_with_no_channel_is_one_layer_whatever_width_it_carries_unit"]

BITES = [
    ("the faces: a cell with no channel seen as one with a channel of the width it carries",
     faces_see_closed_cells(), LAYER),
]
