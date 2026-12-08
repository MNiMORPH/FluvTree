"""Bites of the unit-like test of tests/test_dynamic_confluence.py."""

from patches import junction_face_load_off

F = "tests/test_dynamic_confluence.py::"
SERIES = [F + "test_two_segments_in_series_are_the_system_of_the_river_they_make[%s]" % p
          for p in ("sand-0.1-30", "sand-0.1-3", "gravel-0.01-3")]

BITES = [
    ("the junction: the channel's load across the face below a segment's last node x(1 + 1e-9)",
     junction_face_load_off(1 + 1e-9), SERIES),
]
