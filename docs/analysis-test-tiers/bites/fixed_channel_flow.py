"""Bite of the short-reach floor test of tests/test_fixed_channel_flow.py."""

from patches import energy_floor_off

BITES = [
    ("the energy floor: the section built as if none were set", energy_floor_off(),
     ["tests/test_fixed_channel_flow.py::"
      "test_the_floor_holds_in_both_ranges_of_a_section_with_a_floodplain_on_a_short_reach"]),
]
