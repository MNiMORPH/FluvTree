"""Bites of the unit-like steady-state tests of tests/test_dynamic_against_base.py."""

from patches import width_off, face_load_off

F = "tests/test_dynamic_against_base.py::"
STEADY = [F + "test_the_steady_state_computed_apart_is_where_a_step_leaves_the_river[%s]" % p
          for p in ("gravel-2.0-0.0001", "gravel-0.5-0.001", "sand-2.0-0.01", "sand-0.5-0.001")]
APPROACH = [F + "test_the_steady_states_a_step_holds_approach_the_base_models_as_the_banks_respond_faster[%s]"
            % p for p in ("gravel-2.0", "sand-0.5")]

BITES = [
    ("the width equation: its root times 1 + 1e-5 at every trial state",
     width_off(1 + 1e-5), STEADY),
    ("the transport law across the faces: the channel's load times 1 + 1e-4",
     face_load_off(1 + 1e-4), STEADY),
    ("the width equation: its root times 1 + 3e-3 (the base models' limit then missed)",
     width_off(1 + 3e-3), APPROACH),
]
