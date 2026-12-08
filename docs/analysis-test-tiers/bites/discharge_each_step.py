"""Bites of the unit-like forms of tests/test_discharge_each_step.py (the
off_runs fixture at steps of 0.1 yr, and the doubled discharge with steps of
0.1 yr after it)."""

from patches import arriving_off, hidden_depth_memory, widening_where

F = "tests/test_discharge_each_step.py::"

BITES = [
    ("a dry node's width: 1e-9 m/s of widening where there is no discharge",
     widening_where(1e-9, lambda q: q == 0),
     [F + "test_a_tributary_with_no_discharge_does_not_change_and_the_trunk_carries_on[steps_0.1yr]"]),
    ("the limit at a very small discharge: 1e-9 m/s of widening where 0 < Q < 1e-6 m3/s",
     widening_where(1e-9, lambda q: (q > 0) & (q < 1e-6)),
     [F + "test_the_result_at_a_very_small_discharge_is_the_result_at_none[steps_0.1yr]"]),
    # (at 1 + 1e-5 this test does not fail: its tolerance is 1e-9 of the whole
    # stored volume, 6.0e8 m3, so 0.6 m3, and in a step of 1e-3 yr the error is
    # about 0.05 m3 (524 m3 at 1.1); discharge_each_step_tolerance.out. A
    # property of the test's body, which the rewrite did not change)
    ("conservation across the faces: what arrives at every cell x1.1",
     arriving_off(1.1),
     [F + "test_sediment_is_conserved_with_a_tributary_switched_off[steps_0.1yr]"]),
    ("a state not carried by the network: a continuing solver's depth x1.001 at each step after its first",
     hidden_depth_memory(1.001),
     [F + "test_the_evolving_channel_takes_a_doubled_discharge_as_a_solver_set_up_with_it[after_0.1yr]"]),
]
