"""
Bites: each new or re-derived test run under the fault it is meant to catch (bite_faults.py), with
its result printed (pytest's summary line). Expected: every line "failed" except where noted.
Run: cd tests && PYTHONPATH=../src:.:../docs/analysis-floor-exact python ../docs/analysis-floor-exact/bite.py
"""
import os, subprocess, sys

E = "test_floor_exact_length.py::"
runs = [
    ("depth_length", [E + "test_in_bank_n_is_its_closed_form_below_and_above_critical_flow"]),
    ("psi_above", [E + "test_in_bank_n_is_its_closed_form_below_and_above_critical_flow"]),
    ("depth_length", [E + "test_without_the_floor_one_answer_where_the_condition_says"]),
    ("anchor_low", [E + "test_an_anchor_below_the_lowest_range_gives_the_floored_energy_of_one_inside_it",
                    E + "test_a_departure_across_the_lowest_ranges_lower_edge_reaches_one_answer"]),
    ("coarse_scan", [E + "test_the_floor_holds_n_at_mu_in_the_dip_just_above_critical_depth",
                     "test_floor_per_part.py::test_each_parts_floored_quantity_is_mu_where_the_floor_acts_and_n_elsewhere"]),
    ("no_kink", [E + "test_the_floors_offset_where_its_range_spans_the_corner_at_critical_depth"]),
    ("part_old_rho", ["test_floor_per_part.py::test_in_bank_the_floor_per_part_is_the_divided_channels",
                      "test_floor_per_part.py::test_level_junction_in_bank_the_floor_per_part_is_the_divided_channels"]),
    ("none", [E[:-2]]),
]
for fault, tests in runs:
    env = dict(os.environ, FAULT=fault)
    out = subprocess.run([sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider", "-p", "bite_faults"]
                         + tests, capture_output=True, text=True, env=env).stdout.strip().splitlines()
    fails = [l.split("::", 1)[1] for l in out if l.startswith("FAILED")]
    print("%-13s %s" % (fault, out[-1]))
    for f in fails:
        print("    failed: %s" % f.split(" - ")[0])
