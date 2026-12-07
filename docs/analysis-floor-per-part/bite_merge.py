"""
Faults put into the floor per part where it meets the options merged from
feature/dynamic-width (level junction and base level, scaled form, refusals),
each with the tests of tests/test_floor_per_part.py that should catch it.
FAILS: the test bites. Run: PYTHONPATH=../../src:../../tests python bite_merge.py
"""
import warnings
import numpy as np
warnings.simplefilter("ignore")
import test_floor_per_part as T
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as E

felt0, scaled0, check0 = E._floor_felt_two, E._parts_two_scaled, E._check_two


def run(label, fn, *a):
    try:
        fn(*a)
        print("  passes   %s" % label, flush=True)
    except AssertionError:
        print("  FAILS    %s" % label, flush=True)
    except BaseException as e:      # pytest.fail raises outside Exception
        print("  FAILS    %s (%s)" % (label, type(e).__name__), flush=True)


print(__doc__)
print("Fault: the felt level without the node's floor (_floor_felt_two a no-op)")
E._floor_felt_two = lambda self, out, *a: out
for case in (("sup", "sub", "sup"), ("sub", "sub", "sup")):
    run("level in bank %s fit None" % (case,), T.test_level_junction_in_bank_the_floor_per_part_is_the_divided_channels,
        case, None)
E._floor_felt_two = felt0
print("Fault: the felt floor's derivative in hL left out")


def felt_no_derivative(self, out, Qc, dQc, Hp, b, B, Q, floor):
    lc_h = out["lc_h"].copy()
    out = felt0(self, out, Qc, dQc, Hp, b, B, Q, floor)
    out["lc_h"] = lc_h
    return out


E._floor_felt_two = felt_no_derivative
for case in ("harness_band", "overbank_band"):
    for delta in (0.0, 0.3):
        for form in ("plain", "scaled"):
            run("level Jacobian %s delta %g fit None %s" % (case, delta, form),
                T.test_level_jacobian_with_the_floor_against_differences, case, delta, None, form)
E._floor_felt_two = felt0
print("Fault: the scaled form's floodplain discharge taken as fixed in h and sigma (dQf = 0)")


def scaled_no_dQ(self, *a):
    p = scaled0(self, *a)
    p["dQf_dh"], p["dQf_ds"] = 0.0 * p["dQf_dh"], 0.0 * p["dQf_ds"]
    return p


E._parts_two_scaled = scaled_no_dQ
for which in ("break_1000", "sheet_10_fit"):
    run("scaled Jacobian %s" % which, T.test_scaled_jacobian_with_the_floor_against_differences, which)
E._parts_two_scaled = scaled0
print("Fault: no refusal of relief or the split weight with the floor")


def check_without(self):
    floor, self._energy_floor = self._energy_floor, None
    try:
        check0(self)
    finally:
        self._energy_floor = floor


E._check_two = check_without
run("relief and split weight refused", T.test_relief_and_the_split_weight_are_refused_with_the_floor)
E._check_two = check0
