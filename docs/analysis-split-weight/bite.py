"""
Bites of tests/test_split_weight.py: each test run with the mechanism it reads broken (by a monkeypatch of
the solver class, the source untouched); each must FAIL.
  half      psi_s forced to 1/2, its derivative zero (the split's weight off; rows as built)
  nodpsi    d psi_s / d rho set to zero in the Jacobian only (the derivative through lambda left out)
  meanS     S_bar the plain mean of the two parts' slopes, not discharge-weighted
Run: cd tests && PYTHONPATH=../src:. python ../docs/analysis-split-weight/bite.py
"""
import warnings
import numpy as np
import pytest
warnings.simplefilter("ignore")
import test_split_weight as W
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as E

pair, mean = E._split_pair, E._mean_slope_two
BREAKS = {
    "half": ("_split_pair", staticmethod(lambda a, b, L: (np.full(np.shape(a), 0.5), np.zeros(np.shape(a)))
                                         + pair(a, b, L)[2:])),
    "nodpsi": ("_split_pair", staticmethod(lambda a, b, L: (lambda r: (r[0], 0.0 * r[1], r[2], r[3]))(
        pair(a, b, L)))),
}


def mean_plain(self, h, sig, Hp, b, Q, B, p):
    Sb, dh, ds = mean(self, h, sig, Hp, b, Q, B, p)
    on = Q > 0
    return (np.where(on, 0.5 * (p["Sc"] + p["Sf"]), 0.0), np.where(on, 0.5 * p["dSc_dh"], 0.0),
            np.where(on, 0.5 * (p["dSc_ds"] + p["dSf_ds"]), 0.0))


BREAKS["meanS"] = ("_mean_slope_two", mean_plain)
TESTS = [("half", W.test_the_split_does_not_alternate_below_a_step_of_the_valley, ()),
         ("half", W.test_the_creek_keeps_its_split_at_the_junction, ()),
         ("nodpsi", W.test_jacobian_against_differences, ("F_banks_fall", "plain", None)),
         ("nodpsi", W.test_jacobian_against_differences, ("F_backwater", "rough_debord", 10 / 3)),
         ("nodpsi", W.test_jacobian_against_differences_at_a_junction, ()),
         ("meanS", W.test_in_bank_it_is_the_divided_channel, ("L_Fr0.5_high",)),
         ("meanS", W.test_in_bank_it_is_the_divided_channel, ("L_Fr0.5_low",))]
for brk, fn, args in TESTS:
    name, repl = BREAKS[brk]
    saved = E.__dict__[name]
    setattr(E, name, repl)
    try:
        fn(*args)
        res = "PASSED (does not bite)"
    except (AssertionError, RuntimeError) as e:
        res = "FAILED (bites): %s" % type(e).__name__
    finally:
        setattr(E, name, saved)
    print("%-7s %s%s: %s" % (brk, fn.__name__, args, res))
# the coupled Jacobian, psi_s's derivative left out
mp = pytest.MonkeyPatch()
mp.setattr(E, "_split_pair", BREAKS["nodpsi"][1])
try:
    W.test_coupled_jacobian_against_differences(mp)
    print("nodpsi  test_coupled_jacobian_against_differences: PASSED (does not bite)")
except AssertionError:
    print("nodpsi  test_coupled_jacobian_against_differences: FAILED (bites)")
finally:
    mp.undo()
