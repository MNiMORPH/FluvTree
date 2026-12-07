"""
Each test of tests/test_floor_per_part.py run with a fault put into the per-part
floor (by patching the solver's methods in this process), to show that it fails
with the fault. One line per (fault, test case): FAILS (the test bites) or passes.
Run: PYTHONPATH=../../src:../../tests python bite.py
"""
import contextlib
import sys
import warnings

import numpy as np

warnings.simplefilter("ignore")
import test_floor_per_part as T
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as E

rect0, fitted0, parts0 = E._floor_part_rect, E._floor_part_fitted, E._parts_two


@contextlib.contextmanager
def patched(name, fn):
    old = getattr(E, name)
    setattr(E, name, fn)
    try:
        yield
    finally:
        setattr(E, name, old)


def rect_at_fr1(self, h, Qp, l, A, T_, base, mu):          # y* without (1 - mu): n floored to 0
    return rect0(self, h, Qp, l, A, T_, base, 0.0 * mu + 1e-12) if True else None


def fitted_no_friction(self, *a, **k):                      # the channel's friction term left out
    k["fitted"] = False
    return fitted0(self, *a, **k)


def rect_no_floodplain(self, h, Qp, l, A, T_, base, mu):     # no floor on the floodplain's row
    out = rect0(self, h, Qp, l, A, T_, base, mu)
    if np.any(np.asarray(base) > 0):
        z = np.zeros_like(out[0])
        return z, z, z, np.zeros(np.shape(z), bool)
    return out


def parts_mirrored_onset(self, h, sig, Hp, b, Q, B, floor=None):
    """the floodplain's floor with the mirrored fitted weight, by its limit at the
    onset (onset_mirrored.out): D_f grows by (psi - 1/2) L sigma**2, psi = 0.9,
    wherever the floodplain is wet"""
    p = parts0(self, h, sig, Hp, b, Q, B, floor)
    if floor is not None:
        extra = np.where(p["y"] > 0, 0.4 * floor["L"] * sig * sig, 0.0)
        p["Df"] = p["Df"] + extra
        p["lf"] = p["lf"] - extra
    return p


def no_dQ(which):
    def wrap(fn):
        def f(self, *a, **k):
            D, D_h, D_Q, u = fn(self, *a, **k)
            return D, D_h, 0.0 * D_Q, u
        return f
    return wrap


def run(label, fn, *args):
    try:
        fn(*args)
        print("  passes   %s" % label, flush=True)
    except AssertionError:
        print("  FAILS    %s" % label, flush=True)
    except Exception as e:
        print("  FAILS    %s (%s: %s)" % (label, type(e).__name__, str(e)[:80]), flush=True)


print(__doc__)
print("Fault: each part's n floored to 0 in place of mu (y* without the factor 1 - mu)")
with patched("_floor_part_rect", rect_at_fr1):
    for part, fit in (("channel", None), ("floodplain", None)):
        run("identity %s fit %s" % (part, fit),
            T.test_each_parts_floored_quantity_is_mu_where_the_floor_acts_and_n_elsewhere, part, fit)
    for name, dx in (("U_Fr1.3", 100.0), ("S_Fr0.45_to_1.28", 100.0)):
        run("in bank %s %g fit None" % (name, dx), T.test_in_bank_the_floor_per_part_is_the_divided_channels,
            name, dx, None)
print("Fault: the channel's fitted floor without its friction term")
with patched("_floor_part_fitted", fitted_no_friction):
    run("identity channel fit 10/3", T.test_each_parts_floored_quantity_is_mu_where_the_floor_acts_and_n_elsewhere,
        "channel", T.FIT)
    for name, dx in (("U_Fr1.3", 100.0), ("S_Fr0.45_to_1.28", 100.0), ("U_Fr1.3", 10.0)):
        run("in bank %s %g fit 10/3" % (name, dx), T.test_in_bank_the_floor_per_part_is_the_divided_channels,
            name, dx, T.FIT)
print("Fault: no floor on the floodplain's row")
with patched("_floor_part_rect", rect_no_floodplain):
    for fit in (None, T.FIT):
        run("sheet fit %s" % fit, T.test_a_supercritical_floodplain_sheet_needs_the_floodplains_floor, fit)
print("Fault: the floodplain's floor with the mirrored fitted weight (its onset limit)")
with patched("_parts_two", parts_mirrored_onset):
    run("the floodplain's floor vanishes with K_f", T.test_the_floodplains_floor_vanishes_with_its_conveyance)
print("Fault: the offsets' derivative in the part's discharge left out (dD/dQ = 0)")
with patched("_floor_part_rect", no_dQ("rect")(rect0)), patched("_floor_part_fitted", no_dQ("fit")(fitted0)):
    for which in ("break_1000", "steep_in_bank_10_fit", "sheet_10_fit"):
        run("Jacobian %s" % which, T.test_jacobian_with_the_floor_acting_against_differences, which)
print("Fault: the offsets' derivative in the depth left out (dD/dh = 0; in bank Q_c does not move with h)")


def no_dh(fn):
    def f(self, *a, **k):
        D, D_h, D_Q, u = fn(self, *a, **k)
        return D, 0.0 * D_h, D_Q, u
    return f


with patched("_floor_part_rect", no_dh(rect0)), patched("_floor_part_fitted", no_dh(fitted0)):
    run("Jacobian steep_in_bank_10_fit", T.test_jacobian_with_the_floor_acting_against_differences,
        "steep_in_bank_10_fit")
print("Fault: the floodplain's row mirrored under the floor (as without it)")
E._floor_floodplain_half = False
run("one half under the floor", T.test_with_the_fit_the_floodplains_row_takes_one_half_under_the_floor)
del E._floor_floodplain_half
