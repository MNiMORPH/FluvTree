"""
Bites of tests/test_depth_weight.py: each test run with the mechanism it reads broken (by a monkeypatch of
the solver class; the source is not touched); each must FAIL. Steps of BUILD.md:
  step 1 (`_modes_two`)
    noc1     dS_c/dsigma (N12) halved inside `_modes_two`: c1's term - M21 N12 and the null vectors wrong
    hS       lam_h replaced by h / (kappa S), the build's length (lam_s and P_h kept)
    swapP    P_h replaced by I - P_h (the projector onto the split mode's slopes)
Run: cd tests && PYTHONPATH=../src:. python ../docs/analysis-depth-weight/bite.py
"""
import warnings
import numpy as np
warnings.simplefilter("ignore")
import test_depth_weight as W
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as E

modes = E._modes_two


def modes_noc1(p):
    q = dict(p)
    q["dSc_ds"] = 0.5 * p["dSc_ds"]
    return modes(q)


def modes_hS(p):
    lam_h, lam_s, P = modes(p)
    on = p["S"] > 0                                  # BREAK_H: the depths, kept by _uniform_kept
    return np.where(on, BREAK_H[0] / (10.0 / 3.0 * np.where(on, p["S"], 1.0)), 0.0), lam_s, P


def modes_swapP(p):
    lam_h, lam_s, P = modes(p)
    return lam_h, lam_s, np.eye(2)[None, :, :] - P


BREAK_H = [None]
BREAKS = {"noc1": modes_noc1, "hS": modes_hS, "swapP": modes_swapP}


def run(brk, fn, args):
    saved = E.__dict__["_modes_two"]
    setattr(E, "_modes_two", staticmethod(BREAKS[brk]))
    try:
        fn(*args)
        res = "PASSED (does not bite)"
    except AssertionError as e:
        res = "FAILED (bites): %s" % type(e).__name__
    finally:
        setattr(E, "_modes_two", saved)
    print("%-7s %s%s: %s" % (brk, fn.__name__, args, res))


# hS needs the depths: wrap _uniform so that the break sees them
_uniform = W._uniform


def _uniform_kept(s, H, b, Bv, S0, ys):
    out = _uniform(s, H, b, Bv, S0, ys)
    BREAK_H[0] = out[1]
    return out


W._uniform = _uniform_kept
print("step 1: _modes_two")
for name in W.SECTIONS:
    run("noc1", W.test_the_lengths_are_the_eigenvalues_of_the_linearized_rows, (name,))
for name in W.SECTIONS:
    run("hS", W.test_in_bank_the_depth_length_is_the_divided_channels_backwater_length, (name,))
for name in W.SECTIONS:
    run("swapP", W.test_the_depth_projector_is_a_projector_onto_the_depth_mode, (name,))
W._uniform = _uniform


def run_attr(label, attr, repl, fn, args):
    """``fn(*args)`` with the solver class's ``attr`` replaced by ``repl``; it must fail."""
    saved = E.__dict__[attr]
    setattr(E, attr, repl)
    try:
        fn(*args)
        res = "PASSED (does not bite)"
    except (AssertionError, RuntimeError) as e:
        res = "FAILED (bites): %s" % type(e).__name__
    finally:
        setattr(E, attr, saved)
    print("%-9s %s%s: %s" % (label, fn.__name__, args, res))


# step 2: the weights and the rows with them
#   modaloff  the modal branch of the rows off (`_modal_on` False): the rows as built whatever is held
#   psisplit  Psi formed with the split's weight on the upper node (psi_s -> 1 - psi_s)
weights = E._modal_weights


def weights_psisplit(self, h, sig, H, b):
    psi_h, psi_s, Psi = weights(self, h, sig, H, b)
    I = np.eye(2)[None, :, :]
    Pr = (Psi - (1.0 - psi_s)[:, None, None] * I) / np.where(psi_h + psi_s - 1.0 == 0, 1.0,
                                                               psi_h + psi_s - 1.0)[:, None, None]
    ps = 1.0 - psi_s
    return psi_h, ps, (1.0 - ps)[:, None, None] * I + (psi_h + ps - 1.0)[:, None, None] * Pr


print("step 2: the weights and the rows")
run_attr("modaloff", "_modal_on", lambda self: False, W.test_at_one_half_the_flow_rows_are_the_rows_as_built, ())
run_attr("modaloff", "_modal_on", lambda self: False, W.test_at_one_half_the_coupled_rows_are_the_rows_as_built,
         ())
for name in W.SECTIONS:
    run_attr("psisplit", "_modal_weights", weights_psisplit,
             W.test_on_a_uniform_reach_each_mode_takes_its_own_weight, (name, 0.03))


# decision 5: the divided channel's fitted length X / (kappa S)
#   depthlen   the length before, h / (kappa S) (`_fit_exact` False whatever `_fit_length` says)
#   staleX     the flow rows' Jacobian without dX: X of the section at h + dh taken as X at h
#   nodX       the coupled system's partials of X set to zero (`_section_with_partials`)
#   nodXtwo    the two-flow rows' dX/dh replaced by X / h (`_fit_depth`; the derivative of X / h left out)
import test_mixed_regime_flow as MR
import test_two_flow as TF
import pytest

print("decision 5: the divided channel's fitted length")
for name in W.SECTIONS:
    run_attr("depthlen", "_fit_exact", lambda self: False,
             W.test_in_bank_the_divided_channels_fitted_length_is_the_depth_modes, (name,))

section, rows_ = E._section, E._energy_rows
STATE = {}


def section_stale(self, h, H, b, *a, **k):
    out = section(self, h, H, b, *a, **k)
    if "hfit" in out and np.shape(h) == (self._n,) and not a and not k:
        if STATE.get("X") is None:
            STATE["X"] = out["hfit"]
        else:
            out["hfit"] = STATE["X"]
    return out


def rows_stale(self, *a, **k):
    STATE["X"] = None
    return rows_(self, *a, **k)


E._section, E._energy_rows = section_stale, rows_stale
for name, dx in (("L_Fr0.95_high", 50.0), ("F_banks_fall", 500.0), ("F_backwater", 500.0)):
    try:
        W.test_jacobian_of_the_divided_flow_rows_with_the_fitted_length(name, dx)
        res = "PASSED (does not bite)"
    except AssertionError:
        res = "FAILED (bites)"
    print("staleX    test_jacobian_of_the_divided_flow_rows_with_the_fitted_length(%r, %g): %s" % (name, dx, res))
E._section, E._energy_rows = section, rows_

partials = E._section_with_partials


def partials_nodX(self, *a, **k):
    s0, d = partials(self, *a, **k)
    for name in d:
        if "hfit" in d[name]:
            d[name]["hfit"] = 0.0 * d[name]["hfit"]
    return s0, d


mp = pytest.MonkeyPatch()
mp.setattr(E, "_section_with_partials", partials_nodX)
try:
    r = MR.RIVERS["gravel"]
    s = E(MR.net(r, 1.5), r["c"], Xi=0.1, k_w=MR.k_w_for_widening_time(r, 0.07))
    s._energy_floor, s._friction_fit, s._fit_length = None, MR.FIT, "exact"
    miss = MR._jacobian_miss(s)
    print("nodX      test_coupled_jacobian_with_the_exact_length: miss %.3e (%s 2e-5)" % (
        miss, "FAILED (bites), >" if miss >= 2e-5 else "PASSED (does not bite), <"))
finally:
    mp.undo()

fit_depth = E._fit_depth


def fit_depth_nodX(self, h, Hp, b, Q, B):
    X, dX = fit_depth(self, h, Hp, b, Q, B)
    return X, np.where(np.asarray(h) > 0, X / np.where(np.asarray(h) > 0, h, 1.0), 1.0)


for args in (("F_banks_fall", "plain"), ("F_backwater", "rough_debord")):
    run_attr("nodXtwo", "_fit_depth", fit_depth_nodX, W.test_jacobian_of_the_two_flow_rows_with_the_exact_length,
             args)



# step 3: the flow solve with the modal weight, lagged
#   lamhS      the depth mode's length h / (kappa S) in `_modal_weights` (the build's length)
#   psis_half  psi_s forced to 1/2 in `_modal_weights`
#   diagJ      `_modal_jacobian` without the cross terms Psi_cf, Psi_fc
#   depthlen   the divided channel's length h / (kappa S) (decision 5 undone)
#   psih_half  psi_h forced to 1/2 in `_modal_weights`
#   state      the weights formed from the trial state at every evaluation of the rows (not lagged; the
#              Jacobian still without terms through them), in one Newton solve (`_modal_passes = 1`)
def weights_with(lam_of=None, ps=None, ph=None):
    def w(self, h, sig, H, b):
        Q, B = self._Qn, self._Bn
        p = self._parts_two(h, sig, np.maximum(H, 0.0), b, Q, B)
        lam_h, lam_s, P = self._modes_two(p)
        lam_h = lam_h * (10.0 / 3.0) / self._friction_fit
        if lam_of is not None:
            lam_h = lam_of(self, h, p)
        i, L = self._inn, self._Ldown
        dn = self._down[i]
        psi_h = self._split_pair(lam_h[i], lam_h[dn], L[i])[0]
        psi_s = self._split_pair(lam_s[i], lam_s[dn], L[i])[0]
        if ps is not None:
            psi_s = np.full_like(psi_s, ps)
        if ph is not None:
            psi_h = np.full_like(psi_h, ph)
        Psi = (psi_h + psi_s - 1.0)[:, None, None] * 0.5 * (P[i] + P[dn])
        Psi[:, 0, 0] += 1.0 - psi_s
        Psi[:, 1, 1] += 1.0 - psi_s
        return psi_h, psi_s, Psi
    return w


lamhS = weights_with(lam_of=lambda self, h, p: np.where(p["S"] > 0, h / (self._friction_fit * np.where(
    p["S"] > 0, p["S"], 1.0)), 0.0))
modal_jac = E._modal_jacobian


def diag_jacobian(self, add, p, Psi, i, dn, L, w):
    D = Psi.copy()
    D[:, 0, 1] = 0.0
    D[:, 1, 0] = 0.0
    return modal_jac(self, add, p, D, i, dn, L, w)


rows_two = E._energy_rows_two


def rows_state(self, zt, zf, h, sig, b, partials=False):
    if self._modal_on():
        self._Psi_held = self._modal_weights(h, sig, zf - zt, b)[2]
    return rows_two(self, zt, zf, h, sig, b, partials)


print("step 3: the flow solve with the modal weight, lagged")
run_attr("lamhS", "_modal_weights", lamhS,
         W.test_a_depth_departure_over_the_banks_decays_upstream_at_the_depth_modes_rate, ())
run_attr("psis_half", "_modal_weights", weights_with(ps=0.5),
         W.test_the_split_does_not_alternate_below_a_step_of_the_valley_with_the_modal_weight, ())
for args in (("F_banks_fall", "plain"), ("F_backwater", "rough_debord"), ("F_uniform_steeper", "debord")):
    run_attr("diagJ", "_modal_jacobian", diag_jacobian, W.test_jacobian_of_the_rows_with_the_weights_held, args)
run_attr("diagJ", "_modal_jacobian", diag_jacobian,
         W.test_jacobian_of_the_rows_with_the_weights_held_at_a_junction, ())
for name in ("L_Fr0.5_high", "L_Fr0.5_low"):
    run_attr("depthlen", "_fit_exact", lambda self: False, W.test_in_bank_it_is_the_divided_channel_with_the_same_length,
             (name,))
for rise in (None, 0.1, 0.5, 1.0):
    run_attr("psih_half", "_modal_weights", weights_with(ph=0.5),
             W.test_the_light_y_converges_from_the_solvers_start, (rise,))


def run_state(fn, args):
    """``fn(*args)`` with the weights state-dependent and one Newton solve (no passes): `state` with
    `_modal_passes = 1` and Newton's iterations as solve_flow allows them (200)."""
    saved = E._modal_passes
    E._modal_passes = 1
    try:
        run_attr("state", "_energy_rows_two", rows_state, fn, args)
    finally:
        E._modal_passes = saved


for rise in (None, 0.1, 0.5, 1.0):
    run_state(W.test_the_light_y_converges_from_the_solvers_start, (rise,))
for args in (("F_backwater", 200.0), ("F_backwater", 1000.0), ("F_banks_fall", 200.0), ("F_banks_fall", 1000.0),
             ("L_Fr0.5_high", 200.0), ("L_Fr0.5_high", 1000.0)):
    run_state(W.test_the_fixed_cases_converge_from_the_solvers_start, args)
run_state(W.test_the_light_y_at_half_a_meter_has_two_solutions_and_returns_the_one_from_its_start, ())


# step 4: evolve with the modal weight held through each part
#   diagJ4    `_jacobian_two_modal` with the cross terms of Psi left out (the rows keep them)
#   refused   evolve refuses the fitted weight with two flows, as before the step
jac_modal = E._jacobian_two_modal


def jac_modal_diag(self, add, add_section, s, d):
    saved = self._Psi_held
    D = saved.copy()
    D[:, 0, 1] = 0.0
    D[:, 1, 0] = 0.0
    self._Psi_held = D
    try:
        return jac_modal(self, add, add_section, s, d)
    finally:
        self._Psi_held = saved


newton = E._newton


def newton_refused(self, dt, tol, max_iter):
    if self.flow_parts == "two" and self._friction_fit is not None:
        raise ValueError('flow_parts="two" in evolve is written for no fitted friction weight')
    return newton(self, dt, tol, max_iter)


print("step 4: evolve with the modal weight")
for rise in (None, 0.3):
    run_attr("diagJ4", "_jacobian_two_modal", jac_modal_diag, W.test_coupled_jacobian_with_the_weights_held,
             (rise,))
try:
    run_attr("refused", "_newton", newton_refused, W.test_the_light_y_evolves_three_years_from_normal_flow, ())
except ValueError:
    print("refused   test_the_light_y_evolves_three_years_from_normal_flow(): FAILED (bites): ValueError")

# step 5 (decision 4): bitten by running its tests on the source of the commit before it (the mirror in);
# the commands and their output are at the end of bite.out


# the merge with feature/dynamic-width (8ad8417): the modal weight with the level junction, the scaled
# form, a floodplain with relief (diagJ: `_modal_jacobian` without Psi's cross terms), and the floor per
# part (nofloorcheck: `_check_two` without the two refusals of the merge)
print("merge: the modal weight with the merged options")
for args in (("modal", "plain"), ("modal", "scaled")):
    run_attr("diagJ", "_modal_jacobian", diag_jacobian, W.test_jacobian_at_a_level_junction_with_the_fitted_weight,
             args)
run_attr("diagJ", "_modal_jacobian", diag_jacobian, W.test_jacobian_with_the_modal_weight_in_the_scaled_form, ())
for relief in (0.05, 0.2):
    run_attr("diagJ", "_modal_jacobian", diag_jacobian, W.test_the_modal_weight_with_a_floodplain_with_relief,
             (relief,))
check_two = E._check_two


def check_two_without(self):
    saved = self.depth_weight, self._fit_length
    self.depth_weight, self._fit_length = None, "depth"
    try:
        check_two(self)
    finally:
        self.depth_weight, self._fit_length = saved


try:
    run_attr("nofloorcheck", "_check_two", check_two_without,
             W.test_the_floor_per_part_is_refused_with_the_modal_weight_and_with_the_exact_length, ())
except BaseException as e:                 # pytest's Failed ("DID NOT RAISE") is not an Exception
    print("nofloorcheck test_the_floor_per_part_is_refused...: FAILED (bites): %s" % type(e).__name__)
    E._check_two = check_two
