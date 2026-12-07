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
