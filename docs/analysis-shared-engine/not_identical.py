"""What the three changes left for AW would do, measured on the cases of
hash_runs.py: each is applied to the running solver (a patched method, or a
patched copy of diffusion.py's evolve), and the bed is compared with the solver
as it is. Nothing here changes src/.

    PYTHONPATH=src /home/awickert/anaconda3/bin/python docs/analysis-shared-engine/not_identical.py

(1) FiniteVolumeSolver takes the step-ratio limit: a step more than 1 + sqrt(2)
    times the last is backward Euler (case "fv step ratio 10").
(2) DiffusionSolver's Newton fallback as the engine's: re-solved from the step's
    start, whether or not the solve converged (cases "diff floor Newton", "diff
    floor auto").
(3) DiffusionSolver's Newton as the engine's newton (no floor: the projection
    onto the lower bound does not arise; case "diff capped Newton").
"""
import inspect
import sys
import textwrap
import warnings

import numpy as np

sys.path.insert(0, "docs/analysis-shared-engine")
import hash_runs as H                                             # noqa: E402
from fluvtree.solvers import diffusion                            # noqa: E402
from fluvtree.solvers.engine import MAX_BDF2_STEP_RATIO, newton   # noqa: E402

warnings.simplefilter("ignore")


def bed(rn):
    return np.concatenate([rn.get_segment_field(s, "z") for s in rn.segment_ids])


def compare(name, case, patch):
    rn0, _ = case({})
    orig = {}
    patch(orig, True)
    try:
        rn1, _ = case({})
    finally:
        patch(orig, False)
    d = np.max(np.abs(bed(rn1) - bed(rn0)))
    print("%-60s max|dz| = %.3e m" % (name, d))


# (1) the step-ratio limit in FiniteVolumeSolver -------------------------------
def fv_ratio(orig, on):
    cls = H.FiniteVolumeSolver
    if on:
        orig["w"] = cls._bdf2_weights

        def weights(self, dt):
            if self._zold2 is not None and dt / self._dt_prev > MAX_BDF2_STEP_RATIO:
                return 1.0, 1.0, 0.0
            return orig["w"](self, dt)
        cls._bdf2_weights = weights
    else:
        cls._bdf2_weights = orig["w"]


# (2) DiffusionSolver's Newton fallback as the engine's --------------------------
SRC = textwrap.dedent(inspect.getsource(diffusion.DiffusionSolver.evolve))
ENGINE_FORM = SRC.replace("if not (converged and floor is not None",
                          "if not (floor is not None")
assert ENGINE_FORM.count("\n                start = Z\n") == 1
ENGINE_FORM = ENGINE_FORM.replace("\n                start = Z\n",
                                  "\n                start = zold\n")


def diff_fallback(orig, on):
    cls = diffusion.DiffusionSolver
    if on:
        orig["evolve"] = cls.evolve
        ns = dict(vars(diffusion))
        exec(ENGINE_FORM, ns)
        cls.evolve = ns["evolve"]
    else:
        cls.evolve = orig["evolve"]


# (3) DiffusionSolver's Newton on the engine's newton ------------------------------
def engine_newton_step(self, zold, dt, source, time_diag, z_hist, Vhist, floor, tol,
                       max_iter):
    assert floor is None
    Jfun = self.geometry.storage_jacobian

    def split(zf):
        return [zf[a:a + m].copy() for a, m in zip(self._starts, self._lengths)]

    def residual(zf):
        LHS, RHS = self._assemble_faces(split(zf), dt, source(split(zf)), time_diag,
                                        z_hist, Vhist, None, None)
        return LHS @ zf - RHS

    def linearize(zf):
        Z = split(zf)
        src = source(Z)
        LHS, _ = self._assemble_faces(Z, dt, src, time_diag, z_hist, Vhist, None, None)
        _, cond, kgp, _, w, _, _, _, _ = self._face_terms(Z, dt, src, time_diag, None,
                                                          None)
        return (self._newton_jacobian(LHS, zf, cond, kgp, w, None).tocsc(),
                1.0 / Jfun(zf))

    zf, R, norm, _ = newton(np.concatenate(zold), residual, linearize, tol, max_iter,
                            measure=lambda zf, R: np.max(np.abs(R / Jfun(zf))))
    return split(zf), bool(norm < tol), float(norm)


def diff_newton(orig, on):
    cls = diffusion.DiffusionSolver
    if on:
        orig["n"] = cls._newton_step
        cls._newton_step = engine_newton_step
    else:
        cls._newton_step = orig["n"]


compare("(1) fv step ratio 10: the step-ratio limit", H.case_fv_step_ratio, fv_ratio)
compare("(2) diff floor Newton: fallback from the step's start",
        lambda c: H.case_diff_floor(c, "newton", 500), diff_fallback)
compare("(2) diff floor auto: fallback from the step's start",
        lambda c: H.case_diff_floor(c, "auto", 3), diff_fallback)
compare("(3) diff capped Newton: the engine's Newton", lambda c: H.case_diff_capped(
    c, "newton"), diff_newton)
for name, build, case in (
        ("fv step ratio 10", H.y_network, H.case_fv_step_ratio),
        ("diff floor (Newton)", lambda: H.floor_reach(3.0, 0.0),
         lambda c: H.case_diff_floor(c, "newton", 500)),
        ("diff capped Newton", H.eroding_reach,
         lambda c: H.case_diff_capped(c, "newton"))):
    print("%-60s largest bed change over the run %.3e m"
          % (name, np.max(np.abs(bed(case({})[0]) - bed(build())))))
