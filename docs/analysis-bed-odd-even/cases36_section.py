"""
(Copied from docs/analysis-floor-exact/cases36.py for round 4 of docs/analysis-bed-odd-even: the
variant "section" added, `_fit_length = "section"`; the rest unchanged.)
The 36 fixed-channel cases on nodes 1000, 100, 10 m, as test_fixed_channel_flow solves them (the floor,
mu 0.1; the fitted weight 10/3; the outlet's reach fitted; two starts, 1.0 and 1.3 times the start;
tol 1e-9), under three choices of the divided channel's fitted length:
  depth   h / (kappa S), the length before;
  exact   X / (kappa S), X = max(1 - Fr_c^2, 0) h_K: psi = 1 at Fr_c >= 1 (P1, as built);
  exactB  X as exact below Fr_c = 1 and X = h at Fr_c >= 1 (P2: the old length's psi above critical).
Per case: one answer (both converge and agree to 1e-6 m), the largest relative error against the
reference far from marks and jumps (500 m) and at any node, and the nodes floored. Rows to a TSV.
Run: cd tests && PYTHONPATH=../src:. python ../docs/analysis-bed-odd-even/cases36_section.py out.tsv exact,section
"""
import os, sys, warnings, time
import numpy as np
warnings.simplefilter("ignore")
import mixed_regime_cases as C
from fluvtree.solvers.evolving_channel import EvolvingChannelSolver as E

with np.load(os.path.join("golden", "mixed_regime_reference.npz")) as f:
    REF = {k: f[k] for k in f.files}

_orig_ratio = E._fit_ratio


def _ratio_B(self, h, Hp, b, Q, B):
    """P2: above critical the old length (X / h = 1, its derivative 0)."""
    f, df = _orig_ratio(self, h, Hp, b, Q, B)
    h = np.asarray(h, float)
    g = self._geometry_two(h, Hp, b, B)
    Kt = g["K_c"] + g["K_f"]
    on = (np.asarray(Q) > 0) & (Kt > 0) & (h > 0)
    Qc = np.where(on, Q * g["K_c"] / np.where(on, Kt, 1.0), 0.0)
    Fr2 = Qc * Qc / (self.g * b * b * np.where(on, h, 1.0) ** 3)
    sup = on & (Fr2 >= 1.0)
    return np.where(sup, 1.0, f), np.where(sup, 0.0, df)


out_path = sys.argv[1]
variants = sys.argv[2].split(",") if len(sys.argv) > 2 else ["depth", "exact", "exactB"]
with open(out_path, "w") as fo:
    fo.write("variant\tcase\tdx\tone_answer\tfar\tall\tfloored\tnodes\tseconds\n")
for var in variants:
    E._fit_ratio = _ratio_B if var == "exactB" else _orig_ratio
    for dx in (1000.0, 100.0, 10.0):
        for name in C.CASES:
            t0 = time.time()
            case = C.CASES[name]
            s, x = C.solver(case, dx)
            s._fit_length = "depth" if var == "depth" else ("section" if var == "section" else "exact")
            s._energy_floor, s._friction_fit, s._outlet_fit = 0.1, 10.0 / 3.0, True
            st = s.h.copy()
            res = []
            for fac in (1.0, 1.3):
                s.h = fac * st
                res.append(s._flow_only(tol=1e-9, max_iter=200))
            ref = REF["depth_" + name][np.searchsorted(REF["x"], x)]
            far = np.ones(x.size, bool)
            for xm in list(case.marks) + list(REF["jumps_" + name]):
                far &= np.abs(x - xm) > 500.0
            ha = res[0][0]
            one = bool(res[0][1] and res[1][1] and np.max(np.abs(ha - res[1][0])) < 1e-6)
            err = np.abs(ha - ref) / ref
            H = np.maximum(s.z_f - s.z_t, 0.0)
            s._floor_anchor = ha
            fl = int(s._floor_drop(ha, s._floor_raw(ha, H, s.b)[0], H, s.b, 0.1)[1].sum())
            with open(out_path, "a") as fo:
                fo.write("%s\t%s\t%g\t%d\t%.4g\t%.4g\t%d\t%d\t%.1f\n" % (
                    var, name, dx, one, err[far].max() if far.any() else err.max(), err.max(), fl, x.size,
                    time.time() - t0))
print("done")
