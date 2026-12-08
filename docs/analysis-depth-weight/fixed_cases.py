"""
Step 3: the fixed-channel cases (tests/mixed_regime_cases.py) with the depth weight managed in each way:
F_backwater (plain; rough_debord), F_banks_fall (plain), and L_Fr0.5_high (in bank, the case the build's
notes name as failing without the mirror). Cells dx 100, 200 and 1000 m. Methods (solve_flow, the flow
alone):
  div-floor     divided channel, friction_fit 10/3, floor 0.1 (the defaults)
  div           divided channel, friction_fit 10/3, no floor (the reference)
  two-1/2       two flows, friction_fit None
  two-fit       two flows, friction_fit 10/3, floodplain row mirrored (the build)
  two-nomirror  two flows, the build's psi_h on BOTH rows (trial rows "nomirror": decision 3 undone)
  two-fit-split two flows, friction_fit 10/3, split_weight "fitted" (S_bar; psi_h of h / (kappa S))
  lag sbar.K    trial, lagged: S_bar, psi_h of h_K / (kappa S), psi_s of lambda's closed form
  lag modal     trial, lagged: the modal projector, psi_h and psi_s of the two-row eigenvalues
The trial methods start from two-fit-split's solution (or two-fit's where that failed) and pass until the
depths move by less than 1e-9 m. Printed: converged (iterations, or passes "p"), max |h - h(div)| [m] over
all nodes, the depth over the banks at the last node, and the ALTERNATION of phi and of the depth along
the reach (the number of interior sign changes of successive differences with both differences larger
than 1e-6, and the largest min(|d_j|, |d_j+1|) among them).
Run: PYTHONPATH=../../src:../../tests:. python fixed_cases.py
"""
import sys, time, warnings
import numpy as np
warnings.simplefilter("ignore")
import mixed_regime_cases as C
import trial_modal as TM

CASES = (("F_backwater", "plain"), ("F_backwater", "rough_debord"), ("F_banks_fall", "plain"),
         ("L_Fr0.5_high", "plain"))
METHODS = (("div-floor", "divided", 0.1, 10 / 3, None, None), ("div", "divided", None, 10 / 3, None, None),
           ("two-1/2", "two", None, None, None, None), ("two-fit", "two", None, 10 / 3, None, None),
           ("two-nomirror", "two", None, 10 / 3, None, "nomirror"),
           ("two-fit-split", "two", None, 10 / 3, "fitted", None),
           ("lag sbar.K", "two", None, 10 / 3, None, "lag:sbar.K"),
           ("lag modal", "two", None, 10 / 3, None, "lag:modal"))


def make(name, fp, dx, parts):
    s, x = C.solver(C.CASES[name], dx, fp)
    if parts == "two":
        s.flow_parts = "two"
    return s


def alternation(v, floor=1e-6):
    d = np.diff(v)
    flip = (d[:-1] * d[1:] < 0) & (np.abs(d[:-1]) > floor) & (np.abs(d[1:]) > floor)
    if not flip.any():
        return 0, 0.0
    return int(flip.sum()), float(np.max(np.minimum(np.abs(d[:-1]), np.abs(d[1:]))[flip]))


def run(name, fp, dx, parts, floor, fit, split, trial, start):
    s = make(name, fp, dx, parts)
    s.split_weight = split
    if trial is not None and trial.startswith("lag:"):
        if start is None:
            raise RuntimeError("no start")
        TM.attach(s, trial[4:])
        s._friction_fit, s._outlet_fit = fit, True
        try:
            h, sig, ok, passes = TM.solve_lagged(s, start[0].copy(), start[1].copy())
        finally:
            s._friction_fit, s._outlet_fit = None, False
        if not ok:
            raise RuntimeError("lagged solve did not converge (%d passes)" % passes)
        p = s._parts_two(h, sig, np.maximum(s.z_f - s.z_t, 0), s.b, s._Qn, s._Bn)
        return s, h, p["Qf"] / s._Qn, "%dp" % passes, None
    if trial is not None:
        TM.attach(s, trial)
    o = s.solve_flow(stability_floor=floor, friction_fit=fit, store=True)
    H = s.z_f - s.z_t
    if parts == "two":
        phi = o["floodplain_share"]
        it = s.last_flow_iterations
        st = (o["h"].copy(), s._sig.copy())
    else:
        W, y, A_c, R_c, K_c, A_f, R_f, K_f = s._flow(o["h"], H, s.b, s._Qn, s._Bn)
        phi, it, st = K_f / (K_c + K_f), "-", None
    return s, o["h"], phi, it, st


if __name__ == "__main__":
    print(__doc__)
    for name, fp in CASES:
        for dx in (100.0, 200.0, 1000.0):
            print("\n%s (%s), dx %g m" % (name, fp, dx))
            ref, start = None, None
            for tag, parts, floor, fit, split, trial in METHODS:
                t0 = time.time()
                try:
                    s, h, phi, it, st = run(name, fp, dx, parts, floor, fit, split, trial, start)
                except Exception as e:
                    print("  %-14s FAILED: %s" % (tag, str(e)[:90]), flush=True)
                    continue
                if tag == "div":
                    ref = h
                if tag in ("two-fit", "two-fit-split") and st is not None:
                    start = st
                H = s.z_f - s.z_t
                nf, af = alternation(phi)
                nh, ah = alternation(h - H)
                dif = np.max(np.abs(h - ref)) if ref is not None else np.nan
                print("  %-14s it %4s | max|h - div| %.3e | over banks at the last node %.4f | alternation:"
                      " phi %d (%.2e), depth %d (%.2e) | %.1f s" % (tag, it, dif, (h - H)[-1], nf, af, nh, ah,
                                                                   time.time() - t0), flush=True)
