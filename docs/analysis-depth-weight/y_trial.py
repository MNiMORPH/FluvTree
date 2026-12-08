"""
Step 2: the light Y (docs/analysis-split-weight/y_test.py: the Beaver Y, cells 100 m, sand), flow alone
(solve_flow), base level at normal flow and raised 0.1, 0.5, 1.0 m. Methods:
  div            divided channel, no floor, friction_fit 10/3 (the reference)
  two-fit        two flows, friction_fit 10/3, the floodplain row's weight mirrored (the build)
  two-fit-split  two flows, friction_fit 10/3, split_weight "fitted" (the build: S_bar, psi_h of h/(kappa S))
  T sbar.div     the trial rows set to the build's two-fit-split (a check of the trial's rows)
  T sbar.K       the trial: S_bar, psi_h of h_K/(kappa S), psi_s of lambda's closed form
  T sbar         the trial: S_bar, psi_h and psi_s of the two-row eigenvalues
  T modal        the trial: the modal projector, psi_h and psi_s of the eigenvalues
(trial rows: trial_modal.py; Jacobian by central differences.) Printed: iterations; depth over the banks
at the creek's nodes 5-9; phi at the creek; ALTERNATION (y_test.py's measure: the largest min(|d_j|,
|d_j+1|) over sign changes of successive differences) of the depth over the banks and of phi along the
creek; the creek's water surface less the divided channel's (div) at nodes 5-9. The alternation is measured on
nodes 5-8 (node 9 sits at the junction, where the trunk's level lifts it: not an alternation).
  lag sbar.K, lag sbar, lag modal: the trial's weights LAGGED (formed from the last pass's state, held
  through each Newton solve; passes until the depths move by less than 1e-9 m), started from two-fit-split's
  solution. "it" is then the number of passes.
Run: PYTHONPATH=../../src:../analysis-two-flow:../analysis-split-weight python y_trial.py
"""
import sys, warnings
import numpy as np
warnings.simplefilter("ignore")
import y_test as YT
import trial_modal as TM

METHODS = (("div", "divided", 10 / 3, None, None), ("div-1/2", "divided", None, None, None),
           ("two-split-1/2", "two", None, "fitted", None), ("two-fit", "two", 10 / 3, None, None),
           ("two-fit-split", "two", 10 / 3, "fitted", None), ("T sbar.div", "two", 10 / 3, None, "sbar.div"),
           ("T sbar.K", "two", 10 / 3, None, "sbar.K"), ("T sbar", "two", 10 / 3, None, "sbar"),
           ("T modal", "two", 10 / 3, None, "modal"), ("lag sbar.K", "two", 10 / 3, None, "lag:sbar.K"),
           ("lag sbar", "two", 10 / 3, None, "lag:sbar"), ("lag modal", "two", 10 / 3, None, "lag:modal"))
ALT = slice(5, 9)       # the creek above its last node (the junction's node 9 is left out of the measure)
CREEK = slice(5, 10)


def run(parts, fit, split, trial, rise):
    net, s = YT.setup(parts, rise, None, split)
    if trial is not None and trial.startswith("lag:"):
        # lagged weights: started from the build's two-fit-split solution, Picard on the weights
        s.split_weight = "fitted"
        o = s.solve_flow(stability_floor=None, friction_fit=fit, store=True)
        TM.attach(s, trial[4:])
        s.split_weight = None
        s._friction_fit, s._outlet_fit = fit, True
        try:
            h, sig, ok, passes = TM.solve_lagged(s, o["h"].copy(), s._sig.copy())
        finally:
            s._friction_fit, s._outlet_fit = None, False
        if not ok:
            raise RuntimeError("lagged solve did not converge (%d passes)" % passes)
        s.last_flow_iterations = "%dp" % passes
        p = s._parts_two(h, sig, np.maximum(s.z_f - s.z_t, 0), s.b, s._Qn, s._Bn)
        return s, dict(h=h, water_surface=s.z_t + h, floodplain_share=p["Qf"] / s._Qn)
    if trial is not None:
        TM.attach(s, trial)
    o = s.solve_flow(stability_floor=None, friction_fit=fit, store=False)
    return s, o


if __name__ == "__main__":
    print(__doc__)
    for rise in (None, 0.1, 0.5, 1.0):
        print("\nwater level at base level:", "normal flow" if rise is None else "+%.1f m" % rise)
        ref = None
        for tag, parts, fit, split, trial in METHODS:
            try:
                s, o = run(parts, fit, split, trial, rise)
            except RuntimeError as e:
                print("  %-14s FAILED: %s" % (tag, str(e)[:100]))
                continue
            H = s.z_f - s.z_t
            over = (o["h"] - H)[CREEK]
            phi = YT.phi_of(s, o)[CREEK]
            ws = o["water_surface"][CREEK]
            if ref is None:
                ref = ws
            it = s.last_flow_iterations if parts == "two" else "-"
            print("  %-14s it %3s | over banks 5-9 %s | phi %s" % (
                tag, it, np.array2string(over, precision=4, max_line_width=200),
                np.array2string(phi, precision=4, max_line_width=200)))
            print("  %14s alternation: over banks %.2e, phi %.2e | ws - div [m] %s" % (
                "", YT.alternation(over[:4]), YT.alternation(phi[:4]),
                np.array2string(ws - ref, precision=4, max_line_width=200)), flush=True)
