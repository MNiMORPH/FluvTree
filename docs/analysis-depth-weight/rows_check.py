"""Check: the trial rows (trial_modal.py, "sbar.div") are the build's split_weight="fitted" rows with
friction_fit 10/3, at a perturbed state (h x 1.01, sigma x 0.97) of the light Y, normal flow and +1.0 m.
Run: PYTHONPATH=../../src:../analysis-two-flow:../analysis-split-weight python rows_check.py"""
import warnings, numpy as np
warnings.simplefilter("ignore")
import y_test as YT, trial_modal as TM
for rise in (None, 1.0):
    net, s = YT.setup("two", rise, None, "fitted")
    o = s.solve_flow(stability_floor=None, friction_fit=10/3, store=True)
    s._friction_fit, s._outlet_fit = 10/3, True
    G1 = s._energy_rows_two(s.z_t, s.z_f, o["h"] * 1.01, s._sig * 0.97, s.b)[0]
    TM.attach(s, "sbar.div"); s.split_weight = None
    G2 = s._energy_rows_two(s.z_t, s.z_f, o["h"] * 1.01, s._sig * 0.97, s.b)[0]
    print("rise", rise, "max |build - trial sbar.div| at a perturbed state: %.3e (max |G| %.3e)" % (np.abs(G1 - G2).max(), np.abs(G1).max()))
