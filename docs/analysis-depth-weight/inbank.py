"""
The depth mode's length IN BANK (depth y below the bank top), from the two-row system (trial_modal.node_modes:
with the floodplain dry, c2 = det M = 0 and lam_h = -c1 / c0 = dl_c/dh / (-dS_c/dh), the divided channel's own
linearized backwater length), against the build's h / (kappa S) and the closed form (1 - Fr^2) h_K / (kappa S),
h_K = (5/3) K_c / K_c'. Uniform flow at depth H - y; sections of modes.py.
Run: PYTHONPATH=../../src:../../tests:../analysis-two-flow:. python inbank.py
"""
import numpy as np
import modes as MD
import trial_modal as TM

one = MD.one
print(__doc__)
for name, make in (("gravel", lambda: MD.gravel(False)), ("Beaver Creek", MD.beaver)):
    s, H, b, Bv, S0 = make()
    print("%s:" % name)
    for y in (0.3, 0.1, 0.01, 0.001):
        h = H - y
        g = s._geometry_two(one(h), one(H), one(b), one(Bv))
        Q = g["K_c"] * np.sqrt(S0)
        p = s._parts_two(one(h), one(np.sqrt(S0)), one(H), one(b), Q, one(Bv))
        lh = TM.node_modes(p)[0][0]
        Fr2 = (Q[0] / (b * h)) ** 2 / (s.g * h)
        hK = (5.0 / 3.0) * g["K_c"][0] / g["dK_c"][0]
        print("  %.3f m below the banks: lam_h %.4g m, h/(kappa S) %.4g m, (1 - Fr^2) h_K/(kappa S) %.4g m, Fr %.3f" % (
            y, lh, h / (MD.KAPPA * S0), (1 - Fr2) * hK / (MD.KAPPA * S0), np.sqrt(Fr2)))

# the kink at the bank top: 1/lam_h above the bank top, less its in-bank limit, per m of depth over the banks
s, H, b, Bv, S0 = MD.beaver()
def lam_h(h):
    g = s._geometry_two(one(h), one(H), one(b), one(Bv))
    Q = (g["K_c"] + g["K_f"]) * np.sqrt(S0)
    return TM.node_modes(s._parts_two(one(h), one(np.sqrt(S0)), one(H), one(b), Q, one(Bv)))[0][0]
l0 = lam_h(H - 1e-9)
print("Beaver Creek: lam_h at 1e-9 m below the bank top %.4f m" % l0)
for y in (0.001, 0.003, 0.01):
    print("  y %.3f m: (1/lam_h - 1/lam_h(bank top)) / y = %.4g per m^2" % (y, (1 / lam_h(H + y) - 1 / l0) / y))
