"""
The split's relaxation length along F_backwater (tests/mixed_regime_cases.py; dx 200 m, plain floodplain),
two-flow solve (friction_fit None), to reconcile with "about 24 m on F_backwater" of
docs/analysis-two-flow/NOTES.md. At each node: lam_F (formula, the equal-slope split at the node's depth,
S the divided section's friction slope there) and lam_E (eigenvalue of the code's linearized rows about
that state, NOT uniform: the rows' S0 term does not enter the linearization). Also the decay per 200-m
cell of the discrete split mode with the weight 1/2: rho = (1 - r/2)/(1 + r/2), r = 200 / lam.
Run: PYTHONPATH=../../src:../../tests python fbackwater_lambda.py
"""
import warnings
import numpy as np
warnings.simplefilter("ignore")
import mixed_regime_cases as C

for fp in ("plain", "rough_debord"):
    s, x = C.solver(C.CASES["F_backwater"], 200.0, fp)
    s.flow_parts = "two"
    o = s.solve_flow(stability_floor=None, friction_fit=None, store=False)
    h, sig = o["h"], s._sig_trial
    Hp, b, B, Q = s.z_f - s.z_t, s.b, s._Bn, s._Qn
    g = s._geometry_two(h, Hp, b, B)
    Kt = g["K_c"] + g["K_f"]
    se = Q / Kt
    p = s._parts_two(h, se, Hp, b, Q, B)
    phi = p["Qf"] / Q
    uc, uf = p["Qc"] / (b * h), np.sqrt(g["g2"]) * se
    lamF = (phi * uc ** 2 + (1 - phi) * uf ** 2) / (2 * s.g * se ** 2)
    lamE = np.empty(h.size)
    for j in range(h.size):
        M = np.array([[p["dlc_dh"][j], p["dlc_ds"][j]], [p["dlf_dh"][j], p["dlf_ds"][j]]])
        N = np.array([[p["dSc_dh"][j], p["dSc_ds"][j]], [0.0, p["dSf_ds"][j]]])
        mu = np.sort(np.linalg.eigvals(-np.linalg.solve(M, N)).real)
        lamE[j] = -1.0 / mu[0]
    print("F_backwater, floodplain %s, iterations %d" % (fp, s.last_flow_iterations))
    print("%8s %7s %7s %8s %9s %9s %9s %8s" % ("x [m]", "y [m]", "phi", "S", "lam_F", "lam_E", "rho(200)", "phi_two"))
    for j in list(range(0, h.size, 10)) + [h.size - 1]:
        r = 200.0 / lamE[j]
        print("%8.0f %7.3f %7.4f %8.2e %9.3f %9.3f %9.3f %8.4f" % (x[j], h[j] - Hp[j], phi[j], se[j] ** 2, lamF[j],
              lamE[j], (1 - r / 2) / (1 + r / 2), o["floodplain_share"][j]))
