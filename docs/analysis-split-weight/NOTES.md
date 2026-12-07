# A friction weight for the split (two-flow option, split relaxation length)

STATUS: IN PROGRESS

Branch feature/split-weight (worktree ~/models/FluvTree-split-weight), from feature/dynamic-width at b5ca285.
AW's request (2026-12-07): "Attempt it with the derived relaxation length. Use a light Y test at a
tributary junction."

Plan: (1) verify the split's relaxation length lambda against the code's own rows; (2) build a friction
weight for the split, psi_s = psi(L / lambda), as an option off by default; (3) a light Y test at a
tributary junction against the divided channel (floor on and off) and two-flow at psi 1/2.

## Log (newest at the end)

- 2026-12-07: started. Read docs/analysis-two-flow/NOTES.md, `_fitted_psi`, `_fitted_pair`,
  `_energy_rows_two`, `_rows_two_system`, `_jacobian_two_system`.

## Step 1: the split's relaxation length (lambda_check.py, .out; fbackwater_lambda.py, .out)

Three ways on the gravel section of tests/mixed_regime_cases.py (channel 100 m, banks 0.5 m, valley
300 m, slope of in-bank Froude 0.3, S0 = 0.000797039), uniform flow at depth y over the banks:
- lam_F, the formula [phi u_c^2 + (1 - phi) u_f^2] / (2 g S) (= [phi Fr_c^2 h_c + (1 - phi) Fr_f^2 h_f] / (2 S));
- lam_E, the decay length of the split's eigenmode of the code's rows linearized about uniform flow
  in (h, sigma) (M y' = -N y from `_parts_two`'s exact derivatives);
- lam_M, MEASURED: a 400-node two-flow reach, cells lam_E / 20, a step of the valley from 150 to
  300 m at node 20, solve_flow(two, no floor, friction_fit None); per-cell decay rho of phi - phi_end
  below the step, inverted through the trapezoid's (1 - r/2) / (1 + r/2).

Pasted (Debord off; on is in the .out):

       y [m]   phi     lam_F      lam_E      lam_M    F/E - 1
       0.010  0.0028   0.1841     0.1911     0.1911  -3.66e-02
       0.030  0.0164   0.9025     0.9525     0.9523  -5.24e-02
       0.100  0.0917    4.931      5.264      5.263  -6.32e-02
       0.300  0.2806    19.65      20.46      20.45  -3.96e-02
       1.000  0.5043    75.82      76.57      76.55  -9.78e-03
       1.500  0.5532    120.3        121        121  -5.37e-03
       3.000  0.6074    274.3      274.8        nan  -1.80e-03   (the 400-node solve did not converge)

Debord on: F/E - 1 from -5.6e-02 (y 0.1 m) to -5.7e-05 (y 3 m); lam_M = lam_E to 4 digits.

Measurement: the split decays DOWNSTREAM at the linearized eigenvalue's length to 4 digits. The
formula is 0.2 to 6 % short of it (largest at y 0.03 to 0.1 m), because it holds the depth fixed when
the discharge moves between the parts (moving it changes the summed energy, so the depth moves too).
It is right in form. With the split at the equal-slope state of depth h, S cancels:

    lambda(h) = [phi (K_c / A_c)^2 + (1 - phi) (K_f / A_f)^2] / (2 g),  phi = K_f / (K_c + K_f),

a function of the section alone (Q and S out), zero in bank (phi = 0 and K_f / A_f = 0 there; it goes
to zero as y^(4/3) at the bank top).

RECONCILIATION with "about 24 m on F_backwater": F_backwater is NOT deep over its banks for most of its
length. With dx 200 m the two-flow solve gives y = 0.338 m over the banks from the head to 16 km (normal
flow) and 1.35 m only at the last node. lam_E there: 23.4 m (plain floodplain; lam_F 22.5 m), and 106 m
at the last node; rough+Debord 15.5 m and 51 m. So the 24 m is the uniform upper reach, as this formula
gives. The discrete split mode's ratio per 200-m cell with the weight 1/2 is -0.621 (plain) and -0.732
(rough+Debord): a departure of the split alternates in sign node to node there and loses only 38 % or
27 % of itself per cell (fbackwater_lambda.out).
