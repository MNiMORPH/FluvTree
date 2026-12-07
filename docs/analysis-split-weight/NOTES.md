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

## Step 2: the split's weight (BUILT, commit 3adb92f; option `split_weight`, off by default)

As built (src/fluvtree/solvers/evolving_channel.py, `_split_length`, `_split_pair`, `_mean_slope_two`,
the rows of `_energy_rows_two` and `_rows_two_system`, `_jacobian_two_split`):
- Each part's friction term of a reach (channel row owned by the upper node, floodplain row by the lower)
  is written as a depth mode plus a split mode, per node S_p = S_bar + (S_p - S_bar), with
  S_bar = (Q_c S_c + Q_f S_f) / Q the discharge-weighted mean slope (the component along equal changes of
  both slopes; moving discharge between the parts at a held depth leaves it unchanged to first order):
      (1 - psi_s) S_p(up) + psi_s S_p(down) + (psi_h + psi_s - 1) (S_bar(up) - S_bar(down)).
  psi_h: the depth's weight as today (1/2, or the fitted weight in solve_flow with friction_fit).
  psi_s = `_fitted_psi(rho)` on the LOWER node (the split's departure decays downstream, mirror of the
  backwater), rho = 2 lam_u lam_d / ((lam_u + lam_d) L), lam from step 1's closed form (a function of
  the section at the depth alone; its derivative in h is exact).
- At psi_h = psi_s = 1/2 the rows are the rows as built, to the bit (test). In bank lam = 0, psi_s = 1,
  S_bar = S_c: the channel row is the divided channel's for any psi_s (test).
- With split_weight on, the mirrored floodplain weight of the build (1 - psi_h on the upper node,
  decision 3 of the two-flow notes) is replaced: the split takes psi_s on the lower node, which is what
  the mirror approximated (a long reach takes the lower node's slope for the split) with the split's own
  length in place of the backwater's.
- Both lams zero (in bank at both ends): rho = 0, psi_s = 1; the factors d rho / d lam are bounded there
  (taken at 1 / (2 L)) and multiply d lam / dh = 0, so the Jacobian has no 0/0.
- PROPOSAL: the option is a class attribute set on the solver (`s.split_weight = "fitted"`), not a
  constructor keyword, so that this branch does not touch __init__'s signature, which other branches
  edit now. A keyword at the merge.
- Jacobian against central differences (flow alone: F_banks_fall, F_backwater rough+Debord,
  F_uniform_steeper Debord, the Beaver Y; fit None and 10/3): within 1.3e-9 of max |J|. Coupled system
  (Beaver Y): 7.5e-7 of max |J|; with d psi_s / d rho left out 1.9e-3.
- A first version failed the Jacobian check on F_backwater with fit 10/3 (0.33): my names ps, dps were
  overwritten by the outlet's fitted-weight branch of `_energy_rows_two`, which uses the same names.
  Renamed (pss, dpss).

## Step 3a: the split mode on coarse cells (split_step.py, .out)

The reach of step 1, 40 nodes 100 m apart, valley step at node 20, friction_fit None. Departure
d = phi - phi_end at nodes 20, 21, ...; d21/d20 (pasted, Debord off):

      y [m]  lam_E [m]  r      trapezoid  exp(-r)    psi 1/2: d21/d20   split weight: d21/d20
      0.03    0.952    105.0   -0.9626   2.5e-46      -0.4325            0.0004
      0.10    5.264     19.0   -0.8095   5.6e-09      -0.7740            0.0026
      0.30   20.457      4.89  -0.4193   7.5e-03      -0.4050            0.0144
      1.00   76.566      1.31   0.2099   2.709e-01     0.2193            0.2791

Measurement: with the weight 1/2 the split alternates in sign node to node wherever the cells are longer
than 2 lam, and loses only 23 to 60 % per cell; with the split's weight it decays without a change of
sign, by 70 to 2500 times per cell on the long cells, and at r 1.3 by 0.279 against exp(-r) 0.271.
It is not exp(-r) on the long cells (0.0144 against 0.0075 at r 4.9): the two modes as written are the
linearized eigenvectors only approximately (and lam_F is 4 % short of lam_E there). Debord on: the same
pattern (split_step.out).

## Step 3b: the light Y, flow alone (y_test.py flow; y_flow.out)

The Beaver Y (beaver_y.py of the two-flow notes: larger tributary nodes 0-4, Beaver Creek 6 % of the
trunk nodes 5-9, trunk 10-14, cells 100 m, sand), base level at normal flow and raised 0.1, 0.5, 1.0 m.
Every method converged at every level (two-flow iterations 4 to 13). Pasted, node 9 (the creek's last
node) and the creek's water-surface rise at nodes 8, 9 against normal flow:

      level  method          phi at 9   rise 8 / 9 [m]
      +0.5   div (fit)        0.5641    -0.0185 / 0.0629
             div-1/2          0.5668    -0.0324 / 0.0667
             two-1/2          0.2577    -0.0074 / 0.0835
             two-split        0.4048    -0.0174 / 0.0736
             two-fit          0.7382    -0.0228 / 0.0638
             two-fit-split    0.4137    -0.0073 / 0.0695
      +1.0   div (fit)        0.9161     0.2361 / 0.4574
             div-1/2          0.9161     0.2359 / 0.4608
             two-1/2          2.9699     0.1360 / 0.3606
             two-split        0.835      0.2389 / 0.4645
             two-fit          2.7128     0.1687 / 0.3908
             two-fit-split    0.836      0.2386 / 0.4612

Measurement: at +1.0 m, without the split's weight, the creek's last node carries on its floodplain
2.97 (psi 1/2) or 2.71 (fitted, mirrored) times the creek's discharge: its channel runs upstream. With
the split's weight phi is 0.835 and the creek's water surface follows the divided channel's (both with
psi_h 1/2): largest difference at nodes 5-9 5.7 mm, against 101 mm with the weight 1/2; the channel's
discharge at node 9 is +0.978 m3/s with the split's weight and -11.68 m3/s without (test). The divided channel needs no floor here: floor 0.1 and none give the
same depths at every level.
ALTERNATION in the creek (nodes 5-8, near the bank top): present with psi_h = 1/2 in BOTH the divided
channel (div-1/2: phi 0.0, 0.0, 3.3e-3, 0.0 at +0.1 m; the depth over the banks +6e-5, -8e-4, +1.7e-3,
-1.5e-2) and two flows, with or without the split's weight; absent with the fitted depth weight (div,
two-fit, two-fit-split: 0 at every level). So the alternation at this Y is the depth's (hypothesis, from the divided run's depths below the banks at normal flow, -1.9e-6, -2.8e-5, -3.9e-4,
-6.4e-3 m at nodes 5-8, a ratio of 14 per cell: the creek's drawdown toward the junction decays upstream
over about 38 m against 100-m cells, where the trapezoid's ratio is negative), carried into phi as a node going over and under its banks; the split's weight does
not touch it and is not meant to. The trunk and the larger tributary do not alternate under any method.

## Defaults unchanged (default_hash.py)
Suite with the build in (commit 3adb92f): 708 passed, 0 failed (639 s, 4 workers). A hash of default runs
(solve_flow on F_banks_fall and L_Fr0.95_high at dx 50 m, default floor and fit; 3 one-year evolve steps of
the Beaver Y, divided; two-flow solve_flow on F_backwater rough+Debord, fit None and 10/3; 2 one-year
two-flow evolve steps of the Beaver Y) is the same at b5ca285 and on this branch:
95bc634e74c07fff326eec1e2d5bf388932e69485ba092fe84bb34e323bb7375.
