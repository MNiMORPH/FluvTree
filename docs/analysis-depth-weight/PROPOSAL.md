# The fitted depth weight in two flows (flow_parts="two"): a proposal

STATUS: COMPLETE (a proposal; trials only, nothing in src changed)

Branch design/depth-weight-two-flow (worktree ~/models/FluvTree-depth-weight), from feature/dynamic-width at 068913d.
AW's request (2026-12-07): "Send an agent to propose how to manage the fitted depth weight."
Nothing in src/ is changed on this branch. The trials are instance patches in this folder
(trial_modal.py for the flow solve, trial_evolve.py for evolve).

## The proposal in brief

1. r_h = L / lam_h with lam_h the DEPTH EIGENVALUE of the two-row system at the node's state (a closed
   form: the positive root of a quadratic in the node's own derivatives, below). In bank it is the
   divided channel's exact linearized backwater length, (1 - Fr^2) h_K / (kappa S); over the banks it falls
   steeply where the valley is wide against the channel (Beaver Creek: 42.84 m at 1 mm below the bank top,
   20.91 m at 1 mm above, 3.92 m at 1 cm above), which neither h / (kappa S) nor any mean depth of the
   parts follows.
2. The two weights combine through the MODAL projector: each reach's friction term, in slope space
   S = (S_c, S_f), is Psi S(up) + (I - Psi) S(down) with Psi = (1 - psi_s) I + (psi_h + psi_s - 1) P_h,
   P_h the projector onto the depth mode's slopes along the split mode's. The split-weight build is this
   with P_h = e w' (e = (1, 1), w the discharge shares: S_bar). The modal P_h, with psi_s from the split
   eigenvalue too, makes the cell's decay exact for both modes (linearized); S_bar is close on the gravel
   section and not near the bank top of a narrow channel in a wide valley.
3. The weights LAGGED: formed from the state at the start of a solve (in evolve: of each part; in the flow
   solve: passes, each Newton solve holding the weights of the last pass's state) and held. The exact
   lengths have a kink at the bank top, and Newton with state-dependent exact weights stalls on a node that
   sits there (every bankfull start does). Held weights make the rows smooth and the Jacobian free of
   weight terms. Any weight gives a consistent row, so lagging changes the truncation error only.
4. The mirrored floodplain weight (decision 3 of the two-flow notes) goes: the split's weight replaces it
   (measured: without the mirror L_Fr0.5_high fails at every dx; with the split's weight it is the divided
   channel to 2e-12 m).

## Step 1: the two modes (modes.py, .out; inbank.py, .out; reach_check.py, .out)

### Derivation
On a uniform bed the code's rows d(z_t + l_p)/dx = -S_p (p = c, f), linearized about the state (h, sigma),
are M y' = -N y with
    M = [[dl_c/dh, dl_c/dsigma], [dl_f/dh, dl_f/dsigma]],  N = [[dS_c/dh, dS_c/dsigma], [0, dS_f/dsigma]]
(`_parts_two`'s exact derivatives; dS_f/dh = 0 at sigma held). A mode y ~ exp(x / l) has det(l N + M) = 0:
    c0 l^2 + c1 l + c2 = 0,
    c0 = det N = (dS_c/dh)(dS_f/dsigma),
    c1 = (dl_c/dh)(dS_f/dsigma) + (dl_f/dsigma)(dS_c/dh) - (dl_f/dh)(dS_c/dsigma),
    c2 = det M = (dl_c/dh)(dl_f/dsigma) - (dl_c/dsigma)(dl_f/dh).
At uniform flow (sigma = S^(1/2), K = K_c + K_f, primes d/dh):
    dS_c/dh = -2 S K' / K_c,   dS_c/dsigma = -2 S^(1/2) K_f / K_c,   dS_f/dsigma = 2 S^(1/2),
    dl_c/dh = 1 - Fr_c^2 - u_c S^(1/2) K_f' / (g A_c),   dl_c/dsigma = -u_c K_f / (g A_c),
    dl_f/dh = 1 + (g2)' S / (2 g),   dl_f/dsigma = u_f^2 / (g S^(1/2)).
c0 < 0; with both parts subcritical c2 > 0, so one root is positive and one negative:
    lam_h = the positive root (the depth mode, decays UPSTREAM over lam_h),
    lam_s = minus the negative root (the split mode, decays DOWNSTREAM over lam_s).
Roots by q = -(c1 + sign(c1) sqrt(c1^2 - 4 c0 c2)) / 2, l = q / c0 and c2 / q (no cancellation, and
regular at c2 = 0). The slopes of each mode are N v, v the null vector of l N + M; P_h = e_h w_h' with
e_h the depth mode's slopes and w_h the row vector that is zero on the split mode's slopes and one on e_h.
IN BANK the floodplain is dry: dl_f/dsigma = dl_c/dsigma = dS_c/dsigma = 0, so c2 = 0, lam_s = 0 (psi_s = 1,
as the split-weight build has) and
    lam_h = -c1 / c0 = (dl_c/dh) / (-dS_c/dh) = (1 - Fr^2) h_K / (kappa S),  h_K = (5/3) K_c / K_c',
the divided channel's own linearized backwater length. h / (kappa S), what the code uses, is this with the
Froude number dropped and a wide channel's conveyance (h_K = h). With lam_s = 0, P_h = [[1, 0], [x, 0]]:
the channel row is the divided channel's for any psi_h, as now.

### Measured: the lengths (pasted from modes.out, inbank.out)
Gravel section (channel 100 m, banks 0.5 m, valley 300 m, S of in-bank Froude 0.3), Debord off:

      y [m]   lam_h   h/(kappa S)  lam_K   lam_s     lam_F     depth slopes c, f  S_bar of split / its S_c
     -0.010   171.5     184.4        -     0         0         (in bank)
      0.001   169.2     188.6      182.8   0.007091  0.00697   1.0000 1.0865      1.16e-01
      0.010   153.4     192        168.1   0.1911    0.1841    0.9997 1.1089      1.28e-01
      0.100   136.8     225.8      154.8   5.264     4.931     0.9857 1.1418      1.41e-01
      1.000   404.8     564.6      450.9   76.57     75.82     0.9622 1.0372      3.96e-02

Beaver Creek's section (sand; channel 15.04 m, banks 0.4274 m, valley 500 m, S 0.00238):

      y [m]   lam_h   h/(kappa S)  lam_K   lam_s     lam_F     depth slopes c, f  S_bar of split / its S_c
     -0.010   42.01     52.61        -     0         0         (in bank)
     -0.001   42.84     53.75        -     0         0         (in bank)
      0.001   20.91     54         34.49   0.0463    0.02987   0.9991 1.6791      4.66e-01
      0.003   10.47     54.25      25.13   0.3919    0.1741    0.9881 2.4561      6.31e-01
      0.010    3.92     55.13      16.23   4.493     1.17      0.8116 4.1718      7.76e-01
      0.030    5.226    57.65      12.41   11.86     5.504     0.5607 2.2769      5.74e-01
      0.100   12.56     66.48      17.23   20.31     17.02     0.5377 1.2291      1.94e-01
      1.000   93.08    179.9      128.1    89.53     89.23     0.8364 1.0092      9.93e-03

(y the depth over the banks, negative in bank; lam_K = h_K / (kappa S) with K = K_c + K_f, the divided
conveyance; lam_F the split's closed form of the split-weight build; "depth slopes" the depth mode's
change of (S_c, S_f) scaled to a discharge-weighted mean of 1, which S_bar takes as (1, 1); the last
column the S_bar of the split mode's slopes, which S_bar takes as 0.)

Measurement: (1) over the banks lam_h is shorter than h / (kappa S) by 1.1 to 1.65 times on the gravel
section and by 1.9 to 14 times on Beaver Creek, and it falls from its in-bank value within millimeters of
the bank top (Beaver: 42.84 m at 1 mm below, 20.91 m at 1 mm above; above the bank top 1/lam_h rises
about linearly with the depth over the banks, (1/lam_h - 1/42.9281 m) / y = 24.54, 24.07, 23.18 per m^2
at y 1, 3, 10 mm: a kink, not a cusp). (2) In bank
lam_h is (1 - Fr^2) h_K / (kappa S) to 4 digits; h / (kappa S) is 5 to 26 % longer. (3) The split's closed
form lam_F is 1 to 6 % short of lam_s on the gravel section and up to 3.8 times short on Beaver Creek
near the bank top. (4) The S_bar decomposition's two assumptions hold within 15 % on the gravel section;
on Beaver Creek near the bank top the depth mode moves the floodplain's slope up to 4.2 times the
channel's, and the split mode moves S_bar by up to 0.78 of its channel slope.
Interpretation (hypothesis): a valley 33 times the channel's width puts a great deal of conveyance on the
floodplain per millimeter of rise (K_f' grows as y^(2/3) times the floodplain's width), which shortens the
backwater and couples the modes. This is what the creek of the light Y is.

### Measured: the factor per cell (modes.py, linearized; reach_check.py, in solves)
Depth mode, factor per cell UPSTREAM (exact: exp(-L / lam_h)); Beaver Creek's section, pasted from
reach_check.out (solves on a 60-node uniform reach, normal flow y over the banks, base level 1 mm up; the
ratio d_j / d_j+1 settled above the outlet), modes.py's linearized prediction in brackets:

      y [m]  L [m]  exact      two-split (1/2)   two-fit-split (build)  S_bar, exact lengths   modal, exact lengths
      0.003   20    0.148      0.018 [0.018]     0.047 [0.0466]         0.144 [0.144]          0.148 [0.148]
      0.003  100    7.12e-05  -0.746 [-0.659]   -0.337 [-0.336]        -0.002 [-0.00188]       7.115e-05 [7.12e-05]
      0.010   20    0.00608   -0.644 [-0.666]   -0.602 [-0.594]        -0.115 [-0.115]         0.006 [0.00608]
      0.030  100    4.89e-09  -0.613 [-0.991]   -0.542 [-0.569]        -0.059 [-0.0591]        5.2e-09 (3rd node) [4.89e-09]
      0.100  100    0.000349  -0.601 [-0.643]   -0.373 [-0.376]        -0.023 [-0.0229]        0 [0.000349]

Measurement: the solves follow the linearized prediction to 2-3 digits wherever the ratio settles. With
the build's psi_h (h / (kappa S)) a depth departure over the banks of Beaver Creek ALTERNATES node to
node on 20- to 100-m cells, losing only 40 to 66 % per cell; the divided channel with friction_fit 10/3
alternates too (-0.17 to -0.72) and does not converge without its floor at y 1 and 3 cm on 20-m cells.
With the S_bar decomposition and the exact lengths it still alternates, weakly (-0.002 to -0.115). The
modal projector with the exact lengths gives the exact factor. On the gravel section every fitted form is
monotone on cells up to 200 m (modes.out); on 1000-m cells the build's alternates (-0.015 to -0.09) and
the modal is exact.

## Step 2: the light Y, flow alone (y_trial.py, .out)

The Beaver Y of y_test.py (cells 100 m), solve_flow, base level at normal flow and +0.1, +0.5, +1.0 m.
Methods as in y_trial.py's header; "lag modal" is the proposal (modal projector, eigenvalue lengths,
weights lagged, passes from the build's two-fit-split solution).
Pasted (y_trial.out):
- psi_h 1/2 ALTERNATES in the creek, nodes 5-8, divided and two flows alike. At +0.1 m, depth over the
  banks: div-1/2 +6.3e-05, -8.2e-04, +1.7e-03, -1.5e-02 m, phi 1.3e-05, 0, 3.3e-03, 0; two-split-1/2
  +3.7e-05, -4.8e-04, +1.3e-03, -1.3e-02 m. At +1.0 m: div-1/2 +0.0055, -0.0339, +0.0298, +0.2299 m.
- Every fitted method (div, two-fit, two-fit-split, the trials) is monotone at nodes 5-8 at normal flow,
  +0.1 and +0.5 m (one exception, the state-dependent S_bar trial at +0.5 m, 1.4e-05 m); at +1.0 m all of
  them, the divided channel included, have one dip at node 6 (div: -0.0009, -0.0233, +0.0311, +0.2297 m),
  the backwater's drawdown, not an odd-even mode.
- The creek's water surface at node 8 less the divided channel's (div): two-fit-split 1.7, 2.6, 12.9,
  4.1 mm; lag modal 4.0, 7.1, 19.9, 2.9 mm (normal, +0.1, +0.5, +1.0 m). phi at node 9, +1.0 m: div 0.916,
  two-fit (mirror) 2.71, two-fit-split 0.836, lag modal 0.847.
- Convergence. Lag modal: 17, 18, 10, 17 passes. The same rows with state-dependent weights (T modal)
  do NOT converge at normal flow, +0.1 or +1.0 m (200 iterations); T sbar.K and T sbar not at normal
  flow. Where both converge the lagged and the state-dependent solutions are the same (T sbar.K and
  lag sbar.K at +0.1, +0.5, +1.0 m; T modal and lag modal at +0.5 m, to the printed digits).
  Diagnosis (diag in this session, Y at normal flow): the Y starts with every node at its bank top
  (depth over the banks 0 to 2e-16 m); the first Newton step does not move it (|G| 2.6e-02 to 2.9e-02 at
  the tributaries' last nodes). Started from the build's solution, T modal converges in 3 iterations. On
  the 1-cm, 100-m reach of reach_check.py the state-dependent trial drives the node above the outlet's to
  2.8e-06 m below its bank top and stops there with |G| 1.2e-02 (sbar) and 5.7e-02 (modal).
Measurement: on the light Y the creek's alternation is the depth weight's 1/2, and every fitted depth
weight removes it in the flow solve, the build's included; the Y does not separate the fitted forms (its
creek is in bank above node 9 at every level but +1.0 m). The state-dependent exact lengths fail to
converge from bankfull; lagged, they converge everywhere.

## Step 3: the fixed-channel cases; the mirror (fixed_cases.py, .out)

F_backwater (plain; rough_debord), F_banks_fall (plain), L_Fr0.5_high (in bank: the case the two-flow
notes name as failing without the mirror), dx 100, 200, 1000 m. "two-nomirror" is the build's fitted
psi_h on both rows (decision 3 undone). Pasted (fixed_cases.out); alternation as "sign changes (largest)"
of phi along the reach:

      case, dx            div (fit)      two-fit (mirror)  two-nomirror     two-fit-split   lag modal
      F_backwater 100     0              0                 0                0               0
      F_backwater 1000    4 (1.9e-03)    5 (4.9e-03)       3 (1.6e-03)      4 (1.8e-03)     0
      F_bw rough 1000     2 (2.9e-04)    4 (1.9e-03)       2 (2.2e-04)      2 (2.4e-04)     0
      F_banks_fall 100    0              7 (2.2e-03)       8 (3.2e-03)      0               0
      F_banks_fall 200    0              14 (1.6e-03)      31 (7.5e-03)     0               0
      F_banks_fall 1000   0              7 (3.6e-02)       FAILED           0               0
      L_Fr0.5_high, all   in bank        = div to 3e-10 m  FAILED (all dx)  = div to 2e-12 m  differs 8e-05 to 2.1e-03 m

- max |h - h(div)| at dx 100 and 200 m (F_backwater plain): two-fit 6.4e-04, 2.0e-04; two-fit-split
  9.0e-04, 9.3e-04; lag modal 1.01e-03, 1.46e-03 m. F_banks_fall: all two-flow methods 2.0e-03 to 2.4e-03 m
  at dx 100, 200.
- lag modal converges on every case and dx, in 3 to 10 passes; lag sbar.K likewise (1 to 9).
- In bank (L_Fr0.5_high) lag modal is NOT the divided channel with friction_fit 10/3: its lam_h there is
  the exact (1 - Fr^2) h_K / (kappa S), not h / (kappa S). Its depth does not
  alternate at dx 1000 m (0 sign changes against div's 2, 8.3e-05 m).
Measurement: the mirror is needed WITHOUT the split's weight (no mirror: L_Fr0.5_high fails at every dx,
F_banks_fall at 1000 m, and alternates 8 to 31 times at 100 and 200 m), and NOT with it (two-fit-split
converges everywhere, in bank equal to the divided channel). F_backwater itself converges without the mirror
at every dx tried. On 1000-m cells the build's fitted forms alternate along F_backwater as the divided
channel does; the modal lagged form does not.

## Step 3b: the lagged weights from the solver's own start (lag_from_start.py, .out; two_roots.py, .out)

The lagged trials above started from the build's two-fit-split solution. From the start the build's
solve_flow uses (the depths as they stand, sigma of `_sigma_start`), pasted:
- lag modal converges on all 12 (the light Y at four levels; the four fixed cases at dx 200, 1000 m), in 4
  to 27 passes (from the build's solution: 3 to 18), to the same depths within 7.7e-10 m, EXCEPT the light
  Y at +0.5 m: 1.55e-02 m apart at node 8.
- lag sbar.K converges on all 12 in 4 to 11 passes, to the same depths within 5.4e-10 m everywhere.
The two modal answers at +0.5 m (two_roots.out) both hold the state-dependent modal rows (max |G| 4.2e-09
and 3.5e-10): node 8 over its banks by +1.0455e-02 m with phi 0.0531 (from the solver's start), or in bank
by -5.0615e-03 m with phi 0 (from the build's solution). The divided channel and the build put node 8 in
bank (-2.49e-02 and -1.21e-02 m).
Measurement: with the exact lengths the discrete rows have two solutions here, one on each side of node 8's
bank top. Interpretation (hypothesis): the weight jumps across the bank top on 100-m cells (r_h from 2.3 to
25.5 within a centimeter at Beaver's section: psi_h from 0.679 to 0.961 by `_fitted_psi`, lam_h 42.93 and
3.92 m over 100 m), so a node
can satisfy its row in bank with one weight and over the banks with the other.

## Step 4: evolve (trial_evolve.py, trial_evolve_state.py; y_evolve_trial.py, y_evolve_state.py; checks)

### What evolve needs, and what the divided channel does there now
The divided channel in evolve (`_system`, friction_fit set on the solver; evolve's default is None) forms
psi per reach from the trial state (`_fitted_weight(s, h)`: h and the section's friction slope S of both
ends) and enters it in the Jacobian through the weight: q = -L (S(up) - S(down)) d psi / d rho times
c_u (S dh - h dS) of each end, with dS the section's partials BY "h" AND "H" WITH THE WIDTH FOLLOWING
(`_section_with_partials`). So the weight couples the energy rows to z_t and z_f through the bank height
and the width; the bed-material rows do not see it.
Two ways for two flows:
(a) STATE-DEPENDENT (the smallest step; the build's form: S_bar, psi_h of h / (kappa S), psi_s of
    lambda's closed form). Trial trial_evolve_state.py. Its terms: the split-weight build's
    `_jacobian_two_split` with psi_h per reach in kb, plus through psi_h
        q_h = -w L (S_bar(up) - S_bar(down)) d psi_h / d rho,  times c_u (S d_h - h dS/dk)(up), c_d (...)(down),
    k in h, H, sigma (S, the divided section's slope, does not depend on sigma: its partial is zero), the
    width following, exactly as the divided channel writes them. Checks (evolve_state_check.out, pasted):
    its reach rows equal the flow solve's (split_weight "fitted", friction_fit 10/3) at the same state, max
    difference 0.000e+00; coupled Jacobian against central differences 6.151e-07 of its largest entry;
    with psi_h's derivative left out 9.756e-03 (the check bites).
(b) LAGGED (the proposal; any weights: modal, S_bar): Psi per reach formed ONCE per Newton solve, from the
    state at its start, and held. The rows' Jacobian is the constant-weight one with a 2x2 Psi per reach
    in place of the scalar 1/2: no terms through the weights, nothing through H or the width. Trial
    trial_evolve.py. Checks (y_evolve_check.out, pasted): with Psi = I/2 the coupled residual is the
    build's to 5.551e-17; the modal trial's coupled Jacobian against central differences 8.751e-07 of its
    largest entry (the build's own: 7.5e-07 in the split-weight notes).
The coupled bed rows are untouched in both: the weights enter the energy rows alone.

### Measured: the light Y evolve (y_evolve_trial.out, y_evolve_state.out)

3 steps of 1 yr, width mode "dynamic", no floor. Pasted (parts per step; failed solves per step; wall):

      base level  method                      parts        failed       wall      creek over banks at 3 yr, nodes 5-9 [m]
      normal      div-fit (fit 10/3)          10, 7, 59    10, 6, 57    131.7 s   0.0372 0.0469 0.0346 -0.4686 -0.3183
      normal      div (fit None)              28, 2, 2     25, 0, 0      47.5 s   0.0302 0.0294 -0.2219 -0.2208 -0.2246
      normal      two-split (build, psi_h 1/2) 7, 8, 3     7, 8, 0       98.3 s   0.0269 -0.1363 -0.1287 -0.1111 -0.1122
      normal      lag modal                   28, 3, 8     28, 1, 8     152.6 s   0.0254 -0.9942 -0.7916 -0.5835 -0.3838
      normal      lag sbar.K                  10, 3, 5     8, 1, 5       63.6 s   0.0282 -0.5015 -0.2872 -0.0803 0.04
      normal      state fit (build form)      17, 35, 32   16, 35, 33  1087.3 s   0.0262 -0.9788 -0.7717 -0.58 -0.3635
      +0.5 m      div-fit                     1, 5, 2      0, 1, 0        4.9 s
      +0.5 m      div                         1, 1, 1      0, 0, 0        3.6 s
      +0.5 m      two-split                   14, then step 2 STALLED (100 parts)       180.6 s
      +0.5 m      lag modal                   5, then step 2 STALLED                     44.2 s
      +0.5 m      lag sbar.K                  12, then step 2 STALLED                    60.4 s
      +0.5 m      state fit                   13, then step 2 STALLED                    81.9 s

No channel was born or erased in any two-flow run (div: one erased in year 3). phi along the creek's nodes
5-8 does not alternate at 3 yr in any run from normal flow. (state fit ran alongside y_evolve_trial.py's
last runs, so its wall time is inflated by an unknown part; its part counts are not.)
Measurement: every fitted depth weight runs the 3 years from normal flow; the state-dependent build form
needs 84 parts against 39 lagged modal and 18 lagged sbar.K (18 for the build at psi_h 1/2). From +0.5 m
every two-flow form stalls in step 2, the build at 1/2 included: the stall is not the depth weight's
(the open item of the two-flow and split-weight notes). The lagged modal and the state-dependent build
form end with nearly the same creek (node 6: -0.9942 and -0.9788 m below its banks); the runs part ways
within the creek by up to 0.86 m in depth below the banks at node 6, so 3 years from bankfull do not rank the
forms by accuracy.

## Decisions for AW (each a proposal, stated once)

1. THE DEPTH LENGTH. (A) the depth eigenvalue lam_h of the two-row system (proposed): exact in bank and
   over the banks, linearized; cost: a kink at the bank top (it needs decision 3's lagging), and on the
   light Y at +0.5 m two discrete solutions (step 3b). (B) h / (kappa S), the build: smooth, cheap,
   state-dependent with an exact Jacobian; cost: 1.9 to 14 times too long over the banks of a narrow
   channel in a wide valley, so over-bank departures alternate on long cells (Beaver: -0.34 to -0.60 per
   cell). (C) h_K / (kappa S) with the divided conveyance: between the two (-0.07 to -0.45 on Beaver), the
   same kink as (A), the same solution from both starts in all 12 cases tried (step 3b). kappa has no role in (A).
2. HOW THE WEIGHTS COMBINE. (A) the modal projector P_h (proposed with 1A; exact for both modes); (B) the
   split-weight build's S_bar (e w'): exact only where the depth mode moves both parts' slopes alike and
   the split leaves S_bar alone (within 15 % on the gravel section; Beaver near the bank top up to 4.2
   times and 0.78 off); with exact lengths it still alternates, -0.002 to -0.115 per cell. psi_s from the
   split eigenvalue goes with (A); the closed form lambda (up to 3.8 times short on Beaver) can stay with (B).
3. STATE-DEPENDENT OR LAGGED. Lagged weights (proposed with 1A, 1C): smooth rows, no Jacobian terms, any
   weight; the flow solve becomes passes (4 to 27 Newton solves from the solver's start; 1 for the build);
   in evolve one Psi per part, from its start. State-dependent: what the divided channel and the build do;
   needed for (B) only if exactness of the converged state at its own weights is wanted in evolve.
4. THE MIRROR goes with the split's weight on (measured: needed without it, not with it). Proposed: with
   two flows a fitted depth weight always carries the split's weight (friction_fit with flow_parts="two"
   implies split_weight="fitted"; the mirrored path is removed), since two-fit (mirror) alternates on
   F_banks_fall (7 to 14 sign changes) and puts 2.71 times the creek's discharge on its floodplain at +1.0 m.
5. IN BANK the depth eigenvalue is (1 - Fr^2) h_K / (kappa S), not h / (kappa S): with (A), two flows in
   bank are no longer the divided channel with friction_fit 10/3 (L_Fr0.5_high: 8e-05 to 2.1e-03 m apart),
   and the test "in bank, the divided channel's depths to 1e-10 m" holds only against a divided channel
   given the same length. Options: accept and change that test's reference; or give the divided channel
   the exact in-bank length too (a change to its fitted weight, which is solve_flow's default: not
   bit-identical); or keep h / (kappa S) in bank and the eigenvalue over the banks (a jump in psi_h at the
   bank top: 53.75 against 20.91 m on Beaver).
6. The option as a class attribute for now (the split-weight build's choice): e.g. s.depth_weight =
   "modal" (or friction_fit="modal"), a keyword at the merge.

## Build plan (with tests), for the proposed form (1A, 2A, 3 lagged, 4)

Each step one commit; defaults bit-identical (the split-weight notes' default_hash.py, hash 95bc634e...);
the suite passing.
1. `_modes_two(p)`: lam_h, lam_s, P_h per node, vectorized (trial_modal.node_modes). Tests: against
   numpy's eigen-decomposition of -M^-1 N at uniform states (gravel plain and Debord, Beaver) to 1e-10;
   in bank lam_h = (1 - Fr^2) h_K / (kappa S) and lam_s = 0 to 1e-10; P_h a projector (P^2 = P, P e_h =
   e_h, P d = 0) to 1e-12.
2. The weights of a reach from a held state: psi_h, psi_s by `_split_pair`'s harmonic form, Psi =
   (1 - psi_s) I + (psi_h + psi_s - 1) (P_h(up) + P_h(down)) / 2. Test: rows at Psi = I/2 are the build's
   rows at 1/2 to the bit (flow solve and coupled system; measured 5.6e-17 for the trials).
3. Flow solve (`_energy_rows_two`, `_flow_once_two`, `_flow_only`, solve_flow): the rows with Psi, and
   passes (weights from the last pass's state; at most N passes, N a proposal for AW; converged when the
   depths move less than tol). Tests, each shown to bite: (a) the depth mode on a uniform reach of Beaver's
   section, y 1 cm, L 20 m: factor per cell upstream within 5 % of exp(-L / lam_h) = 0.00608 (bites with
   psi_h of h / (kappa S): -0.60); (b) the split mode below a valley step (test_split_weight's reach):
   0 < ratio < 1e-2 (bites with psi_s 1/2); (c) the Jacobian of the rows at held Psi against central
   differences, 1e-6; (d) in bank: the channel row's depths equal a divided solve given the same length
   (decision 5), 1e-10 m; (e) the light Y at four levels and the fixed cases converge from the solver's
   start; (f) the light Y at +0.5 m: a test that pins which solution is returned, or decision 1 revisited.
4. Evolve (`_newton`, `_rows_two_system`, `_jacobian_two_system`): Psi formed in `_newton` from the
   accepted state, held; the refusal of friction_fit with two flows lifted for the option. Tests: rows at
   Psi = I/2 the build's to the bit; coupled Jacobian against central differences 1e-5 (measured 8.75e-07);
   the light Y evolve 3 steps from normal flow runs (numbers in step 4).
5. Decision 4: friction_fit with two flows carries the split's weight; the mirrored path out; the two-flow
   notes' decision 3 reframed; the stability note gains the two-row modes (the derivation above).

For the smallest step instead (1B, 2B, state-dependent): trial_evolve_state.py as it stands is the build
(rows equal to the flow solve's, Jacobian 6.2e-07, a bite test 9.8e-03); its tests as the split-weight
build's, plus the light Y evolve.

## Log (newest at the end)

- 2026-12-07: started. Read the two-flow and split-weight notes and the solver's two-flow rows.
- modes.py: the two modes and the per-cell factors of each weighting (step 1). inbank.py: the in-bank limit.
- reach_check.py: the depth mode's factor measured in solves agrees with modes.py to 2-3 digits.
- trial_modal.py: trial rows; reproduce the build's split_weight="fitted" rows to 5.6e-17 (rows_check.py,
  .out). State-dependent exact lengths stall at the bank top; lagged weights converge (y_trial.py).
- fixed_cases.py: the four fixed-channel cases at dx 100, 200, 1000 m.
- trial_evolve.py: the lagged weights in evolve; checks in y_evolve_check.out.
