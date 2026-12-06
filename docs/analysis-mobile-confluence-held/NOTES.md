# A proper mobile gravel confluence at a held width (2026-12-06, agent on branch analysis/mobile-confluence)

STATUS: COMPLETE (2026-12-06)

Question: does a mobile gravel confluence (beds moving everywhere at the start, each head supplied
the load its own channel carries, normal flow at base level, subcritical) run at a held width
(`width="fixed"`) on 1000-, 100- and 10-m cells? AW's prediction, to be tested: "Build it and it
will error out."

Scripts and their outputs are beside this file. Results are appended as they come.

## Choices (each a proposal, AW's to change)

GravelClosure(D=0.03) at its defaults (Wong and Parker, tau*_c 0.0495, epsilon 0.2); Xi 0.1; one
slope 0.005 on all three reaches; valley 500 m; tributaries 2 km, trunk 2 km (nodes 6 / 60 / 600 on
1000 / 100 / 10-m cells); trunk 200 m3/s; tributaries 100 + 100 ("1:1") or 40 + 160 m3/s ("4:1",
tributary 1 the larger, so that its cut can take the trunk below threshold). Width: the width law's
balance on the initial bed (dynamic constructor, k_w 4.880e-4), then held. Head supply: the load of
the head node's own section at the start. Steps of 1 yr: 5 at equilibrium, 10 in each perturbation.
Perturbations of tributary 1: supply x 1.1, x 0.9, x 2; discharge cut so the trunk carries 0.6 of its
discharge (1:1: x 0.2; 4:1: x 0.5; the trunk at a held width reaches tau*_c at 0.738). Hard limit
120 s per run (signal.alarm). Sediment budget: change of `stored_volume()` against the sum over
steps of (supply - outflow) dt, with `boundary_fluxes()` averaged over the start and end of each step
(a trapezoid in time, so an estimate).

## The starting state (measured; `runs/*.txt`, first lines)

Every node: Froude 0.683, Shields number 1.2022 of critical, bank height 0.5891 m, the channel
exactly bankfull (|h - H| 1.2e-15 m at most on the 100-m case, `head_fill_diag_1x1_100_1.1_output.txt`).
Widths 103.4 / 103.4 / 206.7 m (1:1). Head supply 8.589e-3 m3/s for a 100-m3/s tributary.

## The matrix: 24 cases x 5 runs (`run_all.sh`, `runs/`, table `summary_output.txt`)

Steps of 1 yr. Outcomes counted over the 24 cases (2 ratios x 3 cell sizes x 2 junction rules x 2 option
sets) for each run:

| run | ran | ChannelFilledError | time limit (120 s) | other |
|---|---|---|---|---|
| equilibrium (5 yr) | 24 | 0 | 0 | 0 |
| supply x 0.9 (10 yr) | 24 | 0 | 0 | 0 |
| supply x 1.1 (10 yr) | 9 | 6 | 9 | 0 |
| supply x 2 (10 yr) | 0 | 18 | 5 | 1 RuntimeError |
| trunk below threshold (10 yr) | 0 | 14 | 9 | 1 RuntimeError |

- Equilibrium: the largest thalweg change is 0 m to the printed digits in every case, every step one part,
  no failed solve; budget residual of 1e-7 m3 or less.
- Supply x 0.9: every case runs, one part per step, no failed solve. Least bank height 0.5902 to 0.5919 m
  (start 0.5891). Budget: change of stored volume against the trapezoid estimate of (in - out) dt, e.g.
  -1.4238e5 against -1.3896e5 m3 (1:1, 10 m), 2 to 3 % apart in every case (the estimate, not a leak:
  not tested further).
- Supply x 1.1, ran: 1:1 on 100 and 10 m under defaults (both rules), 1:1 on 100 m with floor+fit (both
  rules), 4:1 on 1000 and 100 m with energy/defaults and 100 m energy/floor+fit. Filled: the four 1:1 cases on
  1000 m and 4:1 floor+fit on 1000 m under both rules (head of tributary 1, node 0, 0.23 to 0.39 yr into
  step 1). Time limit: 4:1 level/defaults on all three cell sizes; 4:1 level/floor+fit on 100 and 10 m;
  floor+fit on 10 m under both rules (1:1) and energy (4:1); and 4:1 energy/defaults on 10 m after 1 step in 4,150 parts with
  4,164 failed solves, banks 0.0003 m at tributary 0's node 1 (x 10 m).
- Supply x 2: filled at the head of tributary 1 in step 1 (0.0097 to 0.084 yr) wherever it ended with an
  error; on 10 m: 4:1 energy/defaults stops with "does not converge at any length of step down to 1.73 s,
  and the flow is supercritical" after the head rose 4.39 m; the others hit the time limit (floor+fit on
  10 m: 0 parts done in 120 s).
- Trunk below threshold: filled at the head of tributary 1 (the tributary cut, also below its threshold)
  in step 1 (0.0026 to 0.146 yr), or the time limit (level rule, floor+fit), or on 4:1 level/defaults
  10 m the same supercritical RuntimeError (1.88 s).

The junction rule changes outcomes only through the time limit (level is slower); where both rules ran,
the thalweg changes agree to 1e-3 m.

## The raised supply depends on the length of the step (`step_dependence.py`, its outputs)

Supply x 1.1, energy, defaults, the same 1 yr taken in steps of 1, 0.5, 0.25, 0.1, 0.05 yr:

- 1:1, 100 m: runs in steps of 1 and 0.5 yr; FILLS (head of tributary 1) in steps of 0.25, 0.1, 0.05 yr
  (at 0.115 / 0.119 / 0.119 yr). 10 yr in 1-yr steps runs; 10 yr in 0.1-yr steps fills in step 2.
- 1:1, 10 m: runs in steps of 1 yr; FILLS (tributary 1, node 1) in steps of 0.5 yr and shorter.
- 1:1, 1000 m: fills at every step length.
- 4:1, 100 m: the first year runs at every step length (thalweg at the head +0.2007 to +0.2050 m); 10 yr
  in 1-yr steps runs, 10 yr in 0.1-yr steps FILLS at 1.7 yr, at the head of TRIBUTARY 0, whose supply was
  not changed (`trib0_diag.py`, below).
- Equilibrium in 0.1-yr steps for 10 yr (1:1 on 1000, 100, 10 m; 4:1 on 100 m), and with tributary 1's
  supply x (1 + 1e-6): no change of the thalweg to 4 decimals, one part per step.
- Supply x 0.9 in 1-yr and 0.1-yr steps for 10 yr (1:1 on 1000, 100, 10 m; 4:1 on 100, 10 m): all run, one
  part per step; thalweg at tributary 1's head -0.2155 against -0.2189 m (1:1, 10 m).

So the "ran" of a raised supply in the matrix is a property of the 1-yr step, not of the equations: with
steps short enough to follow it, the raised supply fills a head on every cell size tried.

## How a head fills (`head_fill_diag.py`, `trib0_diag.py` and outputs)

The start is exactly bankfull (h = H to 1e-15 m). Supply x 1.1, 1:1, 100 m, steps of 0.05 yr, head of
tributary 1: at 0.05 yr H 0.5019 m, depth over the floodplain 0.051 m, channel load 9.10e-3 against a
supply 9.45e-3; at 0.10 yr H 0.3560, load 8.18e-3 (falling while the supply is constant); filled 0.0186
yr into the third step, while node 1 cut down (bank height 0.7311 m) as the head stopped passing load.
On 10 m (steps of 0.02 yr) the head's node 1 fills at 0.29 yr, with node 0 and node 1 alternating.
Tributary 0 in the 4:1 case: the junction's aggradation moves up it (thalweg +0.03 m at x 1900 m by 1.7
yr), the bed rises more than the floodplain, and the head's load falls below its supply (3.3445e-3
against 3.4358e-3 at 1.7 yr); the head's rise grows by a factor of about 1.4 per 0.1 yr (0.028, 0.040,
0.057, 0.081, 0.113 m) and then fills within one step (0.6135 m), the node below cutting 0.22 m.

Interpretation (hypothesis, not tested further): at a held width the bankfull channel has no margin.
Any rise of the thalweg against its floodplain sends flow over the banks, the channel carries less, and
the cell takes more of what arrives: a growing mode. Backward Euler with a step long against its growth
time damps such a mode (|1 / (1 - lambda dt)| < 1 for lambda dt > 2), which would explain why 1-yr steps
carry a raised supply that shorter steps do not. Degradation deepens the channel and is self-limiting,
which fits the lowered supply running at every step length.

## AW's prediction ("Build it and it will error out")

- HELD for every perturbation the channel should not carry (supply x 2, trunk below threshold): no run
  of 48 completed; each fills (ChannelFilledError), or stalls to the time limit, or (twice, 10 m) stops
  with the solver's supercritical non-convergence RuntimeError after the thalweg rose 4.39 m (supply x 2) or 0.21 m (trunk below threshold).
- HELD for a raised supply of 10 %, once the step is short enough to follow the change: it fills on 1000,
  100 and 10-m cells. With 1-yr steps it "runs" on some cells: a property of the step.
- DID NOT HOLD for equilibrium and a lowered supply: both run cleanly on 10-m nodes at every step length,
  under both junction rules and both option sets.

## Cell-size dependence (runs that completed; `summary_output.txt`, second table)

Thalweg change after 10 yr of supply x 0.9 (defaults, energy) at x 1500, 1900 m on tributary 1 and
2100 m on the trunk (on 1000-m cells the nearest nodes are 1000, 1000, 2000 m):

| case | 1000 m | 100 m | 10 m |
|---|---|---|---|
| 1:1, x 1500 | (x 1000) -0.1107 | -0.0975 | -0.0995 |
| 1:1, x 1900 | (x 1000) -0.1107 | -0.0684 | -0.0703 |
| 1:1, x 2100 | (x 2000) -0.0556 | -0.0587 | -0.0593 |
| 4:1, x 1500 | (x 1000) -0.1599 | -0.1420 | -0.1436 |
| 4:1, x 1900 | (x 1000) -0.1599 | -0.1119 | -0.1134 |
| 4:1, x 2100 | (x 2000) -0.0957 | -0.0995 | -0.1003 |

100 m against 10 m: 0.0006 to 0.0020 m. Level rule and floor+fit: within 0.0007 m of these on 100 and
10 m (on 1000 m floor+fit moves x 1000 by 0.013 m). Time step: 1-yr against 0.25-yr steps differ by 0.0059 m and 0.25 against 0.0625-yr by 0.0016 m
(ratio 3.79: first order), 4:1, 10 m, 5 yr.

## Test added

`tests/test_mobile_confluence_held.py` (4:1, 10-m nodes, 600 nodes, about 3 s; in the "fixed-width"
subset and `width_modes.json`): equilibrium holds to 1e-9 m in one part per step; supply x 0.9 lowers
tributary 1 at every node in one part per step with no bank below its start; and that run converges at
first order in the step (1 / 0.25 / 0.0625 yr: differences 0.0059 and 0.0016 m, ratio 3.79, asserted
between 3 and 5). It enshrines no failure. Checked that it sees a filling: with supply x 1.1 in
0.1-yr steps the bank assertion fails (least bank 0.522 m against 0.589 m). Suite: 671 passed; `--width
fixed` 542 passed.

## Not done

- No solver defect found that is not the known filling limit. The two RuntimeErrors (supercritical
  non-convergence, 10 m) follow a head rising 4.39 and 0.21 m: not reproduced separately.
- The growth rate of the filling mode was not derived, and the hypothesis that backward Euler damps it
  at long steps was not tested beyond the step-length runs above.
- Runs ended by the 120-s limit were not rerun longer, so whether they would fill or run is unknown.
- The budget was checked only by a trapezoid estimate (2 to 3 % apart), not by summing the solver's
  accepted-part fluxes.
