# The bed's odd-even pattern on the light Beaver Y

STATUS: COMPLETE (2026-12-08)

AW (2026-12-08): "Generate the diagnostics and come up with the solution as best you can."
Branch analysis/bed-odd-even (from feature/dynamic-width), worktree ~/models/FluvTree-bed-oddeven.

## Summary

The light Y's one-step odd-even bed is the bed's response, over a long backward-Euler part, to a
fill that pushes the water over the banks of a wide flat floodplain. There the divided section's
single energy has dE/dh near zero or below it (the false control of the bank top: e = -0.11 at
1 cm over the banks of Beaver Creek), so the standard step passes a departure of the depth node to
node turned over and hardly cut (A = -0.47 to -0.99 for 0 < y < 3 cm without the fit, -0.2 to -0.6
with it), and the channel's load falls 30-fold over the first 5 cm over the banks. The fitted
weight does not see this: its "exact" length takes the channel's Froude number, 1 - Fr_c^2 near
0.8 there. In bank the scheme is sound: the odd-even bed mode is damped at every step length as
the linear analysis says (measured G 0.1957 against the model's 0.2056 at 0.01 yr), the face
weighting is not the cause (first-order upwind alternates as much), and the exchange is not (Xi = 0
the same). A spun-up start (10 yr, every creek node 3.6-9.6 cm over its banks) gives no pattern:
one 0.1-yr step = 20 steps, odd-even amplitude 2.5e-4 m.

Fix built behind a private switch, `_fit_length = "section"`: the fitted weight's length is the
energy row's own decay length e / s (e = dE/dh, s = -dS/dh of the divided section), written
X = (10/3) S max(e, 0) / s. It is "exact" in bank to rounding (tested), and over the banks it puts
the weight at 1 where e <= 0. Light Y, one 0.1-yr step, divided, fit 10/3: dz_t 5-9 from
0.2362 -0.0556 0.2413 -0.0577 0.3836 (odd-even amplitude -0.172 m) to -0.0107 -0.0044 0.1517 0.3525
0.3365 (+0.0075 m), a fill wedge from the junction; 200 steps give the same shape. Defaults
hash-identical (sha256 of four Y runs and their flows, before and after: cf2fbcf2...). Tests:
tests/test_bed_odd_even.py, 14, of which 4 fail with the switch's branch disabled. Suites: default
tier 1112 passed, 0 failed (75 s, 8 workers); long tier: 41 passed, 0 failed.

Open: the lone reach's 0.2-yr one-step fill still alternates with "section" (14 parts; 200 steps
are smooth); two flows with the modal weight alternate on the Y's one step (-0.15 m) though they
are smooth on the lone fill; the long step's part control by bank crossing did not help
(proto_crossing.py).

## Starting point (main session)

`y_split.py`, `y_split2.py` (AW's main session; moved here and repointed at this worktree's
`src`). Reproduced here, `y_split2_output.txt`: one 0.1-yr step from the solver's normal-flow
start of the light Y, bed change dz_t at nodes 4-9 alternates in sign or size under every flow
method, most under the divided method with the fitted friction weight.

## Log

### (a) The start's balance (diag_a_balance.py, _output.txt)

At t = 0 the creek is bankfull (H = h = 0.4274 m, b = 15.04 m, B = 500 m) and in balance but for its
two ends. Mean-bed change over 0.1 yr that the t = 0 fluxes give (nodes 4-9, no fit): start depth
-0.0049 -0.0017 0 0 0 +0.009; with the trunk's backwater solved -0.0048 -0.0018 0 -0.0004 -0.0004
+0.0162; lone creek -0.0017 0 0 0 0. The channel takes all of it (share 0 in bank), so the channel
bed's rate is B/b = 33 times these: about +0.5 m per 0.1 yr at node 9 (the junction's backwater, a
depth 0.0065 m above the start's), -0.06 m at the head node 5. The imbalance is at the two ends,
not node to node.

### Time history and step length (diag_time_history.py, diag_dt_convergence.py)

0.1 yr reached in N equal steps, dz_t at nodes 4-9:

| fit | N | dz_t 4-9 |
|---|---|---|
| none | 1 | -0.016 0.3557 -0.1346 0.0732 0.2704 0.18 |
| none | 200 | -0.0145 0.0831 0.0902 0.0557 0.3355 0.2638 |
| 10/3 | 1 | -0.0166 0.2362 -0.0556 0.2413 -0.0577 0.3836 |
| 10/3 | 200 | -0.0154 0.0088 0.0676 0.2247 0.2341 0.3669 |
| two, modal | 1 | -0.0158 0.3506 -0.1673 0.0945 0.0926 0.364 |
| two, modal | 200 | -0.0137 0.0867 0.1028 0.1992 0.18 0.3007 |

The step-converged answer (N = 200) is a fill growing upstream from the junction; the one-step
pattern is not in it. With 20 steps the fill starts at node 9 and moves up, nodes going over their
banks in turn (diag_time_history_*_20.txt). So the one-step alternation is an error of the long
step, not the solution. (N = 1 and N = 2 give the same parts: the march keeps its part length.)

### Face rules (diag_face_rules.py)

The one-step alternation is there under every face rule, first-order upwind (centers, a_u = 1)
included: odd-even amplitude at N = 1 between -0.058 and -0.172 m for all ten combinations. The
face's weighting is not the cause. (The N = 200 answers differ among face rules by up to 0.3 m at
node 5-7, how far upstream the fill reaches in 0.1 yr: a separate accuracy question, noted.)

### (b)+(d) Linear analysis against a uniform reach (diag_d_uniform.py)

Model (in bank, wide channel, Manning, Engelund-Hansen q_s ~ R^(10/3) S^(5/2), standard step with
weight psi, the face law carried with weights w_a, w_b, Exner on the channel alone, backward Euler):
the odd-even mode's rate sigma = 20 q / (h (1 - lambda) L [2 (1 - Fr^2) + L s (2 psi - 1)]),
s = (10/3) S / h, G = 1 / (1 + sigma dt). (Derivation: DERIVATION.md.) At the creek's state
(Fr^2 0.203, L s 1.856, psi 0.5 or 0.646): sigma 1.22e-5 /s (no fit), 9.13e-6 /s (fit); e-folding
0.0026 and 0.0035 yr. Measured G on the 30-node reach, perturbation in bank, dt 1e-4, 1e-3, 1e-2,
0.1, 1 yr (no fit): 0.9598 0.7052 0.1957 0.0268 0.0091 against the model 0.9628 0.7213 0.2056 0.0252
0.0026. In bank the odd-even bed mode is damped at every dt, as the model says, and never turned
over (G > 0).

On the bankfull start with bed and floodplain perturbed together (water over the banks at every
other node): G -0.0184 (dt 0.01 yr, a = 1 mm), -0.156 (0.1 yr), -0.70 and -1.00 at a = 5 cm, -2.72
with the fit. The pattern is turned over, and at 5 cm grown. Xi = 0 changes nothing
(diag_d_switches.py: -0.153, -0.964); banks 3 cm higher with a = 1 mm (stays in bank) gives +0.195,
+0.027 (the model); with a = 5 cm (crosses) -0.146, -0.315. The trigger is the water crossing the
bank top, not the exchange.

### The bank top (diag_kink.py)

At Beaver Creek's section, through the bank top: the channel's load falls 30-fold from y = 0 to
y = 5 cm at fixed discharge (3.997e-4 to 1.422e-5 m3/s); d ln Q_s,c / dh jumps from -13 /m in bank to
-24 /m at y = 1 mm and -77 /m at 3 cm; dE/dh of the divided section falls from 0.79 to -0.11 at
y = 1 cm (the false control of a flat floodplain at the bank top) and back to 0.97 at 10 cm.

### (d) The Y's fill without the Y (diag_d_fill.py)

Lone 30-node reach, water level at base level 0.3 m over the outlet's normal surface, so the
channel fills from its lower end. Banks 0.6 m high (fill stays in bank): smooth at N = 1 and
N = 200, odd-even amplitude <= 4e-4 m. Bankfull start: alternation at N = 1 and at N = 200 (no fit,
0.1 yr: dz_t 22-29 0.0152 0.0765 0.0118 0.2847 0.0874 0.2024 0.0062 0.3117), nodes alternating in and
over bank. No junction needed: the fill reaching the bank top is enough.

### The long step: roots and parts (diag_roots.py, diag_march_log.py)

The Y's 0.1-yr step taken as one part has no root that Newton reaches, from the old state, from the
200-step answer or from the march's answer (residual stalls at 7e-3 to 1.6e-2 m). The march halves;
its converged parts of 0.006-0.05 yr each already alternate (no fit, the 0.025-yr part: dz_t 5-9
0.1296 -0.0494 0.0143 0.1035 0.0186).

### Existing options (diag_options.py, diag_fill_options.py)

Light Y, odd-even amplitude over nodes 5-9, N = 1 / N = 200: stability floor 0.1 (evolve) no fit
-0.082 / failed (max_parts), with fit identical to no floor (the floor's offset does not act);
relief 0.1 m -0.084 / -0.113 (worse); two flows no fit -0.032 / +0.004; two flows modal -0.154 /
-0.027. Lone fill, 0.2 yr, N = 200 / N = 1: divided exact -0.041 / -0.030 (no fit), +0.028 / +0.023
(fit); relief with fit +0.004 / +0.006; two flows modal +0.004 / +0.001 (smooth); two flows no fit
-0.005 / -0.010.

### (c) Spun-up start (diag_c_spunup.py)

The Y does not reach a balance: from its start it fills at the junction, passes through
alternating episodes at 4-5 yr even in 0.005-yr steps, and from about 6 yr its creek aggrades
evenly over its banks (0.06-0.1 m/yr). A 20-yr run failed at about 17 yr (supercritical at node 7;
diag_c_spunup_none_20yr_failed_output.txt). From the 10-yr state (creek 3.6-9.6 cm over its banks,
past the false control): one 0.1-yr step dz_t 4-9 0.0143 0.0106 0.0094 0.0081 0.0063 0.0033, the
same as 20 steps to 1e-4 m.

### (e) Cell size (diag_e_cells.py)

Lone bankfull fill, 0.2 yr in 200 steps, cells 50, 100, 200 m: the alternation is at the cell
scale at every size (dx 50, no fit: 0.1024 0.0131 0.1085 0.0136 0.2876; dx 200, fit: 0.1068 0.2498
0.0894 0.39), so it is the discretization's, not a physical wavelength.

### Linear analysis (DERIVATION.md, linear_model.py)

In bank the odd-even mode is damped at every dt, L, Froude number < 1 and face weight; the step's
real-space roots alternate (the face's, about -4 to -16 at dt = 0.1 yr; the flow's A, negative for
long cells without the fit) but die within a cell or two. Over the banks the flow's A goes to -1 and
the depth's response to an odd-even bed to 55 times the bed's: the linear range is a fraction of a
millimeter, and the load's kink at the bank top takes over.

### Prototypes (proto_crossing.py, proto_fit_length.py, proto_both.py)

Part control (refuse a part whose water crosses a bank top by more than delta = 1 cm or 3 mm):
no help (Y fit -0.131, -0.088; two modal -0.161, -0.149). Section length: Y N = 1 +0.0075,
N = 200 +0.022 (a monotone wedge); lone fill N = 200 +0.004 (smooth), N = 1 +0.097 (not). Both
together: lone fill N = 1 still alternates.

### The build

`_fit_length = "section"` (src/fluvtree/solvers/evolving_channel.py, `_fit_ratio_section`). e and
s are central secants over h +- 1e-6 h: dE/dh just over the bank top falls as the floodplain depth
to the 2/3, its own slope is without bound there, and with the exact derivative a bankfull start
stalled (100 parts). The ratio's derivative in h is a central difference over +- 1e-5 h. Refused with
two flows and the scaled form (not written for them).

## Proposals for AW (each a choice of mine)

1. Make `_fit_length = "section"` the default for the divided channel: in bank it is "exact"; it
   changes results only over the banks, where "exact" takes the channel's Froude number rather than
   the row's own energy. Cost: the floor was derived for "exact" (docs/analysis-floor-exact); its
   tests with fit and floor over the banks would need rerunning.
2. Replace the light-Y evolve test's assertion (test_depth_weight.py, the floodplain share at 3 yr)
   by one on the bed after one 0.1-yr step from the solver's start: the interior sign changes of
   the successive differences of dz_t at nodes 5-9, each larger than 1 mm, at most 1 (the
   long-tier test here does this for the divided channel with "section"). Today it fails for every
   method: 3 alternations under the default two-flow modal weight.
3. A balanced start: there is none near the start (the Y fills at its junction for years). A start
   past the bank top's false control (the 10-yr state) shows no pattern; for tests, the
   lone-reach bankfull fill (diag_d_fill.py) isolates the mechanism without the junction.
4. Open, next: the two-flow modal weight on the Y's one step (the fix here is for the divided
   channel), and the lone fill's long step with "section".

## Round 2 (2026-12-08): two flows with the modal weight, and the relief check

STATUS of round 2: COMPLETE; no fix built (none of four prototypes removes the pattern).

### Measured

- Two-flow march log (diag_two_march.py): the one step's converged parts alternate from the
  first (0.05 yr: node 5 +0.107, y over the banks at all of 5-9). Departure ratio of the reach from
  in-bank node 6 to over-bank node 7, from a 1-mm rise at node 9 on the solver's own flow:
  A_7 = -0.99, -1.23, -1.53, -1.67 after successive parts (|A| > 1: passed upstream amplified and
  turned over). Divided with "section" at the same stage: -0.003 to -0.19.
- At the end state (diag_two_ratios.py) A_7 = -1.67 (modal), -5.76 (two flows, no fit), -2.39
  (two flows, fit, no modal), -2.66 (divided exact), -0.24 (divided section). The t = 0 balance is
  the same under two flows as divided (head -0.058 m per 0.1 yr in the channel, junction +0.63).
- Why two flows have a false control too (diag_two_modes.py): the rows are in (h, sigma),
  sigma = Q_f / K_f. At sigma held a deeper flow sends more discharge to the floodplain, so the
  channel's energy level falls with depth: dl_c/dh = -0.88, -0.78, -2.95, -5.21 at y = 2.6, 2.5,
  5.1, 4.1 cm (nodes 7, 8, 9, 5). Per part 1 - Fr^2 holds only with the part's discharge held.
- The modal weight at the in-bank/over-bank reach 6-7: psi_h 0.92, psi_s 1, but the projector
  averaged over the two ends (in bank [[1,0],[0,0]]) leaves the channel row near the trapezoid,
  Psi_cc 0.53. With one end's projector A_7 = -0.18 (upper) or +0.34 (lower) (diag_two_variants.py).
- Lone short reaches (diag_short_fill.py), bankfull, water level at base level +0.1 or +0.3 m,
  one 0.1-yr step: the pattern appears under every method on 5 nodes, the head node over its banks
  and filling (+0.33 to +0.40 m) and the node below cut (-0.15 to -0.31 m). "section" removes it at
  +0.3 m (-0.005 0.098 0.362 0.329 0.116) but NOT at +0.1 m (0.212 -0.074 0.255 -0.079 0.383) nor on
  8 nodes at +0.1 m. So the round-1 fix is not general: a correction to round 1.
  200 steps: two flows modal smooth or nearly (5 nodes +0.1: 0.101 0.107 0.209 0.189 0.247).

### Prototypes that did not remove it (each run on the light Y one step, odd-even, flips)

- projector of the reach weighted as the harmonic mean weights its ends (proto_projector.py):
  0.133 -0.043 0.067 -0.109 -0.086, flips 3; its 200-step run failed;
- lower end's projector alone: flips 1, but head +0.363 and node 6 -0.236;
- channel row on its upper node's slope where dl_c/dh <= 0 at either end (proto_channel_row.py):
  0.364 -0.230 -0.069 0.135 0.138;
- refusing a part in which any node's channel load changes by more than e^c (proto_load_control.py):
  c = 1: flips 3; c = 0.5 (9-20 parts): flips 2-3, on the Y and the 5-node fill, both methods.

### Reading (hypothesis, marked)

The one-step pattern is the error of backward Euler across the bank top, where the channel's load
falls 30-fold in 5 cm and the step's energy (divided through its velocity-distribution coefficient,
two flows through sigma) falls with depth: a node that ends a part over its banks traps what
arrives, the node below is starved. It falls with the part length slowly (Y fit, N = 1, 20, 200:
second-difference measure of diag_dt_convergence.py 0.321, 0.091, 0.062) and no criterion on the weights or on the part I tried removes
it at the step lengths the march chooses. What does: short steps (N = 200), or a start past the
bank top (round 1 (c)).

### Relief (AW's main session, relief_cure.py) against this cause (diag_kink_relief.py)

It fits. Relief 0.05 and 0.1 m remove e <= 0 near the bank top (min e +0.26/+0.14 at 0.05 m even/
exponential, +0.21/+0.016 at 0.1 m) but leave e small while the "exact" weight's X/h stays 0.72-0.81
(the channel's Froude number), so A stays negative; at 0.2 m e <= 0 moves to 12-15 cm below the bank
top. And it does nothing for the head node's trap, which dominates every relief row of relief_cure.out
(node 5 +0.22 to +0.37, node 6 negative).

### Proposals

1. Do not make "section" the default on round 1's evidence alone: it cures the light Y and the
   5-node fill at +0.3 m, not at +0.1 m.
2. The test assertion of round 1 (alternations <= 1 after one 0.1-yr step) asks for something no
   method gives on short reaches; propose instead the same assertion after 0.1 yr in 20 steps of the
   march (part length 0.005 yr), which the step-converged runs approach, or on a start past the bank top.
3. Next candidate (not tried): a part-length rule from the time a node takes to fill its remaining
   bank height at its present net rate (the march's channel-closing forecast, applied to the water
   reaching the bank top: H - h over the rate of rise of the bed), cutting a part at the crossing.

## Round 3 (2026-12-08): the march cut at the bank top

STATUS of round 3: COMPLETE (the unlimited-parts run, diag_bank_cut_unlimited.py, was still going
when this was written; its output file holds what it had).

Built: `_cut_at_bank_top` (private, off; `_bank_top_band` = 1 mm, my choice). After a converged
part, `_bank_top_crossing` forecasts from the part itself (y = h - H linear in time over it) when the
first node with a channel and discharge passes up through +1 mm or down through -1 mm; if that is
before 0.95 of the part, the part is taken again ending at 1.05 of that time (`last_bank_cuts`
counts them; floor dt 2^-20). The bed reaching the water surface (h -> 0) never occurs in these
cases and is not added; the channel-closing forecast already covers H -> 0.

Measured (diag_bank_cut.py, one 0.1-yr step; reference 200 steps, switch off; max |dz - ref|):

| case | method | off: flips, parts, max diff | on: flips, parts (cuts), max diff |
|---|---|---|---|
| Y | divided exact | 3, 4, 0.292 | stalls at 100 parts; unlimited: 0 flips, 49,813 parts, 797 s, 0.226 |
| Y | divided section | 1, 10, 0.134 | 0, 62 (23), 0.085 |
| Y | two modal | 3, 4, 0.270 | stalls at 100; unlimited: 3, 114 (34), 0.063 |
| 5, +0.1 | exact | 1, 3, 0.335 | 2, 64 (26), 0.194 |
| 5, +0.1 | section | 3, 4, 0.419 | 1, 33 (11), 0.088 |
| 5, +0.1 | two modal | 3, 4, 0.258 | 3, 64 (35), 0.192 |
| 5, +0.3 | exact | 2, 2, 0.516 | 3, 58 (28), 0.232 |
| 5, +0.3 | section | 1, 7, 0.095 | stalls at 100 |
| 5, +0.3 | two modal | 2, 1, 0.378 | stalls at 100 |
| 8, +0.1 | exact | 2, 4, 0.154 | stalls at 100 |
| 8, +0.1 | section | 4, 5, 0.411 | 0, 59 (19), 0.112 |
| 8, +0.1 | two modal | 5, 4, 0.124 | stalls at 100 |
| 8, +0.3 | exact | 4, 7, 0.222 | stalls at 100 |
| 8, +0.3 | section | 3, 6, 0.084 | stalls at 100 |
| 8, +0.3 | two modal | 6, 5, 0.314 | 3, 95 (55), 0.029 |

The references themselves are not all smooth: exact 2-3 flips on the short fills, two modal 1-2.

Reading: the cut brings the one step closer to the 200-step answer where it finishes (max
difference down 1.5-10x), at 15-60 parts, and makes the "section" Y and 8-node +0.1 m fill
monotone. It is not a cure: under "exact" a node chatters across the 1-mm band (the Y took 49,813
parts), half the cases pass the 100 parts of the default limit, and flips remain where the
reference has them. It acts on step accuracy, while part of the pattern is in the step-converged
answer of the method itself (exact and two modal references alternate).

Tests: tests/test_bed_odd_even.py, 4 more (off by default; the forecast against a hand
interpolation; with the cut no early-crossing solve is accepted, fails with the refusal disabled).
Defaults hash-identical (same sha256 as before). Default tier 1118 passed, 0 failed (78 s); long
tier 41 passed, 0 failed (182 s), both 8 workers, switch off. The long tier's cost with the switch
on was not measured: the cut does not work well enough to be a default.

Proposal: keep it off and do not make it the default. If AW wants the one-step answer to approach
the converged one, the cheaper and surer lever is the step length itself (the light-Y test at 20
steps, round 2 proposal 2); the method question (exact and two modal alternate even converged on
short fills; "section" does not) is the one worth his decision.

## Round 4 (2026-12-08): the two-flow analog, and "section" as the divided default

STATUS of round 4: COMPLETE.

### (1) Two flows: the rows' own weights (`_modal_rows`, private, off)

Psi = diag(psi_c, 1 - psi_s): psi_c from the channel row's own decay at sigma held,
lam_c = max(dl_c/dh, 0) / (-dS_c/dh), no projector. In bank the channel row is the build's (tested);
over the banks psi_c goes to 1 where dl_c/dh <= 0. (Measured first as proto_two_rows.py.)

- Departure ratios at the as-built one-step end state, A_9..6: as built -0.468 0.006 -1.673 0.032;
  rows +1.348 -0.079 -0.276 0.036. The in-bank/over-bank reach is fixed (-1.67 to -0.28) and the
  junction's reach now amplifies (+1.35).
- 200 steps (flips): Y 0 (as built 2); 5-node +0.1 m 2; +0.3 m 2; 8-node +0.1 m 1; +0.3 m 1. Divided
  "section" references: 0, 0, 1, 0, 1 (the 1s are the outlet node lower, not an alternation).
- One step, max |one step - 200 steps|: Y 0.347, 5 +0.1 0.312, 5 +0.3 0.293, 8 +0.1 0.140,
  8 +0.3 0.374: the head node's trap stays (Y 0.3646 -0.2271 ...).
Verdict: better step-converged on the Y than the build, not better than divided "section", and a
new |A| > 1 at the junction. Not proposed.

### (2) "section" as the divided default (trial edit, not committed: trial_section_default/)

`_fit_length = "section"` as the class default, falling back to "exact" for two flows and the
scaled form. Default tier: 1113 passed, 5 failed; long tier: 40 passed, 1 failed. Every test that
moves and why:
1. test_bed_odd_even.py::test_default_length_is_exact (by construction).
2. test_bed_odd_even.py::test_section_length_is_refused_with_two_flows (the trial's fallback).
3. test_depth_weight.py::test_the_light_y_at_half_a_meter_has_two_solutions...: the divided start
   now lands over the banks at node 8 (+1.045 cm, where the two-flow root is +1.0455 cm) in place of
   in bank (-0.506 cm): both starts reach one root. The pinned -5.0615e-3 moves by 1.55e-2 m.
4. test_fixed_channel_flow.py::test_the_floor_holds_in_both_ranges_of_a_section_with_a_floodplain
   _on_a_short_reach, and its long-tier twin: least n 0.0891 against the floor 0.1. The floor was
   derived for "exact" (docs/analysis-floor-exact): its psi now follows "section", whose kink is at
   e = 0 over the banks, not at Fr_c = 1 where `_floor_kink` splits the quadrature (hypothesis, not
   checked). The floor needs deriving again for "section".
5. test_mixed_regime_flow.py::test_jacobian_with_the_fitted_weight_on_26_nodes, its bite (without
   the weight's derivative the Jacobian must miss by > 2e-4): miss 3.7e-7. At its perturbed state 14
   of 26 nodes are over their banks; under "section" 18 reaches have psi = 1 exactly (13 nodes with
   X = 0) against 2 under "exact", so there is little weight derivative left to remove. The bite
   needs an in-bank state.

Fixed-channel 36 cases x 3 cell lengths (cases36_section.py, .tsv; floor 0.1, fit 10/3): all 108
converge to one answer under both; floored nodes 13,599 under both; 99 identical; 9 differ (far
error): F_backwater 0.0343 -> 0.0422 (1000 m), 6.7e-4 -> 7.8e-4 (100 m), 6.6e-6 -> 7.7e-6 (10 m);
F_banks_fall 0.0160 -> 0.0188, 2.6e-4 -> 3.0e-4; F_break (100 m) 1.4e-6 -> 3.9e-6; F_jump (10 m,
all nodes) 0.0201 -> 0.0278; F_valley_narrows 0.0045 -> 0.0026 (1000 m), 7.1e-5 -> 4.6e-5 (100 m).
Worst far and worst overall unchanged (0.0441, 0.492). So "section" costs 15-40 % accuracy on the
overbank backwater cases at long cells and gains on the narrowing valley.

Test sizes (AW, relayed: tests only as large as necessary): the odd-even mode test now runs on
10 nodes (G 0.1901 at 10, 12, 16 nodes); the bank-cut test on 3 nodes and 0.005 yr (2.0 s, still
bites); the round-4 tests read the weights on the light Y's own state with no solve (0.1 s each).

Suites with every switch off: default 1121 passed, long 41 passed (8 workers); defaults
hash-identical (cf2fbcf2...).

### Recommendation for AW on the method (mine)

For morphodynamics over the banks of a flat floodplain, the divided channel with `_fit_length =
"section"`: the only method whose step-converged answers are smooth in every case here (Y and four
short fills), and it is "exact" in bank. Before it is the default: derive the floor again for it
(test 4), move the Jacobian bite to an in-bank state (test 5), re-pin the half-meter Y (test 3), and
accept 15-40 % larger far errors on the overbank fixed-channel backwater cases at 100-1000 m cells.
No method makes one long step match the converged answer: keep steps short where water crosses the
bank top (the light-Y assertion at 20 steps). Two flows: neither the modal weight nor the rows'
weights is ready for this regime.

### Round 3's unlimited-parts run, complete (diag_bank_cut_unlimited_output.txt)

The cut with no part limit, all 15 cases (parts; max |one step - 200 steps|): exact Y 49,813 parts
(797 s), 0.226; 8-node +0.1 m 15,726 parts (924 s), 0.073; two modal 5-node +0.3 m 2,067 parts, 0.148;
section 5-node +0.3 m 187 parts, 0.089 (1 flip), 8-node +0.3 m 168 parts, 0.076 (1 flip). The
cases that stopped at 100 parts finish, under "exact" with thousands of parts (the 200-step reference takes 200), with
flips left where the reference has them. It does not change round 3's verdict.
