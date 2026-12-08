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
