# The bed's odd-even pattern on the light Beaver Y

STATUS: IN PROGRESS

AW (2026-12-08): "Generate the diagnostics and come up with the solution as best you can."
Branch analysis/bed-odd-even (from feature/dynamic-width), worktree ~/models/FluvTree-bed-oddeven.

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
