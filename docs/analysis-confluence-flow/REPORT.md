STATUS: COMPLETE

# Steady flow at a confluence across regimes

Harness: `confluence_cases.py` (network, reference, solver set-up, scoring). Run everything from the
worktree root with `PYTHONPATH=src:tests /home/awickert/anaconda3/bin/python docs/analysis-confluence-flow/<script>`.

## 1. The junction condition the solver imposes (read from the code)

`src/fluvtree/solvers/evolving_channel.py`, `_energy_rows` (line 1679 on) with `_energy_atoms` (line 1564 on),
default `_energy_form = "step"`: every node except the outlet has ONE row, the standard step of the reach
below it (`step(i, i, 1.0)`, line 1619, `step` defined at line 1608; the row is `level[j] - level[down[j]] - L[j] (psi S[j] + (1 - psi) S[down[j]])`,
`level = z_t + E`). A tributary's last node is an ordinary node whose node below (`_down`, line 314) is the
trunk's first node, and whose reach length `L` is the gap between the two segments' coordinates
(`finite_volume.py` `_build_faces`, `gap = x[0] - self.x[j][-1]`, line 117). So the condition at a junction is
**conservation of energy level along each tributary's junction reach: each tributary's energy level equals
the trunk first node's energy level plus friction over the gap**, with the trunk node's specific energy and
friction slope taken at the TRUNK's discharge and width. Nothing else: no equal water surface, no momentum
balance, no junction loss; the trunk's first node has one row (its own reach below), so the two
tributary rows are the only equations that tie each tributary to the trunk. (`_w_up`, `_L_up`, the
discharge-weighted weights at a confluence, enter only the "centered" and "blend" forms, not "step".) The
floor (`_floor_depth`) and fitted weight (`_fitted_weight`) of each node use that node's own reach below
(`_Ldown`) and own discharge: at the trunk's first node, the trunk's first reach; at a tributary's last node,
the junction reach with psi taken from the tributary's and the trunk node's S/h.

## 2. The reference and its junction rule (stated before any result)

NOT an outside model. `network_reference` in `confluence_cases.py`: the HEC-RAS mixed-flow method of
`tests/mixed_regime_cases.reference` (2-m nodes, trapezoid rule) per reach, joined by the solver's own
condition (energy, as above), in this order:
1. trunk subcritical branch from base level (normal depth, or critical if lower) up to its first node (10 km);
2. each tributary's subcritical branch from the trunk's first node by one standard step over the 2-m
   junction reach with the trunk's section, then upstream (held at critical depth where there is no root);
3. each tributary's supercritical branch from its head (normal depth if supercritical) and its critical
   controls; greater specific force picks per node;
4. the trunk's first node gets a supercritical start only where at least one tributary ARRIVES supercritical:
   the supercritical depth whose energy level (stepped over the junction reach) is the DISCHARGE-WEIGHTED
   MEAN of the tributaries' energy levels (my choice: conservation of the flux of energy; two supercritical
   tributaries cannot both hold the solver's energy equality to one trunk depth), kept only where its
   specific force beats the trunk's subcritical branch there; else, where the trunk's subcritical branch is
   held at critical at its first node (a control), it starts at critical depth;
5. trunk supercritical branch downstream; specific force picks.
Alternatives, used only to measure what the choice of rule changes: "stage" (equal water surface at the
junction) and "momentum" (both tributaries at one depth at the junction, sum of their specific forces equal
to the trunk's, no angle).

## 3. Harness validation (`validate.py`, output `validate_output.txt`)

Y with identical tributaries (100 m3/s in 100 m each) and trunk of their combined width and discharge
(200 m3/s in 200 m) is per unit width one reach of 1 m2/s (depth for radius, in bank). Pasted:

```
sub+sub>sub_1:1        ref_dmax 2.09e-13  golden U_Fr0.5: 2.01e-13
sup+sup>sup_1:1        ref_dmax 1.24e-13  golden U_Fr1.3: 1.17e-13
sub+sub>sup_1:1        ref_dmax 2.41e-09
sup+sup>sub_1:1        ref_dmax 1.52e-13  (jumps at 9994 m in both)
ms+ms>sm_1:1           ref_dmax 2.41e-09  (jump at 14994 m in both)
sm+sm>ms_1:1           ref_dmax 2.41e-09  (jump at 4994 m in both)
solver, network against single reach on the same nodes, every combo, dx 1000/100/10, both option sets:
largest |depth difference| 2.65e-07 m (defaults, sub+sub>sup, 100 m), else <= 7.3e-11 m; converged
or not identically in network and single reach (the defaults fail alike at 10 m in 4 of 6 combos).
```
ref_dmax: largest |depth difference| [m] between network reference and single-reach reference
(`mixed_regime_cases.reference`) at the same x; golden: against `tests/golden/mixed_regime_reference.npz`.
The harness reproduces both. Command: `PYTHONPATH=src:tests python docs/analysis-confluence-flow/validate.py`.

## 4. The reference's own checks (`ref_checks.py`, output `ref_checks_output.txt`)

- Spacing, 2 m against 1 m, 10 combos x 2 ratios: over the scoring's far nodes (> 500 m from the junction,
  slope breaks and jumps) at most 7.0e-06 (relative depth). Near the junction up to 8.2e-02: at 4:1 the
  1.6 m2/s tributary (into a 1 m2/s trunk at Froude 0.5) has no subcritical depth with the trunk's energy
  (trunk specific energy 0.835 m against its critical 0.958 m), so the reference holds it at CRITICAL depth
  at its last node, a singular point; and the junction step carries an O(gap) term (the trunk section's
  friction slope over the 2-m gap): 0.88 % in the backwater of the 0.4 m2/s tributary above a
  supercritical trunk (sub+sub>sup_4:1). So: the reference is good to < 1e-5 on far nodes, NOT near the junction.
- Junction rule: at 1:1 (one unit discharge) the energy, stage and momentum rules give the same tributaries
  (0.0). At 4:1 they differ at the tributaries' last node by 9 to 36 % (stage) and 9 to 24 % (momentum), over
  12 to 314 m upstream of the junction (> 1e-3); every one of these lengths is inside the 500-m exclusion of
  the far score. Where a tributary arrives supercritical, the momentum start at the trunk head moves the
  trunk's jump: trunk depths differ up to 0.64 (sup+sup>sub_4:1, ms+sub>sub_4:1, sup+sup>ms_4:1). So
  a momentum junction would change the near-junction depths by tens of percent at unequal unit discharge and
  the position of a trunk jump below supercritical arrivals; it would not change far depths otherwise.

## 5. The matrix (`matrix.py` -> `matrix_results.csv`; `summarize.py` -> `summary_output.txt`)

All 64 combinations of {sub, sup, ms, sm} for tributary 1, tributary 2 and trunk (this covers every
combination asked for), ratios 1:1 and 4:1, nodes 1,000 / 100 / 10 m, floor+fit and defaults: 768 runs,
two starts each. Pasted counts (one answer = both starts converge and |h_A - h_B| < 1e-6 m; far tolerance
the single-reach suite's 0.05 / 0.03 / 0.01, unchanged):

```
Counts: runs that reach one answer / of those, far error within the suite's tolerance / runs
  floor+fit 1:1  dx 1000: 64 / 64 / 64   dx  100: 64 / 64 / 64   dx   10: 64 / 64 / 64
  floor+fit 4:1  dx 1000: 64 / 64 / 64   dx  100: 64 / 64 / 64   dx   10: 64 / 64 / 64
  defaults  1:1  dx 1000: 64 /  2 / 64   dx  100: 22 /  3 / 64   dx   10:  1 /  1 / 64
  defaults  4:1  dx 1000: 64 /  1 / 64   dx  100: 26 /  3 / 64   dx   10:  0 /  0 / 64
```
floor+fit: largest far error 0.0480 / 0.0012 / 0.0004 on 1,000 / 100 / 10 m (single-reach suite: 0.0331 /
0.0249 / 0.0109); largest error over all nodes 0.3481 / 0.4381 / 0.6479, every one of them within 100 m of
the junction (at the trunk's first node or a tributary's last nodes). Defaults: wherever a reach is
supercritical, far errors of 0.87 to 51 (relative) at 1,000 m with Newton "converged", and failed solves at
100 and 10 m; also the ALL-SUBCRITICAL sub+sub>sub_4:1 fails at 10 m (see F3).

PROVENANCE NOTE (confirmed): the solver was changed by another session during this work (commit 461c5e3,
"Floor: every range of depth with n < mu is floored ..."). The matrix was rerun on HEAD ea4712b
(evolving_channel.py sha1 5ffccddd3743; every output now prints this line); against the first run
(`matrix_results_before_461c5e3.csv`) convergence is identical in all 768 runs, far errors differ by at most
2e-13, all-node errors not at all. Every number in this report is from the rerun.

Compact table (pasted from `summary_output.txt`; far / all-node relative depth error; defaults: Y/N one answer,
+/- far within tolerance):

```
case             floor+fit far / all  (1,000 | 100 | 10 m)          defaults
sub+sub>sub_1:1  0.0000/0.000 | 0.0000/0.000 | 0.0000/0.000       Y+ Y+ Y+
sub+sup>sub_1:1  0.0012/0.001 | 0.0000/0.012 | 0.0000/0.192       Y- Y- N-
sub+sup>sup_1:1  0.0099/0.054 | 0.0001/0.106 | 0.0000/0.120       Y- N- N-
sup+sup>sub_1:1  0.0012/0.001 | 0.0000/0.012 | 0.0000/0.192       Y- Y- N-
sup+sup>sup_1:1  0.0000/0.000 | 0.0000/0.000 | 0.0000/0.000       Y+ N- N-
sub+sub>sup_1:1  0.0099/0.160 | 0.0001/0.160 | 0.0000/0.160       Y- Y+ N-
ms+sub>sub_1:1   0.0099/0.160 | 0.0001/0.160 | 0.0000/0.192       Y- N- N-
ms+sup>sub_1:1   0.0099/0.160 | 0.0001/0.160 | 0.0000/0.192       Y- N- N-
ms+ms>sub_1:1    0.0099/0.160 | 0.0001/0.160 | 0.0000/0.192       Y- N- N-
sm+sub>sub_1:1   0.0012/0.001 | 0.0000/0.012 | 0.0000/0.192       Y- Y- N-
sm+sup>sub_1:1   0.0012/0.001 | 0.0000/0.012 | 0.0000/0.192       Y- Y- N-
sm+sm>sub_1:1    0.0012/0.001 | 0.0000/0.012 | 0.0000/0.192       Y- Y- N-
ms+sub>sup_1:1   0.0099/0.160 | 0.0001/0.160 | 0.0000/0.160       Y- N- N-
sm+sub>sup_1:1   0.0099/0.160 | 0.0001/0.160 | 0.0000/0.192       Y- Y- N-
sub+sub>ms_1:1   0.0099/0.160 | 0.0001/0.160 | 0.0000/0.160       Y- Y+ N-
sub+sub>sm_1:1   0.0099/0.160 | 0.0001/0.160 | 0.0000/0.192       Y- N- N-
sup+sup>sm_1:1   0.0012/0.001 | 0.0000/0.012 | 0.0000/0.192       Y- N- N-
sub+sub>sub_4:1  0.0382/0.038 | 0.0001/0.164 | 0.0002/0.356       Y+ Y+ N-
sub+sup>sub_4:1  0.0353/0.035 | 0.0001/0.159 | 0.0002/0.411       Y- Y- N-
sub+sup>sup_4:1  0.0254/0.160 | 0.0001/0.160 | 0.0004/0.416       Y- Y- N-
sup+sup>sub_4:1  0.0065/0.007 | 0.0000/0.061 | 0.0000/0.534       Y- N- N-
sup+sup>sup_4:1  0.0041/0.348 | 0.0000/0.348 | 0.0000/0.648       Y- N- N-
sub+sub>sup_4:1  0.0480/0.160 | 0.0001/0.438 | 0.0004/0.416       Y- Y+ N-
ms+sub>sub_4:1   0.0382/0.160 | 0.0012/0.164 | 0.0001/0.534       Y- N- N-
ms+sup>sub_4:1   0.0148/0.160 | 0.0012/0.160 | 0.0001/0.534       Y- N- N-
ms+ms>sub_4:1    0.0148/0.160 | 0.0012/0.160 | 0.0001/0.534       Y- N- N-
sm+sub>sub_4:1   0.0382/0.038 | 0.0001/0.164 | 0.0002/0.356       Y- Y- N-
sm+sup>sub_4:1   0.0353/0.035 | 0.0001/0.159 | 0.0002/0.411       Y- Y- N-
sm+sm>sub_4:1    0.0382/0.038 | 0.0001/0.164 | 0.0002/0.356       Y- Y- N-
ms+sub>sup_4:1   0.0480/0.348 | 0.0012/0.438 | 0.0001/0.648       Y- Y- N-
sm+sub>sup_4:1   0.0480/0.160 | 0.0001/0.438 | 0.0004/0.416       Y- Y- N-
sub+sub>ms_4:1   0.0382/0.160 | 0.0001/0.164 | 0.0002/0.356       Y- Y+ N-
sub+sub>sm_4:1   0.0480/0.160 | 0.0001/0.438 | 0.0004/0.416       Y- N- N-
sup+sup>sm_4:1   0.0041/0.348 | 0.0000/0.348 | 0.0000/0.648       Y- N- N-
```
At 1:1 every network is, along each path, a single reach; the 0.160 and 0.192 all-node errors there are the
single-reach suite's known behavior at a slope break (node at a mild-to-steep break at its own normal depth;
a jump drawn over a few nodes) placed at the junction. The new failures are at 4:1.

## 6. Failures and large errors, diagnosed (floor+fit unless said)

**F1. The junction reach takes part of its friction from the trunk's section.** `min_junction_friction.py`
(output `min_junction_friction_output.txt`). sub+sub>sup_4:1 on 100-m nodes: tributary 2 (0.4 m2/s) last node
0.6806 m against the reference 0.4733 (0.4381). Its row, evaluated by hand at the solver's answer (residual
2.39e-15 m): psi 0.8883, psi L S_j 0.0469 m, (1 - psi) L S_m 0.2317 m with S_m = 0.02073 (the trunk node's
friction slope, at 1 m2/s and Froude 1.3), against a bed fall over the gap of 0.3040 m. The trunk's friction
slope, 39 times the tributary's, applied over (1 - psi) of a 100-m reach that is physically all tributary,
ponds the tributary's last node. The same row with the gap's friction from the tributary alone gives 0.5195
(0.0976 from the reference; the rest is the trunk's first node at its normal depth, F2). With psi = 1/2
(`floor_at_junction.py`, "floor 0.1 only") the same node is off by 2.007. On 1,000-m nodes this is part of
the largest far error of the matrix, 0.0480 (tributary 2 at x = 9,000 m: (1 - psi) L S_m 0.2108 m; without it
0.0274). Where the trunk is not steep (sub+sub>sub_4:1, 1,000 m, far 0.0382) the trunk's friction is not the
cause (0.0382 -> 0.0396 without it): there the trunk ponds the 0.4 m2/s tributary by a backwater shorter than a
cell, as in the single-reach backwater cases. Cause, in the list asked for: the reach length used at the
junction together with the discharge (and width, slope) jump at the junction node. It goes to zero with dx
(10 m: tributary 2 near the junction 0.12, far 0.0004).

**F2. A supercritical arrival cannot reach the trunk: the trunk's first node is set by its own reach below.**
`min_supercritical_arrival.py` (output `min_supercritical_arrival_output.txt`). In all 192 runs with the trunk
steep at its head (sup, sm; floor+fit; both ratios; three spacings) the trunk's first node is at the trunk's own
normal depth to 4.21e-12 m, whatever arrives. The reference there: critical depth 0.4672 m below subcritical
tributaries (a control); 0.2910 m (energy rule) or 0.2692 m (momentum) below the 1.6 m2/s supercritical
tributary at 4:1, against the solver's 0.3922: error 0.3481 at that one node, 0.058 at the next 10-m node,
0.0004 three nodes on (the reference's trunk returns to normal within about 30 m). The mismatch is absorbed
in the tributary: sup+sup>sup_4:1 on 10-m nodes, tributary 1's last five depths 0.5590, 0.5106, 0.5881, 0.8842,
0.3746 m (Froude 1.22, 1.40, 1.13, 0.615, 2.23) against the reference's 0.5366 throughout: a damped oscillation
through critical flow, largest error 0.6479. In the solver's own (floored) energy the level falls at every
step, but unevenly (-0.0903 m where normal flow loses -0.1868, then -0.5168 into the trunk); with all of the
velocity head the level RISES 0.067 m from x = 9,980 to 9,990 m (`junction_profiles_output.txt`). On 100-m
nodes the oscillation is 0.0424 at the last node, on 1,000 m 0.0041. Switch-off (`floor_at_junction.py`):
without the floor (fitted weight alone) this run does not converge; with mu 0.3 (my margin, for the experiment
only) the error is 0.389 against 0.648 at mu 0.1. So the floor is what makes the run solvable, and its margin
sets the oscillation's size. Cause: the junction condition (energy equality in rows of the tributaries only;
no row lets the tributaries set the trunk's first node), and the floor's per-node threshold at the tributary's
last node. The reference itself is uncertain here: its trunk-head value depends on my rule (energy flux) and
the momentum rule gives another (section 4).

**F3. Choke: in an all-subcritical network, the tributary of the greater unit discharge has no subcritical
depth at the junction.** `min_choke.py` (output `min_choke_output.txt`). sub+sub>sub_4:1: the trunk's specific
energy at its first node is 0.8344 m, tributary 1's critical specific energy (1.6 m2/s) 0.9587 m: under the
energy condition tributary 1 must pass through critical depth at its end (reference: 0.6391 = critical at
x = 9,998 m). Defaults on 10-m nodes: no convergence from either start (|h_A - h_B| 0.36 m); the same network
at 1:1 converges (0.9587 -> 0.7008, not choked). Floor+fit on 10 m: converges, the last node supercritical
(0.5022 m, Froude 1.44, against 0.7801; 0.3563), 0.0674 one node up. Without the floor it does not converge
(`floor_at_junction.py`). Cause: the junction condition with a jump of unit discharge at the junction node; the
choke is a property of the energy rule (with equal water surface or momentum this tributary is not choked: the
stage rule puts 0.742 m there, above its critical 0.639).

**F4. Defaults: supercritical reaches are not solved (not a junction failure).**
`min_defaults_supercritical.py` (output `min_defaults_supercritical_output.txt`). sub+sup>sub_1:1 under the
defaults: tributary 2 (Froude 1.3 into a Froude 0.5 trunk) is drowned from below, far error 0.8703 / 0.7926 on
1,000 / 100 m with Newton "converged", and no convergence on 10 m; the single reach with the same bed gives
0.8703 / 0.7926 / no convergence, to the digit. The defaults' far errors of 10 to 51 (relative) at 1,000 m in
combinations with a supercritical reach are this failure. The defaults fail at the junction only through F3.

Not a failure: two starts gave one answer (|h_A - h_B| < 1e-6 m) in all 384 floor+fit runs.

## 7. Not covered

- A trunk narrower or wider than the sum of the tributaries (only 200 m = 100 + 100 m), and 4:1 with widths in
  proportion to discharge (by the validation this is per unit width a single reach as long as the regimes match).
- Junction angles, junction losses, a momentum junction in the solver (only in the reference, as a measurement).
- Flow over the floodplain at the junction; Debord; roughness that differs; a water level imposed at base level
  (all runs: normal depth at base level, so `_outlet_fit` was set but never acted).
- Gaps between tributary end and trunk start other than one node spacing; tributaries of unequal length.
- Starting states other than normal depth and 1.3 times it.
- The reference near the junction is good to about 1e-2 only (2 m against 1 m, section 4); the all-node
  errors there are measured against it and carry that.
