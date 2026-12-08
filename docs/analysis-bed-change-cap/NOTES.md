# A cap on the bed change of a part of the march

STATUS: COMPLETE (2026-12-08)

Queue item 3 (AW away; "Continue working on items through" the saved queue). Branch
feature/bed-change-cap (from feature/dynamic-width at 22fa6ab), worktree ~/models/FluvTree-bed-cap.

Background: docs/analysis-bed-odd-even/NOTES.md (rounds 1-4): one long backward-Euler step of an
aggrading creek near bankfull alternates node to node; 200 steps do not. The literature
(docs/analysis-bed-odd-even/literature/) limits the bed change per computational step: HEC-6 to
1 ft or 10 % of the depth, whichever is less; Delft3D FM to dzbdtmax (0.1 m by default).

Plan: (1) diagnostic, no change of results: per node and part, the bed change, its ratio to depth,
and the bed Courant number, on the light Y and the 5- and 8-node bankfull fills, one 0.1-yr step
against 200 steps; (2) a cap in `_march` behind a private switch (off); (3) its effect and cost;
(4) tests, both tiers, defaults hash-identical.

## Log

### Step 1: the diagnostic (instrument.py, diag_parts.py, err_vs_measure.py, ref_check.py)

Measured per converged part and node (instrument.py wraps `_newton`; results bit for bit those of
round 3, e.g. light Y exact, one step: 0.2362 -0.0556 0.2413 -0.0577 0.3836):
- dz, the channel bed's change; dz / h0, over the depth at the part's start;
- the bed Courant number Cr = c_b dt / dx, c_b = d(net outflow of the cell)/d(z_t) / ((1 - lambda) b),
  from the solver's own Jacobian (`_system`) at the part's end, the flow (h, and sigma) eliminated
  through the energy rows, z_f and the width held. Checked against a finite difference with the
  flow solved again (light Y start, dt 0.01 yr): node 6 1.1834 against 1.1842, node 8 (at the
  bank top) 1.5434 against 1.5718. Also the least real eigenvalue eig_min of the whole matrix C
  (backward Euler multiplies a mode by 1 / (1 + e)).
Methods: divided with the fitted weight 10/3 ("exact"); two flows with the modal weight (it needs
the fitted weight: a first run without it had the modal weight off, `_modal_on`; rerun, the old
results kept out of git). Cases: light Y (creek nodes 5-9), lone 5- and 8-node bankfull fills at
+0.1 and +0.3 m. 0.1 yr in N = 1, 4, 20, 50, 100, 200 equal steps; error = max |dz(0.1 yr) - dz of
N = 200| over the nodes. The 200-step reference against 1000 steps: within 0.0012-0.0096 m in all
ten (ref_check_output.txt).

One 0.1-yr step against 200 steps (largest over parts and nodes; the ten case-method pairs):

| | one step | 200 steps |
|---|---|---|
| max abs(dz) [m] | 0.10-0.37 | 0.0028-0.0041 |
| max abs(dz) / h0 | 0.24-0.88 | 0.0065-0.0167 |
| Cr, largest | 1.1-9.4 | 0.083-0.121 |
| Cr, least | -0.88 to -4.00 | -0.014 to -0.032 |
| eig_min | -0.43 to -3.56 | -0.010 to -0.017 |
| error [m] | 0.12-0.52 | 0 (the reference) |

Cr < 0 is the bank-top trap in the solver's own derivatives: a node over its banks whose raised
bed sends less bed material out (the channel's load falls as the flow leaves it). eig_min < 0 is a
growing mode of the space-discrete system itself, present at every step length (200 steps:
-0.010 to -0.017 per part); backward Euler grows it by 1 / (1 + e) where the equation grows it by
exp(-e): at e = -0.886 (the light Y's second part) 8.8 against 2.4. So the long step does not cause
the growth; it exaggerates it and turns the response over node to node.

Which measure predicts the error (err_vs_measure_output.txt; 50 runs of N < 200): rank
correlation with the error 0.929 for max abs(dz), 0.928 for abs(dz)/h0, 0.919 for -eig_min, 0.908 for
max abs(Cr). Separation, runs with error < 0.02 m (15) against > 0.05 m (26): abs(dz) 0.0056-0.0157 m
against 0.0377-0.3746 m; abs(dz)/h0 0.013-0.064 against 0.110-0.877; -eig_min 0.021-0.049 against
0.115-3.56; abs(Cr) 0.158-0.466 against 0.390-9.36 (overlaps). So the bed change itself separates good
from bad, and the Courant number of the diagonal does not quite. The threshold for an error under
2 cm over 0.1 yr: abs(dz)/h0 per part below about 0.06 (HEC-6's 10 % sits between the two groups);
for an error near 1 cm, near 0.03.

Absolute against depth: here every depth is near 0.43 m (one creek), so the two are the same
measure scaled (rank correlations 0.929 and 0.928) and these cases cannot choose between them.

### Step 2: the cap (built, private, off)

`_bed_cap` (None: off), `_bed_cap_form` ("depth" by default, or "absolute"), `_bed_cap_least`
(2^-10 of the step), counter `last_bed_cuts`; `_bed_change_measure`, and a block in `_march`
after the converged solve (src/fluvtree/solvers/evolving_channel.py). A converged part whose
largest measure m exceeds the cap is taken again at 0.9 cap / m of its length (the part's own
change taken as linear in time, as the channel-closing forecast does); after an accepted part the
next grows (doubling, as before) no further than that same forecast. Guard against chatter: no
part is cut below `_bed_cap_least` of the step, and a part that long is accepted whatever its
change, so a step is at most 1024 accepted parts and each part is taken again at most about 66
times (0.9^66 < 2^-10). The retaken solves do not count toward `max_parts`. 0.9 and 2^-10 are my
choices.

Form, and why (proposal; from step 1): the bed change over the depth at the part's start, the
HEC-6 form without its 1-ft term. (1) The bed change separates good from bad parts and the
Courant number of the diagonal does not, and it needs no Jacobian (the Courant number needs the
flow eliminated for every node, an n x n solve). (2) Over the depth rather than in meters: a
dimensionless cap carries across rivers of different size; the cases here cannot tell the two
apart (one depth). HEC-6's "lesser of 1 ft or 10 %" adds the absolute term only for depths over
3 m. (3) Not a Courant limit: c_b changes sign at the bank top (the trap), so a limit on it either
ignores the growing side or needs both.

### Step 3: its effect (cap_measure.py, _output.txt)

One 0.1-yr step under the cap against 200 steps (cap off), the ten case-method pairs, against
uniform steps of the same count (diag_parts):

| cap (of depth) | parts | error [m] | uniform steps: N, error [m] |
|---|---|---|---|
| off | 1-7 | 0.124-0.516 | |
| 0.1 | 11-20 | 0.032-0.164 | 20: 0.023-0.177 |
| 0.05 | 22-41 | 0.016-0.058 | 50: 0.007-0.043 |
| 0.02 | 53-106 | 0.005-0.016 | 100: 0.0025-0.013 |

Parts taken again: 1-7 per step; the least part (9.8e-5 yr) was never reached (shortest 1.5e-4
yr). Flips at 0.02 are those of the reference (0-3, where the reference has them). So the cap does
what equal steps of the same count do, and sets the count itself: the error is about proportional
to the cap. On these fills the whole reach is active the whole 0.1 yr, so adaptivity buys nothing
here; it buys where the bed is quiet most of the time.

### Step 3b: a long run's cost (long_cost.py, long_ref.py, gravel_binding.py)

The long tier's sand river at twice its supply (20 steps of 1 yr) and filling gravel river (12
steps of 1 yr), cap off and on (form "depth"), against the same run cap off in equal steps of
1/20 yr (and 1/100 yr for gravel). My year is 3.15576e7 s; the tests' is 3.15e7 s, so the gravel
run here erases one head cell where the test's erases two (an event that moves with the step).

| run | cap | parts | time [s] | head valley-mean rise [m] | max abs(z_t - ref) [m] |
|---|---|---|---|---|---|
| sand | off | 20 | 2.2 | 3.7034 | 0.048 |
| sand | 0.1 | 70 | 7.6 | 3.7092 | 0.037 |
| sand | 0.05 | 130 | 12.6 | 3.7134 | 0.020 |
| sand | 1/20-yr steps (ref) | 400 | 48.8 | 3.7169 | |
| gravel | off | 21 | 35 | 15.561 | 1.87 |
| gravel | 0.1 | 1596 | 244 | 12.651 | 1.04 |
| gravel | 0.05 | 3103 | 599 | 12.642 | 1.84 |
| gravel | 1/20-yr steps | 252 | 184 | 13.870 | |
| gravel | 1/100-yr steps (ref) | 1250 | 466 | 13.689 | |

Sand: the cap moves the answer towards the step-converged one at 3.5-6.5 times the parts (the
first years, while the doubled supply's wedge moves fastest, take 17-34 parts). Gravel: the cap
binds at the head cell once its channel is erased (no channel, water 0.17 m deep over the valley
floor, the bed rising 1.8 m/yr: 0.1 of that depth is 1.7 cm, about 110 parts a year), costs 76 and
148 times the parts, and does not bring the answer to the step-converged one (12.65 and 12.64 m
against 13.69 m; cap off 15.56 m). There the error is set by when a channel is erased, which the
cap does not control.

### Step 4: tests (tests/test_bed_change_cap.py) and suites

Five tests, 5 s together: off by default; the measure against the change and depth by hand; every
accepted part of one step within the cap (and, cap off, the same step accepts one that is not:
0.070 of depth against a cap of 0.05); a cap no part can meet ends the step in 8 least parts of
1/8. Size: the 3-node bankfull fill at +0.3 m, one step of 0.005 yr (fewer nodes leave no interior
node; a shorter step changes the bed by less than the cap). Bite: with the retake disabled the two
mechanism tests fail; with the least-part guard removed the last never ends (stopped at 60 s).
Defaults hash-identical (hash_default.py: three-year Beaver Y divided and two flows, light Y one
0.1-yr step divided-fit and two-modal, 5-node fill; 1f9a07a9... before and after). Default tier:
1126 passed, 0 failed (169 s, 8 workers, other jobs running); long tier: 41 passed, 0 failed
(215 s, 8 workers); switch off.

## Recommendation for AW (mine)

Do not make the cap a default as built. It does what it promises on the fills (error about
proportional to the cap: 0.1 of depth gives 3-16 cm over 0.1 yr, 0.02 gives 0.5-1.6 cm) but no
better than equal steps of the same count, and its cost in a long run is set by wherever the bed
moves fastest relative to its depth: 3.5-6.5 times the parts on the sand river (with a gain in
accuracy), 76-148 times on the filling gravel river (with none). If AW wants it as an option for
runs whose accuracy over the banks matters: cap 0.05 of depth, asked only at cells with a channel
(a cell with no channel has a shallow sheet of water and no bank top to trap at; not built, one
line), and the light-Y assertion at 20 steps of round 2 stays the cheaper lever for tests. The
growing mode itself (eig_min < 0 at every step length) is in the space-discrete equations at the
bank top; the cap only keeps backward Euler from exaggerating and turning it over.
