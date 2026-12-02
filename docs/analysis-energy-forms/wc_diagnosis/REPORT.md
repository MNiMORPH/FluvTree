# COMPLETE

Diagnosis: failed Newton solves and slow progress of the law face (`_face_rule = "law"`,
`_energy_form = "step"`) under Wilcock and Crowe on the gravel fill case.
Worktree /home/awickert/models/FluvTree-backwater, branch feature/dynamic-width. Started 2026-12-02.
All scripts and outputs in this directory. Nothing under src/ or tests/ is edited.

## Log (appended as work proceeds)

### 1. Baseline, first three years (situation before mechanism)

Command (from `docs/analysis-energy-forms`): `PYTHONPATH=../../src timeout 100 python lawface_first_step.py <law> <rule> 0 90`

| law, face | year 1 parts | year 2 parts | year 3 parts | failed solves yr 2-3 | how they fail |
|---|---|---|---|---|---|
| wilcock_crowe, law, kappa 0 | 4 | 12 | 4 | 12 | 9 of 12 run all 50 iterations, residual stuck at 6e-4 to 9e-3 m; 3 stop at 14 to 34 iterations (line search exhausted) |
| wilcock_crowe, upwind2, kappa 0 | 4 | 1 | 1 | 0 | none |
| wong_parker, law, kappa 0 | 17 | 2 | 1 | 0 | none |

Year 1 fails the same way under both faces (1 yr, 0.5 yr, 0.25 yr fail with residuals 1.87e-1, 8.2e-2, 2.3e-2 to 2.8e-2 m for
law and upwind2 alike): that is the shared startup transient of the doubled supply, not the law face. The law face's
own trouble starts in year 2, and it is a STAGNATING solve (50 iterations, each accepted by the line search, residual
about 1e-3 m), not a refused first state (no solve returned residual inf). A failed solve costs 1.1 to 3.3 s against
0.1 s for a converged one, so the wall time is the failed solves.

### 2. Capture of failing solves, six years

Command: `timeout 300 python capture.py wilcock_crowe law 0 6 wc_law_k0 > capture_wc_law_k0.txt` (states before each failed
solve in `state_wc_law_k0_y<year>_s<solve>.npz`). Parts per year 4, 12, 4, 4, 2, 2; failed solves cumulative 4, 13, 16,
18, 19, 19; no cell without a channel in these years (closed 0).

### 3. Replay of one stagnating solve (year 2, solve 12, dt 0.25429 yr)

Command: `timeout 120 python replay.py state_wc_law_k0_y2_s12.npz --save > replay_y2_first.txt` (replays `_newton` with
instruments; stuck state saved to `stuck_wc_law_k0_y2_s12.npz`).

- Trial states refused (`_reduced` returned None: rising energy line, negative load, width with no value): **0 in all
  35 iterations.** Hypothesis 4 (refused trial states) is refuted for this solve.
- The residual falls from 4.3e-1 m to 7.7e-3 m in 24 iterations (damping 0.03 to 1), then sits at 1.712e-3 to
  1.627e-3 m from iteration 24 to 34 with accepted damping factors of 7.6e-6, 3.8e-6, 9.5e-7, ..., and the line
  search exhausts at iteration 34 (30 halvings, 28 "not lower", 2 turned down for h <= 0 or bank <= 0).
- Where: the largest residual is in the head cells throughout: T1, T2 (whole-cell balance), then G2, G3 (energy),
  then F3 (floodplain balance of cell 3) at the stall. The Newton step at the stall is 7.4e-2 m in z_t at cell 1,
  1.1e-2 m in z_f at cell 3 and 2.6e-2 m in h at cell 0, for a residual of 1.7e-3 m.

### 4. The stalled state and the accepted states around it (follow the anomaly)

Commands: `timeout 200 python stuck_study.py stuck_wc_law_k0_y2_s12.npz > stuck_y2_s12.txt`;
`timeout 60 python state_table.py state_wc_law_k0_y2_s{9,12,20}.npz > state_tables_y2.txt`;
`timeout 300 python year_states.py <law> <form> <rule> <kappa> 6 1,6 > ys_*.txt` (four runs).

At the stalled trial state of solve 12 (stuck_y2_s12.txt):
- cell 0 (the head) has bank height H = 0.0000 m and width b = 0.000 m (b before the step 45.694 m); cell 1 has
  H = 2.65 m (it was 1.72 m at the start of the step);
- face load / own load (Qc + Qf): cell 1 **75.2**, cell 2 **114.9**, cell 3 1.85, cell 4 2.45, cells 6, 7 1.01, 1.00;
- the Jacobian has a KINK there, in the head cell's bank height: row T2 against z_t of cell 0: analytic -2.955e4,
  forward difference -2.92, backward difference -4.636e4 (eps 1e-6 m); row T1 the mirror image. Central differences
  do not settle with eps (6.5e2, 4.8e3, 2.3e4, 4.2e4, 7.5 at eps 1e-4 to 1e-8 m);
- along the Newton direction the residual does not follow the linear model at ANY step length: the departure is
  24.8 times t max|res| from t = 1e-9 to 1e-1 (an exact Jacobian gives a ratio that goes to 0 with t). So the
  direction is not a descent direction, which is why the line search takes 1e-6 and then nothing;
- condition number of the Jacobian 2.5e11.

The accepted states (ys_*.txt), end of year 1 and year 6, head cell:
| run | cell 0 at yr 1: H [m], b [m] | cell 0 at yr 6 | cells without a channel yr 1..6 | parts yr 1..6 | failed solves, 6 yr |
|---|---|---|---|---|---|
| WC, step, law face, kappa 0 | 0.0040, 77.6 | 0.0753, 8.9 | 0 0 0 0 0 0 | 4 12 4 4 2 2 | 19 |
| WC, step, linear three-cell (upwind2), kappa 0 | 0.0034, 93.5 | erased (H 0, b label) | 0 1 1 1 1 1 | 4 1 1 1 1 1 | 3 |
| WC, centered, face sections (default) | 0.0056, 98.1 | erased | 0 0 0 1 1 1 | 5 1 1 1 1 1 | 4 |
| Wong and Parker, step, law face, kappa 0 | erased in year 1 | erased; cell 1 erased too | 1 1 1 1 1 2 | 17 2 1 3 1 1 | 10 |

In every run that goes well the head cell's channel fills and is ERASED (it becomes a cell without a channel, for which
`_faces` hands the cell's own load across the face, `plain`). Under Wilcock and Crowe with the law face it is not
erased in six years: its bank height stays at 1 to 4 mm through year 2 (0.0040, 0.0010, 0.0036 m before solves 9, 12,
20) while its width falls 77.6, 45.7, 5.1 m, and by year 6 it has a channel 8.9 m wide with a 7.5-cm bank that
carries 9.7e-4 m3/s across its face against a supply of 4.36e-3 m3/s and an own capacity (Qc + Qf) of 4.06e-3.
So the failing solves sit on a head cell whose channel is almost gone and does not go.

### 5. What the first evaluation of a failing solve looks like: the width ratio

Command: `timeout 60 python first_residual.py state_wc_law_k0_y2_s{12,20}.npz state_wc_law_k0_y3_s30.npz > first_residual.txt`

`_reduced` puts the width on its own equation at every trial state (`_width`, here `_width_relaxed = True`). At the
accepted state before solve 12 (dt 0.25429 yr), with h and H unchanged:

| | b cell 0 [m] | (b_2/b_0)^(1/4) | face Qc below cell 1 [m3/s] | face/own cell 1 | whole-cell residual cell 1 [m] |
|---|---|---|---|---|---|
| widths of the accepted state | 45.69361 | 1.18 (computed by hand from the table: (89.05/45.69)^0.25) | 1.887e-03 | 3.063 | +4.430e-02 |
| widths after `_width` for the step | 0.00967 | 9.788 | 1.752e-02 | 25.003 | +4.318e-01 |

(solver's own residual there +4.345e-01 m; supply 4.357e-03 m3/s). Before solve 20 (dt 0.0636 yr): b_0 5.10092 -> 0.00718 m
(its floor 2H = 0.007185 m), factor 10.445, face below cell 1 2.180e-03 -> 1.157e-02 m3/s, residual +1.3e-02 -> +7.1e-02 m.
Before solve 30 (year 3, dt 0.509 yr) b_0 is 0.729 m and the factor 3.1: the same cell, less extreme.

Reading of the code (`_faces`, `carried`): at kappa 0 the width carried to the face below cell i is
b_i (b_i/b_u)^(1/4) (b_d/b_i)^(1/4) = b_i (b_d/b_u)^(1/4); at a head, (b_0 b_1)^(1/2). As the channel of the cell ABOVE
narrows towards its least width 2H (mm here), the face below cell i grows without bound (sensitivity to b_u as
b_u^(-5/4)), and the head's own face goes to zero with an infinite slope. The floor inside the ratio is
`_face_log_floor` = 1e-12, far below any width.

Also seen in these tables: the face below the head cell carries NO floodplain load (face Qf 0.000e+00) while the head
cell's own load is mostly its floodplain's (Qf 1.202e-04 of 1.329e-04 m3/s before solve 12; 3.345e-03 of 4.06e-03 at
year 6): the depth of water over the floodplain is carried linearly (head: mean of cell 0, +0.19 m, and cell 1,
-1.04 m), is negative at the face, and the law gives nothing. With the channel width at the face (b_0 b_1)^(1/2), the
head cell cannot pass its supply on: c_B (out - in) of cell 0 is -1.05e-01 m per 0.254 yr.

These are two candidate mechanisms; they are tested apart below by switching each off (variants.py).

### 6. Instrument: variants of the law face (variants.py), checked before use

Command: `timeout 500 python variants_check.py > variants_check.txt`. `variants.install(s, width, rs, fp)` replaces the
instance's `_faces` with a copy of the solver's "law" branch in which each carried quantity can go to the face another
way (ratio = the solver's; linear = same three-cell weights on the values; own = the cell's own; mean2 = mean of
the cell and the cell below).
- With the solver's choices it is the solver: max|res difference| 0.000e+00, max|J difference| 0.000e+00 at
  state_wc_law_k0_y2_s12.npz.
- Each variant changes the residual (4.1e-05 to 3.7e-03 m at an uneven state; fp_own 6.1e-10 m there, where the
  floodplains are barely wet), and its Jacobian agrees with central differences to 1.9e-06 to 2.6e-06 of the largest
  entry, over the entries that the variant changes.

### 7. Switch-off experiment, 30 model years (fixed years, not wall time)

Command (each): `timeout 1500 python run_years.py <variant> 30 > years30_<variant>.txt` (four at a time; Wilcock and Crowe,
standard step, kappa 0; `solver:law` and `solver:upwind2` are the solver's own rules untouched, `default` is centered +
face sections). FINAL lines of those files:

| variant (what changes against the solver's law face) | parts | solves | failed solves | Newton iterations | cells without a channel at 30 yr |
|---|---|---|---|---|---|
| solver:law (the solver itself) | 60 | 85 | 25 | 1432 | 0 |
| base (my copy, solver's choices; instrument check) | 60 | 85 | 25 | 1432 | 0 |
| **w_linear** (b and W by the three-cell weights on the values, not ratios) | 41 | 51 | **10** | 445 | 2 |
| **w_own** (b and W the cell's own) | 40 | 49 | **9** | 497 | 2 |
| w_mean2 (b and W the mean of the cell and the cell below) | 56 | 78 | 22 | 852 | 2 |
| rs_linear (hydraulic radius and slopes linear, widths by ratios) | 57 | 80 | 23 | 1205 | 1 |
| fp_own (floodplain depth the cell's own) | 52 | 75 | 23 | 1238 | 0 |
| w_mean2+fp_own | 54 | 74 | 20 | 773 | 2 |
| all_linear (widths, radius, slopes all linear) | 38 | 46 | 8 | 585 | 2 |
| solver:upwind2 (linear three-cell face on loads) | 43 | 56 | 13 | 506 | 2 |
| default (centered, face sections) | 34 | 38 | 4 | 263 | 1 |

No solve in any of these runs failed by a refused first state (0 in every row).
Reading: taking the WIDTH off the ratio rule (w_linear, w_own) takes the failed solves from 25 to 10 or 9, at or below
the linear face (13). Taking the stress arguments off the ratio rule while the width stays on it (rs_linear) does
not (23). Letting the head cell's floodplain load out (fp_own) does not (23). The mean of two cells for the width
(w_mean2) does not (22): not diagnosed; the checklist records that a two-cell mean under the standard step leaves
the channel's shape to the energy equation, which may be the same thing here (not measured).

(Same table, one more row, from years30_w_mean2_rs_linear_fp_own.txt: w_mean2+rs_linear+fp_own: parts 83, solves 135,
failed 52, Newton iterations 1908, cells without a channel 4. Worse than the solver's law face.)

Instrument note: the first launch of the second batch waited on a `ps | grep run_years.py` loop that matched its own
command line and never started; stopped, and relaunched through batch.sh with a done-marker file. No results lost.

### 8. Sixty years, the other law, the other kappa (batch2.list through batch.sh)

Command (each line of batch2.list): `LAW=<law> KAPPA=<kappa> timeout 1500 python run_years.py <variant> <years> >
years<years>_<law>_k<kappa>_<variant>.txt`. run_years.py now also reads (does not change) the least face load
(Qc + Qf) over all trial states. FINAL lines:

Wilcock and Crowe, kappa 0, **60 yr**:
| variant | parts | solves | failed | Newton iterations | cells without a channel | least face load in a trial state [m3/s] |
|---|---|---|---|---|---|---|
| base (solver's law face) | 90 | 115 | 25 | 1531 | 0 | 6.5e-21 |
| w_linear | 71 | 81 | **10** | 510 | 2 | 4.7e-17 |
| w_own | 75 | 91 | 16 | 698 | 2 | 3.5e-17 |
| all_linear | 97 | 133 | 36 | 1547 | 4 | **-4.1e-01** |
| solver:upwind2 | 73 | 86 | 13 | 571 | 2 | 1.1e-18 |
| default | 67 | 73 | 6 | 466 | 1 | 1.0e-04 |

When the failures happen (cumulative failed solves at years 1, 2, 3, 6, 10, 20, 30, 40, 50, 60; from the same files):
- base: 4, 13, 16, 19, 20, 21, 25, 25, 25, 25. Head cell at those years: never erased; H 0.004, 0.104, 0.086, 0.075,
  0.075, 0.075, 0.080, 0.079, 0.079, 0.079 m; b 77.6, 0.73, 1.95, 8.9, 14.0, 21.3, 5.4, 9.3, 13.0, 16.4 m.
- w_linear: 4, 4, 4, 4, 4, 10, 10, 10, 10, 10. Head erased in year 2, in one part.
- w_own: 3, 3, 3, 3, 3, 9, 9, 9, 9, 16. Head erased in year 2, in one part.
- solver:upwind2: 3, 3, 3, 3, 3, 12, 13, 13, 13, 13. Head erased in year 2, in one part.
- default: 4, 4, 4, 4, 4, 4, 4, 4, 6, 6. Head erased between years 3 and 6.

So of the law face's 25 failed solves in 60 yr, 4 are the startup that every face shares, **15 fall in years 2 to 6**,
where every other face (and the law face with its width off the ratio rule) fails none, and 6 fall later (years 7 to
30), where the linear face fails 10 (years 11 to 30) and the width variants 6. The excess is the head cell in years
2 to 6.

Other law and other kappa, **30 yr** (parts | solves | failed | least face load in a trial state):
| | base | w_linear | w_own | solver:upwind2 |
|---|---|---|---|---|
| Wilcock and Crowe, kappa -1 | 117, 198, **81**, 1.7e-26 | 48, 63, **15**, 4.7e-23 | 54, 72, **18**, 6.0e-18 | 45, 60, 15, -3.3e-04 |
| Wong and Parker, kappa 0 | 54, 68, 14, 0 | 76, 111, **35**, 0 | 55, 69, 14, 0 | 63, 88, 25, -2.8e-02 |

- At kappa -1 the law face is much worse (81 failed in 30 yr) and both width variants cure it (15, 18): at kappa -1 the
  ratio is (b_i/b_u)^(1/2), a stronger power of the vanishing width above than kappa 0's (b_d/b_u)^(1/4).
- Under Wong and Parker the solver's law face is already at 14, w_own leaves it there (14), and **w_linear makes it
  worse (35)**. all_linear makes Wilcock and Crowe worse at 60 yr (36) and brings negative loads back (-0.41 m3/s).
  So "carry everything linearly" is not the fix, and w_linear is not safe across laws.

### 9. A floor inside the width ratio (batch3.list): the count of failed solves is a noisy measure

Variants `w_floor1`, `w_floor10`, `w_floor100`: the solver's ratio rule for b and W with a floor of 1, 10, 100 m
inside the ratios in place of 1e-12 (everything else the solver's). FINAL lines of the files named as in section 8:

| | floor 1e-12 (base) | 1 m | 10 m | 100 m |
|---|---|---|---|---|
| Wilcock and Crowe, kappa 0, 60 yr: parts, failed | 90, 25 | 64, **5** | 82, 22 | 71, 9 |
| Wong and Parker, kappa 0, 30 yr: parts, failed | 54, 14 | 65, 26 | 105, 54 | 75, 27 |
| Wilcock and Crowe, kappa -1, 30 yr: parts, failed | 117, 81 | not run | 41, 7 | not run |

The count is NOT monotone in the floor (5, 22, 9 under Wilcock and Crowe; 26, 54, 27 under Wong and Parker). One
trajectory per variant, and each variant follows its own trajectory (cells close at different times), so a
difference such as 9 against 16 failed solves between two variants is inside the scatter and I do not read it.
What is outside the scatter and traced to a mechanism: the 15 failed solves of years 2 to 6 at kappa 0 and the 81
at kappa -1, which every variant that bounds or removes the width ratio takes away.

### 10. Controlled test: the SAME 15 failing solves under each variant

Command: `timeout 900 python replay_variants.py <variants> state_wc_law_k0_y[2-5]_*.npz > replayvar_{1,2,3}.txt`. The 15
solves that failed in years 2 to 5 of the solver's law-face run (Wilcock and Crowe, kappa 0), each restarted from
its own saved state with its own step, by the solver's `_newton` (tol 1e-6 m, 50 iterations). TOTAL lines:

| variant | converged of 15 |
|---|---|
| base (solver's law face) | **0** |
| w_own (width the cell's own) | **15** |
| w_linear (width by the three-cell weights, linearly) | **15** |
| w_mean2 (width the mean of two cells) | **15** |
| w_floor1 (width ratios with a 1 m floor) | **15** |
| rs_linear (hydraulic radius and slopes linear; width still by ratios) | 3 |
| fp_own (floodplain depth the cell's own; width still by ratios) | 0 |

Same states, same steps, one thing changed at a time. Every variant that removes or bounds the ratio of WIDTHS
converges all 15; changing how the stress arguments are carried (hypothesis 1) converges 3; letting the head cell's
floodplain load out converges none.

### 11. One failing solve, iteration by iteration

Command: `timeout 600 python trace_iter.py state_wc_law_k0_y2_s12.npz base 5,12,20,23 > trace_s12_base.txt`

| iteration | max residual [m], row | H cell 0 [m] | b cell 0 [m] | b_0/(2 H_0) | (b_2/b_0)^(1/4) | face/own, cell 1 | face/own, cell 2 | cond(J) |
|---|---|---|---|---|---|---|---|---|
| 0 | 4.3e-01 T1 | 1.026e-03 | 9.670e-03 | 4.71 | 9.8 | 25 | 1.27 | 2.1e+05 |
| 1 | 2.1e-01 T2 | 1.847e-03 | 3.695e-03 | 1.000 | 12.4 | 26.5 | 1.43 | 7.0e+04 |
| 5 | 7.9e-02 G2 | 3.938e-04 | 7.876e-04 | 1.000 | 18.2 | 40.6 | 1.68 | 8.3e+05 |
| 12 | 5.8e-02 G2 | 5.449e-05 | 1.090e-04 | 1.000 | 29.9 | 48.7 | 3.88 | 4.7e+07 |
| 20 | 1.1e-02 T2 | 2.170e-06 | 4.341e-06 | 1.000 | 67.2 | 57.3 | 60.9 | 2.7e+10 |
| 23 | 7.7e-03 T2 | 1.008e-06 | 2.017e-06 | 1.000 | 81.5 | 64.9 | 81.2 | 1.3e+11 |
| 24 to 34 | 1.71e-03 to 1.63e-03 F3 | 9.4e-08 to 4.0e-07 | 8.073e-07 | 4.3 to 1.006 | 102.4 | 75 | 114 | 1.3e+09 to 7.8e+11 |

- From iteration 1 the head cell's width sits ON its least value, b_0 = 2 H_0 (ratio 1.000), so the width is the
  bank height, and the iteration walks the bank height of the head cell from 1 mm towards zero: 1e-3, 4e-4, 5e-5,
  2e-6, 1e-6, 4e-7 m. The solve is trying to close the head channel (which the other faces do in year 2, in one part).
- As it does, the width ratio in the face below cell 1 grows 9.8 -> 102, that face carries 25 -> 75 times the cell's
  own load, the face below cell 2 1.3 -> 114 times, and the condition number of the Jacobian goes 2e5 -> 1e11.
- **The Jacobian is accurate** (hypothesis 2 refuted): at iteration 5 the largest difference from central
  differences over the columns of cells 0 to 5 is 2.3e-04 against a largest entry of 1.05e+02 (eps 1e-6 m; 6.6e-05
  at eps 1e-7), at iteration 12 9.2e-04 against 5.16e+02 (eps 1e-7). At iterations 20 and 23 it still agrees at
  eps 1e-7 m (18.9 against 1.9e+04; 196 against 4.2e+04) but not at eps 1e-6 or 1e-5 m (2.2e+03, 1.2e+04; 6.9e+03,
  3.6e+04): the derivative with respect to the head's bank height changes by its own size over 1e-6 m, because H_0
  itself is 1e-6 to 2e-6 m and the face goes as H_0^(-1/4). The linear model that Newton uses holds only over a
  distance of the order of H_0, which is going to zero. That is a singular point of the face rule, not a
  differencing error.
- At the end (stuck_y2_s12.txt, section 4) the bank height is 4e-7 m, the line search turns down trial states with
  the bank upside down (2 to 4 per iteration, "h <= 0 or bank <= 0" in replay_y2_first.txt), and the one-sided
  derivatives differ by four orders (-2.92 against -4.636e+04): the iteration is pressed against H_0 = 0, where
  max(H, 0) and the least width have their corner. The corner is where it ends up; the ratio is what took it there.
- No trial state was refused for a rising energy line or a negative load in this solve (section 3), and the sign
  pattern of the floodplain depth at faces 0 to 5 did not change through the solve (- - + + - +): no wet/dry edge was
  crossed at a face (that part of hypothesis 3 refuted for this solve).

### 12. The kink of Wilcock and Crowe at phi = 1.35 (hypothesis 3, first part)

Command: inline python calling `GravelClosure(D=0.03, transport_law="wilcock_crowe").dimensionless_transport` either
side of phi = 1.35 (tau*_r = 0.036). q* just below 2.03464040e-04, at and above 2.03550524e-04: the two branches do
not quite meet, a JUMP of 4.25e-04 of the value (the published coefficients, rounded). Slope ratio above/below
1.00138 (step 1e-7). Logarithmic slope d ln q*/d ln phi: 9.000 below 1.35, 8.889 at 1.36, 6.550 at 1.67 (the
self-formed channel sits at phi = 1.667).
In the traced solve the cells' phi crossed 1.35 (cell 1: 1.442 -> 1.338 between iterations 0 and 1; cell 2 between
iterations 13 and 15) while the residual went on falling, and the 15 failing solves converge with only the width
rule changed (section 10). So the join is not what fails these solves. It is a latent defect all the same: a jump of
4.25e-04 in a load of order 5e-04 m3/s is 2e-07 m3/s, times c_B of a 1-yr step (97 s/m2; my arithmetic, not a run) about 2e-05 m, above the
solver's tolerance of 1e-06 m. Not tested: whether any solve stalls on it.

### 13. Wong and Parker with the width off the ratio rule: a stall after year 30 (negative result)

Commands: `LAW=wong_parker KAPPA=0 timeout 1500 python run_years.py <variant> 60` (batch3.list) and
`timeout 400 python wp_own_stall.py w_own 120 > wp_own_stall.txt`.
- Wong and Parker, kappa 0, 60 yr: base (solver's law face) parts 84, solves 98, failed 14; solver:upwind2 parts 96,
  solves 124, failed 28 (least trial load -5.5e-02 m3/s).
- w_own: 30 yr parts 55, failed 14 (as base); by year 40 parts 653, solves 1134, failed 481. w_floor10: by year 40 parts
  492, solves 856, failed 364. At 60 yr (FINAL lines): w_own parts 2034, solves 3588, failed 1554; w_floor10 parts 1920, solves 3411, failed 1491.
- wp_own_stall.txt: at year 30 cells 0, 1, 2 have no channel and cell 3 has a channel 6.2 m wide with a 0.25-m bank.
  Year 32 takes 7 parts and closes cell 3; in year 33 the set of cells without a channel goes [0 1 2 3] -> [1 4] ->
  [1 3 4], channels form again in cells 0 and 2 (b 210 and 196 m at the end of the budget), and step lengths fall to
  9.5e-07 yr. That is the erase-and-form machinery at the front of closing cells under the sharp threshold. Not
  diagnosed. Whether the solver's own law face meets the same front later is not known from 60 yr (it holds 2 cells
  without a channel from year 6 to 60 and never reaches a third).

## Conclusions

### Mechanism (measured)

The failed solves of the law face under Wilcock and Crowe are the head cell's channel trying to close, against a
face rule that is singular in the width of a closing channel.

1. Which cells, when: cell 0 (the head) and through it the faces below cells 1 and 2, in years 2 to 6. 15 of the 25
   failed solves of the first 60 yr fall there (section 8); every other face rule fails none in those years, and
   erases the head channel in year 2 in one part.
2. Which face quantity: the channel WIDTH carried by ratios. At kappa 0 the width at the face below cell i is
   b_i (b_d/b_u)^(1/4), at the head (b_0 b_1)^(1/2), at kappa -1 b_i (b_i/b_u)^(1/2). The head channel under doubled
   supply fills to a bank of millimeters; the width equation then puts its width on the least width 2H (9.7 mm in the
   first evaluation of solve 12; exactly 2 H_0 from iteration 1). (b_2/b_0)^(1/4) is then 9.8 at the first evaluation
   and 102 at the stall; the face below cell 1 carries 25 and then 75 times that cell's own load (1.75e-02 m3/s
   against a supply of 4.36e-03), the face below cell 2 up to 114 times (sections 5, 11).
3. Which rows: the whole-cell balances of cells 1 and 2 (T1 +4.3e-01 m, T2 -3.7e-01 m at the first evaluation of a
   0.25-yr step), then the energy rows of cells 2 and 3 as the iteration moves 2.2 to 2.6 m of bank into cell 1, then
   the floodplain row of cell 3 at the stall.
4. What Newton does: no refused trial state (0 in the traced solve; 0 solves with a refused first state in any run).
   Each step is accepted by the line search, mostly at damping 0.03 to 0.5, while the head's bank height walks from
   1e-03 to 4e-07 m. The Jacobian is accurate (2e-06 of its largest entry at iteration 5) but the residual's
   curvature in H_0 has the scale of H_0 itself (face ~ H_0^(-1/4)), so the linear model's range shrinks with H_0 and
   the condition number goes 2e+05 -> 1e+11. The iteration ends pressed against H_0 = 0 (bank-upside-down trial
   states turned down, one-sided derivatives -2.9 against -4.6e+04), residual 1.6e-03 m, either out of line search or
   out of its 50 iterations. `_march` then halves the part; the shorter part converges because the width equation
   does not reach the least width in it, and the next longer part fails again. Each failed solve costs 1 to 9 s
   against 0.1 to 0.3 s for a converged one: that is the wall time.
5. Controlled test: the 15 solves that failed in years 2 to 5, restarted from their own states with their own steps:
   solver's law face 0 of 15 converge; with only the width rule changed (own, linear, mean of two, ratio with a 1 m
   floor) 15 of 15 each; with only the stress arguments changed 3 of 15; with only the floodplain depth changed 0 of
   15 (section 10).
6. Why Wong and Parker escapes (partly read, not traced): there the head cell is erased in year 1 (17 parts), and a
   cell without a channel is `plain` in `_faces`: its neighbors use their own values, no ratio. Under Wilcock and
   Crowe the head is not erased in 60 yr: the singular face is a barrier that the closing never gets through, and a
   narrow head channel (b 0.7 to 21 m, bank 7.5 to 10 cm) persists. The law face therefore also computes a different
   river at the head than every other rule (no cell without a channel at 60 yr, against 1 or 2).

### Hypotheses

| hypothesis | verdict | by what number |
|---|---|---|
| 1. steep law + stress carried by ratios overshoots the face | present, not the cause | face/own 2.8 to 4.8 at cell 1 in accepted states is mostly the stress (width factor 1.04 to 2.1, my arithmetic from the widths in state_tables_y2.txt), but rs_linear converges 3 of 15 and leaves 23 failed in 30 yr against 25 |
| 1b (new). WIDTH carried by ratios is singular where a channel closes | **confirmed** | 0 of 15 -> 15 of 15; failed solves in 30 yr 25 -> 9 or 10 (kappa 0), 81 -> 15 or 18 (kappa -1) |
| 2. forward-difference Jacobian inaccurate | refuted | max difference from central differences 2.3e-04 against 1.05e+02 at iteration 5 of a failing solve; variants' Jacobians 2e-06 |
| 3a. kink of the law at phi = 1.35 | refuted for these solves; latent | jump 4.25e-04 of q*, slope ratio 1.0014; crossed without incident; section 12 |
| 3b. floodplain wet/dry edge at a face | refuted for the traced solve | sign of the carried depth at faces 0 to 5 unchanged through 35 iterations; fp_own 0 of 15 |
| 3c (new). corner at H = 0 / least width | where the solve ends, not why | one-sided derivatives differ 1e4-fold only once H_0 is 4e-07 m |
| 4. refused trial states | refuted | 0 refused in the traced solve; 0 first-state refusals in all runs |
| 5. the head cell's width law, shared with the linear face | half: it IS the head cell's closing channel, but the linear face passes it | linear face: 0 failed in years 2 to 10, head erased in year 2 in one part |
| (new) head cell cannot export its floodplain load (carried depth negative) | real, not the cause of the failed solves | face Qf 0 against own Qf 1.2e-04 to 3.3e-03 m3/s; fp_own 0 of 15, 23 failed in 30 yr |
| (instrument) my variants differ from the solver | checked | base variant identical to the solver: residual and Jacobian differences 0.000e+00; 30-yr run identical (60, 85, 25, 1432) |

### Changes to `_faces` tested (by monkeypatch, variants.py)

Both go in the `"law"` branch, in the loop over `("Qc", ...)`, `("Qf", ...)`, at `wF, gw = carried(wid, wq)`.

**A. Width the cell's own (`w_own`).** `wF, gw = wid[i].copy(), (np.ones(i.size), np.zeros(i.size), np.zeros(i.size))`
for both b and W; hydraulic radius, slopes and floodplain depth carried as now. The face load is then
b_i q(R_F, S_F): always positive, no dependence on a neighbor's width.
**B. Width by the same three-cell weights on the values (`w_linear`).**
`wF = wid[i] + 0.5 * (wa * (wid[i] - wid[upc]) + wb * (wq * wid[dn] - wid[i]))`,
`gw = (1.0 + 0.5 * (wa - wb), 0.5 * wb * wq, -0.5 * wa)`. The law is linear in the width, so this is the law's own
shape in b; it is not guaranteed positive (at kappa 0 negative where b_u > 4 b_i + b_d; no negative load occurred in
the runs below).

Failed solves | parts, same model years (FINAL lines of years<N>_*.txt):

| case | solver's law face | A (w_own) | B (w_linear) | linear face (upwind2) |
|---|---|---|---|---|
| Wilcock and Crowe, kappa 0, 30 yr | 25, 60 | **9, 40** | **10, 41** | 13, 43 |
| Wilcock and Crowe, kappa 0, 60 yr | 25, 90 | 16, 75 | **10, 71** | 13, 73 |
| Wilcock and Crowe, kappa -1, 30 yr | 81, 117 | **18, 54** | **15, 48** | 15, 45 |
| the 15 failing solves, replayed | 0 of 15 converge | 15 of 15 | 15 of 15 | not run |
| Wong and Parker, kappa 0, 30 yr | 14, 54 | 14, 55 | **35, 76** | 25, 63 |
| Wong and Parker, kappa 0, 60 yr | 14, 84 | **1554, 2034** (481 failed, 653 parts by year 40) | not run | 28, 96 |

So under Wilcock and Crowe either change brings the law face to the linear face's count or below, and removes the
years-2-to-6 failures entirely. Neither is safe under Wong and Parker: B is worse by 30 yr and A meets a stall at
the front of closing cells in years 32 to 40 that the solver's law face does not meet in 60 yr (section 13). A third
variant, the ratio kept with a floor inside it for widths only, behaves the same way: 5, 22, 9 failed in 60 yr under
Wilcock and Crowe for floors of 1, 10, 100 m, and 26, 54, 27 in 30 yr under Wong and Parker (section 9).

### Not checked

- Anything beyond 60 model years. The 244-yr, 33-failed figure of the question is not reproduced here; 25 of the
  failed solves fall in the first 30 yr, and what the other 8 are (years 60 to 244) I did not look at.
- The failures that all three-cell faces share: the 3 or 4 of year 1 (startup of the doubled supply; same residuals
  under law and linear faces) and those of years 11 to 30 (6 to 10 in every three-cell run). Not diagnosed.
- Why w_mean2 converges 15 of 15 replayed solves but still fails 22 in 30 yr, and why the floor is not monotone.
  One trajectory per variant: differences of a few failed solves between variants are not resolved by these runs.
- The Wong and Parker stall of w_own and w_floor10 after year 30 (section 13): seen, not diagnosed.
- Whether the persistent narrow head channel of the solver's law face, or the erased head of the other rules, is
  the right river. That is a question about the model, not the solver.
- Floodplain relief > 0 and `hydraulic_radius=True` (my copy of the face asserts neither is on); confluences
  (the fill case has none, so `wq` = 1 everywhere and the shared-cell weights are untested in the variants).
- The tapered Wong and Parker law and Parker (1990).
- Wall times: the machine was shared, seconds in the files are not a measure.
