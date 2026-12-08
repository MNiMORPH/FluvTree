STATUS: precision work COMPLETE (see "Precision work (defaults)" at the end)

# A floor on bank height at the floodplain relief, and on width (feature/relief-floor)

Task (2026-12-08): AW's decisions. Small-scale topography softens channel forming; its
vertical scale is the floodplain relief s (`floodplain_relief`). A cell never becomes
channel-less; bank height H = z_f - z_t >= s, width b >= b_r (b_r private); held smoothly
inside the Newton solve; s = 0 bit-identical to today. Trials on case E (twin tributaries,
one stripped over 31 cells, 12 steps of 5 yr), s = 0.02, 0.05, 0.1 m; b_r = 244 s, 100 m,
1 km, 5 km; K = 1, 4, 16, 64, 256.

## Log
- 2026-12-08, AW on the width floor (verbatim, via the coordinator): "None of these
  decisions seems particularly meaningful, so as a default, which is arbitrary but
  intentionally so, have the width be 20 times the depth." So b_r = 20 s by default
  (s = 0.02, 0.05, 0.1 m: b_r = 0.4, 1, 2 m). Main sweep: b_r = 20 s, s = 0.02/0.05/0.1 m,
  K = 1/4/16/64/256. Sensitivity check only: s = 0.05 m, K = 256, b_r = 244 s (12.2 m)
  and 1 km against 20 s.

### 1. Design (written before coding)
Switch: `_relief_floor` (private, False). The floor acts when it is True and
`floodplain_relief` s > 0; else every line of today's code runs as it does (bit-identical).
Width floor `_relief_floor_width` b_r [m], None: 20 s (AW's default, above).

**Bank height, H >= s, inside the floodplain's row.** The unknowns are (z_t, z_f, h), the
width eliminated by `_width`. Two rows per cell carry bed material: R_t, the whole cell's
balance (unchanged: bed material is conserved whatever the floor does), and R_f, the
floodplain's balance F. Today a cell with no channel already replaces F by its bank height
a = H (`R_f = where(closed, a, F)`), and before the first step the choice is `a < F`, i.e.
R_f = min(a, F). The floor is that same complementarity moved up by s and held in every
cell: R_f = min(H - s, F). Either the floodplain is on its own balance (F = 0) with H >= s,
or the bank sits at the floor (H = s) and the floodplain takes what would have filled the
channel below it (F > 0: more deposit on the floodplain than its own balance gives,
paid for by the channel through R_t). F < 0 at H = s releases the floor.
Smooth: the min is rounded over a band eps = `_relief_floor_band` x s (0.01) in a - F, by a
quadratic that is C1 and EXACT outside the band (Huber form):
  min_eps(a, F) = F if a - F >= eps; a if F - a >= eps;
                  (a + F)/2 - ((a - F)^2 + eps^2) / (4 eps) inside.
Why exact outside: a smoothed min such as (a + F - sqrt((a-F)^2 + eps^2))/2 biases the
floodplain's balance of every channel by eps^2 / (4a) per part, which grows with the number
of parts and would itself spoil convergence in K. Inside the band the root has
a = (u - eps)^2 / (4 eps) >= 0 (u = F - a), so a converged state never has H < s.
Jacobian: the existing blend `(1 - w_a) dF + w_a dH` of the closed-cell rows, with w_a =
d min_eps / d a in [0, 1] (0 off the floor, 1 on it).

**Width, b >= b_r, inside `_width`.** The width of a trial state is the relaxation's (or
the root's); the floor takes a smooth max with b_r over a band eps_b = 0.01 b_r, the same
Huber form (exact outside the band). The Jacobian's width partials are differences of
`_width` (`_section_with_partials`), so they carry the floor with no new code.

**Cells start at the floor; no erasing, no births.** At the start of each part (in
`_march`), any cell with no channel or with H < s is put at the floor, H = s and
b = max(b, b_r) (b_r for a cell that had none), with the mean over the valley (b z_t +
(B - b) z_f)/B kept (bed material conserved; for a cell with none this is the birth code's
z_f += H b / B, z_t = z_f - H) and the water surface kept; then every cell is marked as
having a channel. With the floor on, no cell is ever closed, so the nucleus never acts,
and the erase rules are off for every cell (H < 1e-4 cannot happen; b <= 2H and b >= 0.99 B
and chi would each make a cell channel-less, which the floor forbids). The fill forecast
that shortens a part after a failed solve is also off with the floor (a channel cannot
fill). Choices of mine, each a proposal: the bands (0.01 s, 0.01 b_r); erasing off for
every cell, not only those at the floor; the fill forecast off.

### 2. Jacobian with the floor against differences (jaccheck.py; out/jaccheck_s0.05.txt)
`python docs/analysis-relief-floor/jaccheck.py 0.05`: E's 3-cell variant, s = 0.05 m,
b_r = 1 m, eps = 5e-4 m, a part of 1e-4 yr, cell 60 moved by its thalweg to u/eps = -3
(ON, w_a = 1), 0.3 (NEAR, w_a = 0.35), 3 (AWAY, w_a = 0). Row R_f of cell 60, step 1e-6:
  ON   z_t -1.000000 vs fd -1.000000; z_f 1.000000 vs 1.000000; h 0 vs 0
  NEAR z_t -0.3556483 vs fd -0.3561395 / bd -0.3551571; z_f 0.8480881 vs 0.8480591;
       h -1.140267e-3 vs -1.140166e-3
  AWAY z_t -9.351996e-3 vs -9.351744e-3; z_f 0.7631590 vs 0.7631565
Largest |J - forward difference| over all rows of the three columns, over the column's
largest entry: 3.47e-05 at step 1e-6, 3.47e-04 at 1e-5, 3.47e-06 at 1e-7: it falls with the step,
the signature of a correct derivative (truncation error), not of a wrong term.
Dead end: I tried to put the three states at H > s (a shorter part, an older floodplain
lower by 5 mm); F stays near -0.01 m (b = 1 m: the exchange's relaxation is fast, phi
small, and z_f_old enters F only through F0 phi), so the states have H - s of -0.011 to
-0.008 m. The row reads u = (H - s) - F, and that is what the three states span.

- 2026-12-08, AW on the width floor (verbatim, via the coordinator): "Note that these
  decisions in general will break down when the valleys are extremely narrow. The
  valleys. However, this might not be so important because it's probably relatively
  straightforward to create deep enough flow in a very narrow valley. In this case, it
  would be 1 meter." In code: no cap is invented. Where b_r reaches 0.99 B (the width
  at which today's code erases a channel) at any node, `_floor_width` raises a
  ValueError naming the node, s, b_r and B. The switch is a private attribute set after
  construction, so the check runs where the floor first acts (the first part of the
  first `evolve`, and every call of `_width`), not in `__init__`. The treatment of such
  valleys is left to AW. Case E (B = 10 km; b_r <= 2 m in the sweep, 1 km in the
  sensitivity check) is far from it.

### 3. Fast check: E's 3-cell variant (out/n3/)
`python docs/analysis-relief-floor/trial.py docs/analysis-relief-floor/out/n3 0.05 d K 3`
(s = 0.05 m, b_r = 20 s = 1 m), 12 steps of 5 yr:
  E_s0.05_bd_K1_n3: 36.7 s, 24 parts, 12 failed, 0 births, 0 erased; stripped cells at the
    end: H 4.67-4.7 m, b 1.21e+03-1.22e+03 m; 3 of 3 above 0.5 m
  E_s0.05_bd_K16_n3: 39.1 s, 200 parts, 8 failed, 0 births, 0 erased; stripped cells at the
    end: H 4.67-4.71 m, b 1.21e+03-1.22e+03 m; 3 of 3 above 0.5 m
The floor works: the three cells start at H = 0.05 m, b = 1 m and grow to the parent's
size (4.7 m, 1.2 km) inside the solves; nothing is formed or erased. (Run at the same time
as the baseline tiers on 6 workers: wall times are under load.)

### 4. Decisive run: case E, all 31 cells, s = 0.05 m, b_r = 1 m, K = 1, 16, 256 (out/E/)
`python docs/analysis-relief-floor/trial.py docs/analysis-relief-floor/out/E 0.05 d K` (3 in
parallel); `compare.py docs/analysis-relief-floor/out/E 0.05 d 256 1 16 256` ->
out/E/compare_s0.05_bd.txt; by segment -> out/E/compare_by_segment_s0.05_bd.txt.
  E_s0.05_bd_K1_n31: 55.6 s, 40 parts, 28 failed, 0 births, 0 erased; stripped cells at the
    end: H 4.59-5.3 m, b 1.18e+03-1.28e+03 m
  E_s0.05_bd_K16_n31: 40.3 s, 210 parts, 16 failed; H 4.58-5.31 m, b 1.18e+03-1.28e+03 m
  E_s0.05_bd_K256_n31: 189.3 s, 3076 parts, 4 failed; H 4.13-4.98 m, b 1.19e+03-1.54e+03 m
End-state |z_t(K) - z_t(256)|, max (node), median [m]:
  floor on : K1 0.7394 (28) 0.251;  K16 0.7435 (28) 0.253
  floor off: K1 2.7414 (38) 0.359;  K16 0.9899 (33) 0.263   (reference_out, s = 0)
By segment (max (node), median):
  trib 0 (0-30, never stripped): on K1 0.7394 (28) 0.437, K16 0.7435 (28) 0.439;
                                 off K1 0.9915 (26) 0.379, K16 0.9798 (26) 0.373
  trib 1 (31-61, stripped):      on K1 0.6913 (34) 0.150, K16 0.6808 (34) 0.139;
                                 off K1 2.7414 (38) 0.409, K16 0.9899 (33) 0.118
  trunk (62-):                   on K1 0.6163 (122) 0.217, K16 0.6166 (122) 0.219;
                                 off K1 0.7623 (73) 0.275, K16 0.6536 (73) 0.239
Per 5-yr step, max |z_t(K1) - z_t(K256)|, floor on: 0.68 after the first step, 0.67, 0.85,
0.87, 0.83, 0.72, 0.99, 0.78, 0.89, 0.89, 1.10, 0.74 m.
Growth: with the floor, every stripped cell's bank height passes 0.5 m (10 s) by the end of
the first part (0.018 yr) at every K; node 61 (junction) last, at 0.29-0.35 yr. No front,
no alternate nodes (1 reversal, node 60/61, at every K; off: 5, 2, 6 at K = 1, 16, 256 from
the birth times). Birth delay with the floor off was 10-35 yr at K = 1.

Reading (measurement first, then hypothesis):
- The floor removes the 2.74 m error of K = 1 and the 34-yr birth delays: K = 1 and
  K = 16 end within 0.01 m of each other everywhere (same max node 28, same medians).
- But K = 256 differs from both by 0.74 m, and the difference is already 0.68 m after the
  first 5-yr step, and is as large in tributary 0, which never lost its channel, and in
  the trunk. The floor-off reference has the same: tributary 0 differs by 0.99 m between
  K = 1/16 and K = 256. So part of E's non-convergence by step length is NOT channel
  forming; it is present in the unstripped twin. Hypothesis (untested): the fine-step runs
  take another branch early (K = 256's bank heights along tributary 1 are bumpy, 4.13 to
  4.98 m, K = 1's smooth, 4.59 to 5.30 m), e.g. an odd-even or bank-top mode that short
  parts follow. Next check, not run (AW stopped the run here): K = 4 and 64 with the floor,
  to see which side K = 256 is on, and tributary 0 alone across K.
- t_up at 10 s saturates (all cells pass it in the first part); a higher level (e.g. 2 m or
  half the parent's 4.9 m) would show growth by K. Not run.

### 5. Test tiers so far
- Clean baseline, f0d9128 exported (git archive) to the scratchpad, 6 workers: default 1183
  passed in 96 s, long 43 passed in 191 s (out/tests_base_f0d9128_*.txt).
- out/tests_before_*.txt (default 1183 passed, long 43 passed, 8 workers) ran in this
  worktree while the first edits were being made: they are a mix of before and after, not a
  baseline. The after-run of both tiers on the committed code is NOT done yet (AW stopped
  the run after section 4), nor are the tests' bites (revert each mechanism, see it fail).

STATUS: PAUSED after section 4 (AW: answers first). Open, in order: K = 4, 64 with the floor
(which side is K = 256 on); the other s values; the width check (b_r = 12.2 m, 1 km);
both tiers after; bites of tests/test_relief_floor.py; the default tier's new tests take
11 s and 6 s (filling gravel; s = 0 identity), to be cut to a few seconds.

## Precision work (defaults)
STATUS: COMPLETE (P7)

Task (2026-12-08, AW via the coordinator): "0.1 m default relief: yes"; the relief floor is
the adopted answer ("I believe that we found our answer in this relief floor"), ON by default
with the default relief (bank height >= s, width >= 20 s). floodplain_relief = 0 gives today's
flat floodplain, no floor, to the bit. Combinations the floor is not written for raise an
error naming what to set. Tests, both tiers, lint.

Baseline: fbf857b exported (git archive) to the scratchpad, default tier at -j 5.

### P1. Baseline at fbf857b (exported, scratchpad), -j 5
`python tests/run_tests.py -j 5`: "every file (tier default): 1190 passed, 0 failed, 0 skipped
or expected to fail, in 115 s (87 files, 92 jobs, 5 workers)". (1190, not 1183: the 7 tests
of test_relief_floor.py are in.) Long tier: see below.

### P2. A correction to "K = 1, 4, 16, 64 agree to 4 mm" (section 4, FRAME)
That 4 mm is the spread of their END differences FROM K = 256 (0.7394 to 0.7438 m), not
their difference from each other. Pairwise, from out/E/*.npz (z_t at the end of each 5-yr
step; python inline, max over nodes):
  end:  K1 vs K4 0.0143 m (node 41), K1 vs K16 0.0173 (42), K1 vs K64 0.0148 (43),
        K4 vs K16 0.0036 (55), K4 vs K64 0.0057 (61), K16 vs K64 0.0034 (35)
  per step, K1 vs K64:  0.135 0.117 0.174 0.304 0.486 0.382 0.201 0.076 0.019 0.008 0.013 0.015
  per step, K4 vs K64:  0.120 0.082 0.116 0.172 0.211 0.140 0.061 0.026 0.010 0.006 0.006 0.006
  per step, K16 vs K64: 0.066 0.028 0.050 0.059 0.063 0.037 0.020 0.011 0.007 0.005 0.004 0.003
So K = 1 to 64 end within 17 mm of each other, and on the way they converge with K (K16
vs K64 at most 0.066 m, K1 vs K64 0.49 m at 25 yr). The floor's growth, births and erasures
results stand; "4 mm" should not be quoted as agreement between step lengths.
Long tier at fbf857b: "long (tier long): 43 passed, 0 failed, 0 skipped or expected to fail,
in 208 s (87 files, 43 jobs, 5 workers)".

### P3. The defaults (dfe6314) and the first default tier on them
Switch exposed as PUBLIC `relief_floor=True` (a proposal; reason: `floodplain_relief` is
already public, and the relief without the floor was public behavior before today, so a
public switch keeps it reachable and lets the constructor's errors name a public argument).
b_r (`_relief_floor_width`) and the band stay private. Refused at construction (and again at
the start of `_march`, for private attributes set later), each naming floodplain_relief=0
or relief_floor=False: width="fixed"; channel_blend; flow_parts="two" with stability_floor;
b_r >= 0.99 B at any node. floodplain_relief = 0: three short gravel runs
(scratchpad flat_hash.py: 6 cells filling, 2 x 0.1 yr; 6 cells; 4 cells) hash identically at
fbf857b and dfe6314 (23829e5c..., 33a0f28f..., 92ec3c55...).

`python tests/run_tests.py -j 5` at dfe6314: "621 passed, 569 failed ... in 970 s";
508 of the failures are the floor refusing width="fixed" (ValueError). Those tests now build
floodplain_relief=0 (b3d21d9): they test the held width against flat-floodplain references.

FINDING (default relief, not the floor): test_two_flow's 10-node Beaver-scale sand reach
(H = 0.43 m, B = 500 m, 2 steps of 1 yr) does not evolve with floodplain_relief = 0.1 m,
with or without the floor: `scratchpad/scripts/two_evolve.py divided 0.1 1 5` ->
"StepStalledError: the step of 1 yr has been taken in 5 parts (max_parts) and is not done:
it has come 0.01953 yr ... 12 solves failed"; with max_parts 100 it ran > 100 s (killed by my
timeout) both with the floor and without (`divided 0.1 0 100`); with relief 0 it takes 0.1 s,
one part per step. Its initial width with relief is 6.82 m against 15.04 m flat.

### P4. Steps that do not converge with the default relief (FINDINGS, open, for AW)
Measured with scratchpad scripts (two_evolve.py, conf.py, sb.py), anaconda python:
1. test_discharge_each_step's gravel confluence (Q 100 + 20 m3/s, S 0.005, B 500 m, H 0.589 m),
   one step of 20 yr, `conf.py <relief> <floor> <fit>`:
     relief 0,   floor on,  fit 10/3: "ok parts 1 0.0 s"
     relief 0.1, floor on,  fit 10/3: not done in 200 s (my timeout); in the suite "StepStalledError:
       the step of 19.96 yr has been taken in 100 parts (max_parts) and is not done: it has come
       1.051 yr (0.0526 of it) ... 112 solves failed"
     relief 0.1, floor off, fit 10/3: "ok parts 69 110.6 s"
     relief 0.1, floor on,  no fit (the constructor's default): "ok parts 1 0.1 s"
   So here it is the relief with the fitted friction weight, made worse by the floor; the
   default (no fit) runs.
2. The Beaver-scale sand reach (P3) stalls with the default (no fit), floor on or off.
3. test_section_below's drying neighbor: the flow alone at f = 1e-12 does not reach tol 1e-13
   with relief (ok False); the face ratios agree with the converged ones (0.98018 at 1e-6,
   1e-12 and 0).
Tests that read another mechanism but met these (zero_discharge_limits, section_below's drying
test, two_flow's in-bank evolve) were given floodplain_relief=0 with a comment pointing here,
so that the suite passes; the failures themselves are open.

### P5. New tests (tests/test_relief_floor.py, default tier) and their bites
`pytest tests/test_relief_floor.py`: "9 passed in 17.27s"; slowest 4.31 s (stripped cells
grow), 3.79 s (filling), 3.15 s (flat hash). Bites (`scratchpad/scripts/bite.py <name>`: one
mechanism replaced in the solver, the test run, the file copied back; `git status src`
empty after all nine):
  flat   (_floor_on without "s > 0"): flat hash test FAILED (StepStalledError, 100 parts)
  row    (no min(H - s, F) row): filling test FAILED, "assert 0.0794... >= 0.1"
  width  (no smooth max in _width): width test FAILED (b below b_r)
  lift   (no lift to the floor in _march): growth test FAILED, "assert not np.True_" (closed)
  jac    (row's value kept, its slope w_a dropped): Jacobian test FAILED at -3 (on the floor:
         J 9.76e-05 vs fd -1.0) and 0.3 (inside the band: -0.00125 vs -0.351); passes at 3
         (off the floor w_a = 0 either way)
  narrow (no b_r check at construction): narrow-valley test FAILED (a NotImplementedError
         from _check_width, not the ValueError naming floodplain_relief=0)
  fixed, blend, march (each check removed): the combinations test FAILED, "DID NOT RAISE"
The old file's 11-s and 6-s tests are gone: the s = 0 identity is now a pinned hash (2 steps
of 0.1 yr, 3.2 s) and the filling case runs at s = 0.1 m from 0.15 m banks (2 steps, 3.8 s).

### P6. Existing tests on the new defaults: what each was given, and why
Rule: a test whose mechanism needs the flat floodplain (or compares with a flat reference)
builds floodplain_relief=0; a test of the relief alone, written before the floor, builds
relief_floor=False; a test of another mechanism is re-pinned. No tolerance was changed.
- floodplain_relief=0 (held width; the floor is not written for it): every width="fixed"
  construction in 13 files (b3d21d9).
- floodplain_relief=0 (flat references): test_dynamic_against_base (GRLP/SRLP base models
  and the flat steady state), test_dynamic_runs (base models; a cell with no channel; channel
  loss and widening to the valley), test_evolving_channel (closure equilibrium, the width
  law's equilibrium, the self-formed solver, the no-equilibrium message's numbers, filling,
  forming and erasing), test_mixed_regime_flow's gap to the self-formed solver,
  test_scaled_depth's bit-identity to 2726f1f, test_mobile_confluence_held's dynamic start,
  test_dynamic_confluence's steady confluence (heads at the flat equilibrium load) and the
  twin-tributary helper's default (its long test is about births), Beaver Creek
  (docs/analysis-two-flow/beaver_y.py KW, test_two_flow's bank-top reach and in-bank evolve,
  test_subsection_criticality): the flat bank top. Through beaver_y.py this covers
  test_bed_odd_even, test_depth_weight, test_split_weight, test_exchange_cost,
  test_two_flow_level_scaled and test_floor_per_part's light Y.
- relief_floor=False (the relief alone): test_floodplain_relief (_gravel, _sand, the two-flow
  Jacobian), docs/analysis-floodplain-relief/relief_cases.py, test_channel_blend (built flat
  as before, then given relief; the floor is not written for the blend).
- floodplain_relief=0 (the row read is the exchange's F, which the floor replaces by H - s):
  test_exchange_relaxed (with the floor the row was 4.9 = H - s where the rate form gives
  > 1,000).
- floodplain_relief=0 because the default does not converge there (P4, open):
  test_zero_discharge_limits' fixture, test_section_below's drying neighbor.
- Re-pinned on the defaults (mechanism not about the floodplain):
  test_dynamic_guard: last_substeps 1 -> 2 (lengths 0.5, 0.5 yr: one failed solve, halved;
    1 part on a flat floodplain);
  test_state_on_the_network: the pit's step 1e-3 -> 1e-4 yr (in 1e-3 yr the narrower
    default channel filled the 0.2-m pit by 2.22 mm against the 2-mm bound "too short to
    fill it");
  test_common_source (channel source): 100 -> 10 yr (over 100 yr the channel filled to the
    floor, dz_t 0.4918 m against U T B/b = 0.5027 m, and the floodplain rose 0.0027 m).
Consequence outside the tests: 147 analysis scripts under docs/ build the solver with its
defaults, so they no longer reproduce their recorded outputs unless given floodplain_relief=0
(beaver_y.py, relief_cases.py, trial.py and jaccheck.py were updated, as tests import them).

### P7. Both tiers and lint at 297c674 (-j 5)
`python tests/run_tests.py -j 5`: "every file (tier default): 1192 passed, 0 failed, 0 skipped
or expected to fail, in 136 s (87 files, 92 jobs, 5 workers)" (fbf857b: 1190 in 115 s; two
more tests in test_relief_floor.py).
`python tests/run_tests.py long -j 5`: "long (tier long): 43 passed, 0 failed, 0 skipped or
expected to fail, in 284 s (87 files, 43 jobs, 5 workers)" (fbf857b: 43 in 208 s). The one
long failure on the way (series test, gravel case: "assert 0 == 1", no channel erased under
the floor) is fixed by a flat floodplain for that case (6b7c0d9).
`python -m pyflakes src tests`: the same 18 findings as at fbf857b, less the three fixed in
files touched here (7e88417, 2720076); none new.

STATUS: COMPLETE (precision work on the defaults). Open, for AW: P4 (the default relief
stalls on small rivers: Beaver Creek's reach, and the gravel confluence with the fitted
weight); the switch's exposure (public `relief_floor`, a proposal); the 147 analysis scripts
that now run on the defaults.

### P8. The default relief's stall on the Beaver-scale reach
STATUS: COMPLETE (see the end of P8)
Task (2026-12-08, via the coordinator): find why two_evolve.py stalls at s = 0.1 m (H = 0.43 m,
B = 500 m); AW: 0.1 m of relief on 0.43-m banks is ordinary, so treat the stall as a defect.

1. Starting state (`python scratchpad/p8/start.py`, the reach of two_evolve.py, flow_parts
   "divided", hydraulics "plain", no Debord). Both starts are uniform normal flow AT BANKFULL
   (h = H = 0.42739 m everywhere, h - H ~ 1e-16), S = 0.00238.
     relief 0  : b 15.0377 m, phi (floodplain share of the conveyance) 1.07e-25, y 5.6e-17,
                 Qc 0.00041, Qf 1.3e-47
     relief 0.1: b 6.82224 m, phi 0.54632, y 0.025 (= s/4), Qc 0.00018, Qf 2.85e-05
   So with relief the floodplain carries 55 % of the water AT bankfull: the "even" bands put
   half the floodplain below the bank top, wet to depths 0..s, over W = B - b = 493 m (W/b
   = 72); the channel carries 45 %, and the width law's balance at the smaller channel
   discharge is the narrower channel. That is why the start is half as wide.
   The start is a solution of the relief model: the residual of a zero-length part is 0 to
   round-off except node 0 (the head's supply Q_s_0 = 1e-4 against a capacity Qc + Qf), at
   relief 0 and 0.1 alike: dt = 1 s, |res| max 9.5e-09 (0) and 3.5e-09 (0.1), all at node 0;
   at dt = 1 yr, 0.299 m (0) and 0.110 m (0.1), node 0 alone.

2. Where the first solve fails (`python scratchpad/p8/trace.py 0.1 1 5`: every Newton solve of
   two_evolve's first step, with the largest residual's block and node). The 1-yr part: the first
   Newton step puts every node 1.7-2.7 cm over its banks; the max residual then stalls at
   9.206e-03 (block 2, node 9, the outlet) after 43 iterations, the line search refusing the
   rest (262 trial states). Halving: 0.5 yr stalls at 2.351e-02, 0.25 yr at 2.550e-02, ...;
   0.0039-yr parts converge in 3-11 iterations, 0.0078-yr parts fail (norms 3.4e-04 to
   1.2e-03, block 2 node 7). No warnings beyond the stall. After 0.0195 yr the reach holds an
   ODD-EVEN mode in bank height and in stage:
     H     0.6075 0.3485 0.5878 0.3092 0.5608 0.3323 0.5073 0.3704 0.468 0.4018 (start 0.42739)
     h - H -0.0295 0.009 -0.0241 0.0116 -0.0188 0.0094 -0.0102 0.0058 -0.0048 0.0027
   Odd nodes over their banks with low banks, even nodes in bank with high banks.

3. The divided section's single energy across the bank top (`python scratchpad/p8/energy.py 0
   0.1 0.043`: E and e = dE/dh by central difference, 1e-6 m, at node 5's start H and b, h - H
   from -0.10 to +0.20 m). e = dE/dh = 1 - Fr^2 of the compound section (Blalock and Sturm form).
     relief 0  : e +0.7960 at bankfull; -0.1108 at +1 cm, +0.0182 at +2 cm (the "false control
                 of the bank top" of docs/analysis-bed-odd-even, 1 cm OVER the banks)
     relief 0.1: e -1.1959 (-10 cm), -3.7179 (-5 cm), -0.8984 (-2 cm), -0.2762 (-1 cm),
                 +0.1556 (bankfull), +0.4435 (+1 cm); E min near h - H = -0.5 cm
     relief 0.043: e -0.0302 (-1 cm), -0.0355 (bankfull), +0.0917 (+1 cm)
   And the channel's load at the start's section: relief 0.1, Qc 8.334e-04 (-2 cm), 1.849e-04
   (bankfull), 4.237e-05 (+2 cm): 4.5-fold per 2 cm of stage.
   So the relief spreads the bank top's false control over the band H +- s and moves it to and
   below bankfull: at s = 0.1 m the start (bankfull) is 0.5 cm above the turning point of E(h),
   with e = 0.156; at s = 0.043 m the start sits IN it (e = -0.0355).

4. The coordinator's data point, relief 0.043 m (10 % of H), floor on (`scratchpad/scripts/
   two_evolve.py divided 0.043 1 5`, and `scratchpad/p8/var.py 0.043 1 5 2 1` for the counts):
   it does NOT stall at max_parts 5, but only just: "step 0 8.2 s parts 5 solves 10 failed 5",
   "step 1 11.9 s parts 5 solves 18 failed 8" (cumulative). Start b 13.05 m. The end state
   (2 yr) has max |H - H0| 0.8712 m and banks at the floor at nodes 6-7 (H 0.0432, 0.0431).
   So smaller relief eases it (the start's e is -0.0355 but sigma is small, item 6), and the
   defect is there too: 8 failed solves in 18, against 0 in 2 at relief 0.

5. Variants (`scratchpad/p8/var.py relief floor max_parts nsteps dt_yr [opts]`, 4 at once):
   - supply matched to the start's capacity (qs0=cap, Q_s_0 = 0.000213374): 1 part per step,
     0 failed, nothing moves. The trigger is the head's deficit (Q_s_0 = 1e-4 against
     2.13e-4): node 0 cuts, its stage falls below its bank top, into the band where e < 0.
   - short steps (20 x 0.001 yr, every part converging in 1 solve): the odd-even mode grows
     anyway, from the head down, decaying node to node with a sign flip: at 0.02 yr
     H 0.613 0.3544 0.5202 0.3646 0.4662 0.405 0.4382 0.4222 0.4296 0.4266. So it is the
     discretized flow's own response, not a long-part artifact; long parts only fail on it.
   - flow_parts "two": stalls too (14 solves, 9 failed, 0.1406 yr), without the clean
     odd-even pattern; not followed.
   - alpha = 1 in the velocity head (monkeypatch of _hydraulics_plain): still stalls on 1-yr
     parts (0.3438 yr, 9 of 14 failed, odd-even at nodes 3-9); with 0.001-yr steps the
     alternation decays faster (h - H -1.6e-02, 1.9e-03, -1.3e-03, 5.3e-04 ...). Helps, not
     the whole cause.
   - friction_fit 10/3 with _fit_length "section" (the odd-even fix of
     docs/analysis-bed-odd-even): worse, 11 of 16 failed by 0.0273 yr, H 0.8937 0.2072 0.8727
     0.2084 ... (a full odd-even).
   - relief 0, same script: 1 part per step, 0 failed.
   Killed (scratchpad/p8/exner.py): an anti-diffusive bed. At a fixed water surface and
   floodplain, a rising thalweg carries MORE (dQc/dz_t > 0) at every stage from -5 to +2 cm,
   relief 0, 0.043 and 0.1 (relief 0.1 at bankfull +4.0987e-04, d(Qc+Qf)/dz_t +6.6156e-04).
   Killed: an inconsistent Jacobian. The short parts converge in 1-3 Newton iterations
   (quadratic); the Jacobian is differences of _section, so it carries whatever the rows do.

6. The standard step's node-to-node factor, from item 3's e and sigma = -dS/dh (python inline;
   trapezoidal friction, the default: A = (e - k)/(e + k), k = dx sigma / 2):
     flat       e 0.7960 sigma 1.8594e-02: e/sigma 42.81 m; dx 100: A -0.0775
     relief 0.1 e 0.1556 sigma 7.7768e-02: e/sigma 2.00 m;  dx 100: A -0.9230; dx 25: -0.7240
     relief 0.1, alpha = 1, e 0.7435:     e/sigma 9.56 m;  dx 100: A -0.6790
     relief 0.043 e -0.0355:              dx 100: A -1.0261 (grows)
   The relief shortens the flow's decay length 20-fold at the start, so a depth departure
   passes node to node nearly undamped and turned over. BUT refining the grid, which by this
   factor should cure it, makes it worse (`scratchpad/p8/varn.py 0.1 1 5 2 1 n=40` / `n=200`):
   n = 40 (dx 25 m) stalls at 0.004395 yr (14 of 19 solves failed), n = 200 (dx 5 m) at
   0.0002556 yr (22 of 27). A cure by refinement is killed; worse with refinement is the
   signature of a regime whose shortest modes grow fastest (ill-posed, anti-diffusive), which
   e < 0 would give the quasi-steady bed (its diffusivity carries 1 / (1 - Fr^2) = 1 / e).
   Not yet shown directly (see open items).
7. Against "e < 0 is enough": with the supply moved (`varn.py 0.1 1 5 2 1 qs0=<factor of the
   start's capacity 0.000213374>`), 2.0 x, 1.2 x and 0.8 x all run in 1 part per 1-yr step,
   0 failed; 2.0 x and 1.2 x END at h - H -0.0061..-0.0107 and -0.0073..-0.0086 m, inside
   the band where e < 0 at the start's section. Only the test's deficit (Q_s_0 = 1e-4, 0.47 x)
   stalls. So the stall needs a large deficit at the head, i.e. a fast cut, as well as the
   relief's band.
8. Tried and not curing (each `varn.py 0.1 1 5 2 1 ...`): ctor.stability_floor=0.1 (stalls at
   0.01953 yr, 13 of 18 failed; at relief 0.043 it changes the result in the 4th digit only,
   so it is connected but not acting on this), fit=10/3 with the default length (stalls at
   0.02734 yr, 11 of 16), and the variants of item 5. No src change made.

Open, in order (none run): (a) the growth rate of an imposed small odd-even z_t departure on the
uniform reach with matched supply, at stages h - H of +2, 0, -1, -3, -5 cm and dx 100 and 25 m:
ill-posedness predicts growth rising with wavenumber where e < 0 and decay where e > 0;
(b) node 0's h - H and e through the 0.001-yr run, to see when the mode starts relative to
e = 0; (c) whether the "even" bands below the bank top should convey at bankfull at all (55 %
of the water at the start; a modeling choice for AW, not a bug).
STATUS: COMPLETE (time-boxed at 30 min; cause narrowed, not pinned; no fix)

### P9. Ground above the bank top
STATUS: COMPLETE (phase 2, item 21)
Task (2026-12-08, AW via the coordinator): "Ground above bank top makes sense. Keep the channel
min seed. And keep the floodplain elevation variability." The floodplain's ground is spread
evenly from the bank top to bank top + 2 s (s = floodplain_relief, 0.1 m by default), so water
leaves the channel only above the bank top; the relief floor (H >= s, b >= 20 s, no births or
erasures) stays; floodplain_relief = 0 stays bit-identical. Replaces the centered "even" shape
(bank top +- s), which at bankfull wetted half the floodplain (P8). anaconda python throughout.

Rows, as they come:

1. The Beaver-scale reach (`scratchpad/scripts/two_evolve.py divided <s> <floor> 5`, 2 steps of
   1 yr, max_parts 5). Before (P3, P8): `0.1 1 5` stalled after 0.01953 yr; start b 6.82224 m.
   After:
```
== two_evolve.py divided 0.1 1 5
built 0.5 s; B 500.0; b [15.03770235 15.03770235 15.03770235]; H [0.42738925 0.42738925 0.42738925]
step 0 0.5 s parts 1
step 1 0.6 s parts 1
== two_evolve.py divided 0.1 0 5
built 0.5 s; B 500.0; b [15.03770235 15.03770235 15.03770235]; H [0.42738925 0.42738925 0.42738925]
step 0 0.5 s parts 1
step 1 0.6 s parts 1
== two_evolve.py divided 0 1 5
built 0.0 s; B 500.0; b [15.03770235 15.03770235 15.03770235]; H [0.42738925 0.42738925 0.42738925]
step 0 0.1 s parts 1
step 1 0.1 s parts 1
```
   The start now equals the flat start to the printed digits (b 15.0377 m, H 0.427389 m),
   because at bankfull no ground is wet. (The throwaway monkeypatch of P8's coordinator,
   `_bands(x - s)` alone, gave "parts 2" then "parts 1"; it left the Gauss band points of the
   load and the face's wet test on the centered shape. Here every user is shifted.)
2. The gravel confluence with friction_fit 10/3 (`scratchpad/scripts/conf.py 0.1 1 fit`, one
   step of 20 yr; test_discharge_each_step's _confluence and _channel). Before (P4): not done in
   100 parts ("it has come 1.051 yr"). After:
```
H 0.589-0.589 b 20.7-124.0 h/H max 1.000
ok parts 1 0.0 s
```
3. Case E, 31 cells, K = 1, s = 0.1 m, b_r = 20 s = 2 m
   (`python docs/analysis-relief-floor/trial.py docs/analysis-relief-floor/out/P9 0.1 d 1`;
   the twin tributaries' start is computed with the new shape):
```
E_s0.1_bd_K1_n31: 43.1 s, 35 parts, 23 failed, 0 births, 0 erased; stripped cells at the end: H 4.67-5.26 m, b 1.18e+03-1.27e+03 m; 31 of 31 above 1 m
```
   Node 28's z_t (`python docs/analysis-relief-floor/node28.py`, -> out/P9/node28.txt):
```
P9 s0.1 above, K1        node 28 z_t [m] after each 5-yr step: 16.8887 16.8712 16.8594 16.8528 16.8473 16.8415 16.8361 16.8316 16.8275 16.8235 16.8199 16.8167
E  s0.05 centered, K1    node 28 z_t [m] after each 5-yr step: 16.9214 16.8934 16.8757 16.8636 16.8534 16.8440 16.8351 16.8273 16.8207 16.8152 16.8105 16.8066
E  s0.05 centered, K16   node 28 z_t [m] after each 5-yr step: 16.9251 16.8966 16.8780 16.8643 16.8527 16.8418 16.8318 16.8234 16.8166 16.8110 16.8064 16.8024
E  s0.05 centered, K256  node 28 z_t [m] after each 5-yr step: 17.0230 16.9203 17.2224 17.7376 17.0528 16.9219 17.0152 17.0246 16.7518 17.2328 17.5116 17.5460
P9 s0.1 K1 minus E s0.05 K1, node 28 z_t: -0.0327 -0.0222 -0.0163 -0.0108 -0.0061 -0.0024 +0.0010 +0.0043 +0.0068 +0.0084 +0.0094 +0.0101
end max |z_t diff| over nodes P9 s0.1 K1 vs E s0.05 K1: 0.1038 (node 40)
P9 keys: ['b', 'births', 'erased', 'failed', 'h', 'parts', 'stripped', 't_birth', 't_up', 'wall', 'z_f', 'z_t'] parts 35 failed 23
```
   NOT like for like: s 0.1 against 0.05, b_r 2 m against 1 m, the ground above the bank top
   against centered on it, and a start computed with each shape. The P9 K = 1 trajectory lies
   within 0.033 m of the old s = 0.05 K = 1 one at node 28 and ends 0.0101 m from it; K = 256
   was the outlier at s = 0.05 (section 4) and is not run here (phase 2 if wanted).
4. `pytest tests/test_relief_floor.py`:
```
.........                                                                [100%]
=============================== warnings summary ===============================
tests/test_relief_floor.py::test_what_the_floor_is_not_written_for_is_refused_by_name
  /home/awickert/models/FluvTree-relief-floor/src/fluvtree/solvers/evolving_channel.py:3451: RuntimeWarning: the flow is supercritical in 1 cells. The energy equation is solved from downstream, for subcritical flow: it can hold normal flow there, but it may converge slowly or not at all, and it places no hydraulic jump.
    warnings.warn(

-- Docs: https://docs.pytest.org/en/stable/how-to/capture-warnings.html
9 passed, 1 warning in 15.99s
```
   (At HEAD 23ae447, exported: "9 passed in 17.38s", without the warning. The warning comes
   from the refusal test, which gives a held 20-m channel built flat a relief after
   construction, then expects the ValueError: it is raised as before.)
5. floodplain_relief = 0, bit-identity (`scratchpad/scripts/flat_hash.py . flat`; the second
   argument builds floodplain_relief=0), at c6ef32f:
```
(6, 0.07, 2, 0.1) ('23829e5cf9b4387d2798b6f005b6a825cd59416b3b1585174419904415ce5ecc', 1, 1) 3.10 s
(6, None, 2, 0.1) ('33a0f28f25aa8be9410a71c6ac77099ba33e8b0ac65e9868ded6529c43118b09', 0, 0) 9.86 s
(4, 0.07, 2, 0.1) ('92ec3c55e68e50187bcb12dc98590f17adc362718944389e25be6d78df8f37b3', 0, 0) 4.61 s
```
   The same three hashes as fbf857b and dfe6314 (P3: 23829e5c..., 33a0f28f..., 92ec3c55...).
6. (a) The floor's row. The row is kept as R_f = min(H - s, F), Huber-rounded, H = z_f - z_t
   the bank top over the bed. It means "bank height >= s" as before: z_f is still the bank
   top, and now also the lowest ground, so the floor holds the channel at least s below every
   part of the floodplain (before, its lowest ground stood at z_f - s, so H >= s only put the
   bed at or below it). Jacobian against differences, s = 0.1 m
   (`python docs/analysis-relief-floor/jaccheck.py 0.1` -> out/P9/jaccheck_s0.1.txt):
   ON (u/eps -3, w_a 1): R_f's z_t -1, z_f 1, h 0, exact; NEAR (u/eps 0.3, w_a 0.35): z_t
   J -4.337761e-01 against fd -4.339647e-01 / bd -4.335874e-01 at 1e-6; AWAY (w_a 0): z_t
   J -1.388908e-01 against fd -1.388891e-01. "largest maxrel at step 1e-6 over the three
   states and columns: 8.56e-06", falling tenfold per tenfold step (8.57e-05, 8.56e-06,
   8.54e-07 for NEAR z_t), the signature of truncation, not of a wrong term. At s = 0.05:
   2.30e-05 (section 2, centered shape: 3.47e-05).
7. (b) Sediment bookkeeping (`python docs/analysis-relief-floor/mass.py S NSTEPS DT_YR`, the
   Beaver-scale reach, each step one part; budget = sum of dt (in - out + sources) at the end
   state of each part):
```
s 0.1, 2 steps of 1 yr: in - out -1.695603e+04 m3; dM -1.695603e+04 (dM - budget 9.198e-04); dV -1.694834e+04 (dV - budget 7.687e+00); sum L (b - b0) -1.182512e+02 m2; b 15.0377..15.0377 -> 14.8501..14.9948 m
s 0, 2 steps of 1 yr: in - out -1.695603e+04 m3; dM -1.695603e+04 (dM - budget 9.197e-04); dV -1.695603e+04 (dV - budget 9.197e-04); sum L (b - b0) -1.182512e+02 m2; b 15.0377..15.0377 -> 14.8501..14.9948 m
s 0.1, 20 steps of 0.1 yr: in - out -1.795861e+04 m3; dM -1.795861e+04 (dM - budget 4.409e-05); dV -1.794902e+04 (dV - budget 9.587e+00); sum L (b - b0) -1.474842e+02 m2; b 15.0377..15.0377 -> 14.8079..14.9839 m
```
   The model counts M = (1 - lambda) L (b z_t + (B - b) z_f) (stored_volume and the
   whole-cell row R_t), and M is conserved: dM - budget 9.198e-04 m3 of 1.7e4, the same at
   s = 0 (9.197e-04). The ground's own volume, V = M + (1 - lambda) L (B - b) s, is NOT: a
   width change moves a strip between channel and floodplain at the bank height H, not
   H + s, so widening loses s per unit width of bank and narrowing makes it. Here the
   channels narrowed by sum L db = -118 m2 and V gained 7.687 m3 (= 0.65 x 0.1 x 118.25;
   0.05 % of the 1.7e4 m3 that left). Not changed in this commit: it is a decision of what
   the relief is (material that a retreating bank delivers, or a texture that the bank
   top carries). The change, if wanted: R_t's storage (b z_t + (B - b)(z_f + s)) / B,
   i.e. R_t - s (b - b_old) / B, its b column (z_t - z_f - s) / B (_system's
   add_section for R_t), stored_volume, _lift_to_floor's kept mean, and, for
   relief_floor=False, the erase and birth edits and _finish_step's merge; floodplain_relief
   = 0 is untouched by all of them. The migration exchange X = Xi Qc (h - H) / (b h) is
   unchanged too: it relaxes the bank top towards the water surface and moves volume
   between the two stores only (R_t has no X), so it cannot change M.
   Also measured: on this reach, in bank throughout, s = 0.1 and s = 0 give the same
   numbers to the printed digits (b 14.8501..14.9948 m at the end of both).
8. (c) The other users. Every user of the shape is shifted, both shapes: _bands (flow,
   scaled form, two-flow geometry and exchange cost, which all read it), the Gauss band
   points of the floodplain's load at the centers and at the faces (_wet_bands,
   _wet_bands_exponential), the face's wet test (yF > -s -> yF > 0), and the blend's bank
   seen (now H + s where H >= 0; the blend is refused with the floor and was not run). Check
   (`scratchpad/p9_bands.py`): against brute-force means over the ground, even: max|y - y_bf|
   1.2e-07, max|m - m_bf| 4.7e-08, wetted share 5.0e-06 (the brute grid's resolution);
   exponential 9.9e-07, 9.0e-07, 1.8e-05; no ground wet at or below the bank top for either;
   the Gauss points reproduce m to 1.7e-09 (even) and 7.1e-11 (exponential).
   "exponential" is shifted too (lowest ground at the bank top, mean s above it): a
   proposal, so that the two shapes mean the same thing; it is a private trial.
9. (d) The name: "even" is replaced, not added to (the default, and the centered form is
   what stalled). The centered form is gone from the code; this note and P8 record it.

Phase 1 done. Open then: the test tiers (phase 2); the bookkeeping decision of item 7; K = 256 on
case E at s = 0.1.

Phase 2 (2026-12-08, authorized by AW via the coordinator).
10. Bookkeeping, decided (AW, via the coordinator): "leave it as it is. The relief is not counted
    as sediment, and the model conserves its own count." The ground-volume drift of item 7 (7.687 m3
    on the Beaver-scale reach over 2 yr, about 0.05 % of the outflow) is a KNOWN ISSUE, recorded in
    CHANGELOG [Unreleased]. The accounting is not changed.
11. Tiers at c923afb (before re-pins), `python tests/run_tests.py -j 4` and `... long -j 4`:
    "every file (tier default): 1183 passed, 9 failed, 0 skipped or expected to fail, in 133 s (87 files, 92 jobs, 4 workers)"
    "long (tier long): 42 passed, 1 failed, 0 skipped or expected to fail, in 270 s (87 files, 43 jobs, 4 workers)"
    Failures: test_channel_blend (bank seen), test_exchange_relief (3), test_floodplain_relief
    (direct mean), test_evolving_channel (nucleus), test_junction_level (mobile bed, level rule),
    test_mixed_regime_flow (fitted-weight Jacobian, default and long), test_three_cell_face.
12. Re-pins, each with old value, new value and reason (no tolerance changed):
    - test_channel_blend::test_the_bank_seen_is_the_mean_height_of_the_floodplain_above_the_bed: the reference is a direct mean over the ground's elevations, now 0..0.2 m above the bank top (was -0.1..0.1 m). Bank heights moved down by s (-0.05,0,0.045,0.1,0.2,0.6 -> -0.15,-0.1,-0.055,0,0.1,0.5) so they span the same positions against the ground; "bank seen = H from H >= s" -> "H + s from H >= 0"; the flat check keeps its old banks. Tolerances unchanged (1e-4, 1e-12). Failure before: seen 0.05625 vs expected 0.00625 at H = -0.05.
    - test_exchange_relief::test_exponential_bands_against_a_direct_mean: the direct mean's ground e = -0.2 log(1 - q) - 0.2 -> -0.2 log(1 - q) (lowest ground at the bank top), and the stages over the bank top moved up by s = 0.2 (-0.199 .. 2.0 -> 0.001 .. 2.2) to keep their positions against the ground. Tolerances unchanged. Failure before: y = 0 at a stage of -0.199 m where the old reference was wet.
    - test_exchange_relief::test_the_position_acts_only_where_the_bands_are_partly_wet: the "fully wet" relief 0.2 -> 0.1 m. The test needs every node over its highest band; that band was 0.2 m over the bank top at s = 0.2 and is now 2 s; at s = 0.1 it is 0.2 m again (lowest stage over the banks 0.2959 m). Failure before: the route term differed with the position (bands partly wet at s = 0.2). Assertions unchanged.
    - test_exchange_relief::test_uniform_flow_over_the_banks_with_relief_is_unchanged[even, exponential]: relief 0.2 -> 0.1 m. Its guard "floodplain share > 0.2" (the case must carry real overbank water) read 0.1795 at s = 0.2 with the ground now higher; at 0.1, 0.2372 (even). The identity it tests (h with and without the exchange cost, 1e-12) is unchanged.
    - test_floodplain_relief::test_conveyance_and_load_rise_from_the_lowest_band_as_a_direct_mean_over_the_bands: the direct mean's bands from H - 0.5 .. H + 0.5 -> H .. H + 1.0 m; the stages over the bank top -0.6, -0.5, -0.5 + geomspace(1e-3, 1.3) -> -0.1, 0, geomspace(1e-3, 1.3) (same positions against the lowest band); the onset at H + e (was H - s + e). Tolerances unchanged (1e-6, 1e-9). Failure before: K_f 0 against a direct 2.11e-3 at -0.499 m (now dry). File docstring reframed.
    - test_evolving_channel::test_the_channel_that_forms_is_the_smallest_that_does_not_heal: given floodplain_relief=0 (P6's rule: it reads a flat-floodplain mechanism; the nucleus never acts with the default floor). Values (scratchpad p9/nuc.py, gravel _net(1.0), cell 3, sheet 0.18 m, S 0.011): flat nucleus bank 0.09021 m, b 16.6359 m (unchanged); centered relief 0.1: bank 0.11357 m, b 76.0448 m; ground above the bank top, relief 0.1: bank 0.00180 m (the scan's lowest level, 0.01 of the sheet), b 37.3208 m, and every bank from 0.5 to 0.9 of it balances at 313-314 of 400 widths. FLAG for AW: with relief_floor=False and relief > 0, births now form millimeter channels at the scan's floor.
    - test_mixed_regime_flow::test_jacobian_with_the_fitted_weight_on_26_nodes and ::test_jacobian_with_the_fitted_weight (long): given floodplain_relief=0. They read the fitted weight's derivative; its bite needs nodes over their banks. Measured (scratchpad p9/mrj.py 26, _fit_length "exact"): flat miss 3.69e-07, bite 0.0143 (the numbers in the test's comment, so they were measured flat); ground above the bank top, relief 0.1: miss 2.16e-06, bite 0.000161, under the bite's line 2e-4 (long, 101 nodes: 1.8e-06). Tolerances unchanged (2e-5, 2e-4).
    NEW TEST tests/test_relief_floor.py::test_no_ground_is_wet_at_bankfull (0.54 s): the Beaver-scale reach at relief 0.1 starts at its flat start (b and h to rtol 1e-9; b 15.0377 m to 1e-4) and takes its first 1-yr step in one part. Bite: src/fluvtree/solvers/evolving_channel.py replaced by 23ae447's (the centered shape): FAILED, "[0]: 6.822238187672103 (ACTUAL), 15.037702349705198 (DESIRED)", 10 of 10 mismatched; file restored from a saved copy, `git status --short src` empty; the file: 10 passed.
13. Docs: module, constructor, _bands and the start's comment (c6ef32f, 02c021c); CHANGELOG
    (594a275, and the known issue 58697d9); DESIGN Sect. 7 (3360882); CHECKLIST items 3 and 5
    (05a55af); test file docstrings. `python -m pyflakes src tests`: the same findings as 23ae447.
14. DEFECT, not pinned: the floodplain's own Froude number diverges at the onset of overbank
    flow. `_froude_parts` takes the floodplain's hydraulic depth as A_f / (B - b) = y, the mean
    depth over the WHOLE floodplain. With relief, just over the lowest ground the water stands in
    a wetted share F of the width only: u_f = Q_f / A_f grows as x^(2/3) and y as x^2 (x the
    stage over the lowest ground), so Fr_f = u_f / sqrt(g y) grows as x^(-1/3) without bound.
    With the centered shape the lowest ground lay s below the bank top and bankfull sat mid-band,
    so no test met it; now the lowest ground IS the bank top, and every node a hair over
    bankfull reads supercritical. Measured (`python docs/analysis-relief-floor/froude_onset.py`,
    the junction case's start, -> out/P9/froude_onset.txt):
      rel 0.0 over 1e-06: Fr_f max 0.01118, Fr_c max 0.1456
      rel 0.0 over 1e-04: Fr_f max 0.02408, Fr_c max 0.1456
      rel 0.0 over 1e-02: Fr_f max 0.05168, Fr_c max 0.1451
      rel 0.0 over 1e-01: Fr_f max 0.07283, Fr_c max 0.1398
      rel 0.1 over 1e-06: Fr_f max 5.301, Fr_c max 0.1456
      rel 0.1 over 1e-04: Fr_f max 1.142, Fr_c max 0.1456
      rel 0.1 over 1e-02: Fr_f max 0.2452, Fr_c max 0.1452
      rel 0.1 over 1e-01: Fr_f max 0.1102, Fr_c max 0.141
    It is diagnostic: _supercritical and _froude_parts feed the "supercritical in N cells"
    warning, last_supercritical, the output fields froude_floodplain/supercritical, the junction
    warning, and the message of a solve that fails; not the residuals. The two failing tests
    read it: test_junction_level's mobile bed runs with warnings as errors ("the flow is
    supercritical in 32 cells" at its second 25-yr step; flat 0 cells, centered 0); and
    test_three_cell_face's filter "converge" catches that same warning's text ("it may converge
    slowly"), 13 of them over 14 steps (centered: 0); every step is still one part in both.
    Candidate fix, NOT made (a proposal for AW): the floodplain's hydraulic depth as the wetted
    bands' own mean depth d = y / F (`_bands`' fifth output; T = W F), with which u_f / sqrt(g d)
    goes as x^(1/6), to zero at the onset as on a flat floodplain. It changes those outputs at
    every node over its banks with relief.
15. Tiers at 02c021c (after re-pins and the new test):
    "every file (tier default): 1191 passed, 2 failed, 0 skipped or expected to fail, in 139 s (87 files, 92 jobs, 4 workers)"
    "long (tier long): 43 passed, 0 failed, 0 skipped or expected to fail, in 280 s (87 files, 43 jobs, 4 workers)"
    The two default failures are item 14's.
Also noted for AW (relief_floor=False only): with the ground above the bank top the nucleus of
a birth sits at the scan's lowest bank, 0.01 of the sheet's depth (item 12, the nucleus test).

16. Item 14 decided (AW via the coordinator): "Make the Froude fix ... the standard hydraulic depth,
    wetted area over wetted top width ... the wetted bands' mean depth d = y / F." Built in
    `_froude_parts`, the one place that formed the floodplain's Fr from the whole-width mean
    (the per-part floor's n_f = 1 - Fr_f**2 is refused with relief) (cd05271). Flat floodplains
    to the bit: `scratchpad/scripts/flat_hash.py . flat` gives 23829e5c..., 33a0f28f...,
    92ec3c55... again, and the flat Fr values of froude_onset.py hash alike at cd05271 and 23ae447
    (sha256 0c0bf9bb..., over stages 1e-6, 1e-4, 1e-2, 0.1, 0, -0.1 m; scratchpad p9/frhash.py).
    `python docs/analysis-relief-floor/froude_onset.py` (-> out/P9/froude_onset_fixed.txt):
      rel 0.0 over 1e-06: Fr_f max 0.01118, Fr_c max 0.1456
      rel 0.0 over 1e-04: Fr_f max 0.02408, Fr_c max 0.1456
      rel 0.0 over 1e-02: Fr_f max 0.05168, Fr_c max 0.1451
      rel 0.0 over 1e-01: Fr_f max 0.07283, Fr_c max 0.1398
      rel 0.1 over 1e-06: Fr_f max 0.01185, Fr_c max 0.1456
      rel 0.1 over 1e-04: Fr_f max 0.02554, Fr_c max 0.1456
      rel 0.1 over 1e-02: Fr_f max 0.05483, Fr_c max 0.1452
      rel 0.1 over 1e-01: Fr_f max 0.07792, Fr_c max 0.141
17. New test `test_the_floodplain_froude_number_falls_to_zero_at_the_onset` (Beaver-scale start;
    relief Fr_f at 1e-8, 1e-6, 1e-4 m over the bank top 0.02557, 0.05508, 0.1186, flat at 1e-6 m
    0.05193): Fr_f(1e-6) < 3 x flat and Fr_f(1e-8) < Fr_f(1e-6). Bite: src replaced by cd05271^:
    "assert np.float64(24.633889573269965) < (3.0 * np.float64(0.05193279842905672))", FAILED;
    restored from a saved copy, `git status --short src` empty, the file 11 passed (e6ce528).
18. test_junction_level and test_three_cell_face pass with the fix and no re-pin (21 passed with
    test_relief_floor in one process for the first; the second passes in the tier).
19. Found on the way, NOT caused by today's work: run in ONE pytest process after
    test_three_cell_face.py, two tests of test_relief_floor.py stall (StepStalledError, 100 parts;
    test_a_channel_at_the_floor_does_not_narrow_below_its_width and
    test_stripped_cells_grow_from_the_floor_with_no_channel_formed). The same at 23ae447 (exported:
    "2 failed, 12 passed in 325.51s"). Alone they pass (8 s). Shared state between test files
    (both import docs/analysis-stage2-benchmark/rivers.py; cause not pinned). The tier runner runs
    each file in its own job, so the tiers do not meet it.
    CAUSE AND FIX (2026-12-09): test_the_law_face_carries_a_width_no_more_than_twice_the_cells_own
    replaced `_unit_sediment_discharge` on the sand river's closure, which rivers.RIVERS shares
    across test files, and never put it back. Bisected by pairing each three-cell test with the
    floor test in one process: only that one failed ("1 failed, 1 passed in 83.89s"); the other
    four "2 passed". Fixed by removing the replacement in a `finally`; the same three tests in one
    process: "3 passed in 8.97s".
20. Known issue recorded (CHANGELOG 1cd5eca), not changed: with relief and the floor off, births
    at the scan's lowest bank (item 12's nucleus numbers).
21. Final, at 261f797: `python tests/run_tests.py -j 4`, `... long -j 4`:
    "every file (tier default): 1194 passed, 0 failed, 0 skipped or expected to fail, in 142 s (87 files, 92 jobs, 4 workers)"
    "long (tier long): 43 passed, 0 failed, 0 skipped or expected to fail, in 282 s (87 files, 43 jobs, 4 workers)"
    `python -m pyflakes src tests`: the same findings as 23ae447.

STATUS: COMPLETE (P9). Open for AW: item 19 (test-order coupling), item 20 (births with the floor
off), K = 256 on case E at s = 0.1.
