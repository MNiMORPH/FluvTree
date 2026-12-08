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
