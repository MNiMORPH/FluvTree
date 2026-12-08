STATUS: PAUSED (see the end)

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
STATUS: IN PROGRESS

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
