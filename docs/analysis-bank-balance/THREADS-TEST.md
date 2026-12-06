# Thread by thread: lateral input to the thalweg against downstream export

STATUS: COMPLETE (2026-12-07)

Hypothesis under test (AW, with the main session): in a channel of several threads, the thread
that loses water shallows; its flanks still feed its thalweg while its downstream export falls
steeply, so it fills and closes. Test: within a section, a minor thread should have a shorter
filling length L_fill = Q_x / I (export over net lateral input to its thalweg zone per unit
downstream length) than the main thread.

## Files

| file | role |
|---|---|
| `threads_test.py` | thread picking, stage, per-thread balance, paired tests, sensitivity grid, along-flume tracking; every definition printed in its docstring above the results |
| `threads_test.out` | DEM 1 (151210 scan 8, the DEM of cross_stream.py), Q 95 mL/s |
| `threads_test_dem2.out` | DEM 2 (151121 T_IWMC_01 scan 15), Q 126 mL/s |
| `threads_test_threads_{A,B,C}[_dem2].csv` | every active thread in the multi-thread sections of cases A, B, C |
| `fig_threads_test.py`, `.png`, `.pdf`, `.out` | L_fill against discharge share, case B, both DEMs (figcheck clean) |

Run: `/home/awickert/anaconda3/bin/python threads_test.py > threads_test.out`; same with `dem2`.

## Definitions (PROPOSED unless named as taken from an earlier script)

- Valley floor: between scan_geometry.py's wall feet (unchanged rule). Reach and window as there:
  DEM 1 x 0.45 to 1.50 m; DEM 2 x 0.45 to 1.45 m (above the tributary fan, which enters at x about
  1.5 m from the south); y 0.80 to 1.70 m.
- Smoothing: Gaussian across the section, sigma 5, 10, 20 mm (cross_stream.py used 10).
- Thread: local minimum of the smoothed floor with prominence >= 1, 2 or 3 mm (scan_geometry.py
  used 2 mm on a 5-mm running median). Threads divided at the highest point between thalwegs.
  A floor with no such minimum is one thread.
- Water: (a) one stage over the whole floor, every cell below it wet; (b) only the part connected
  to the deepest point (cross_stream.py). Manning-Strickler per cell, k_s 6.8 D and 2.5 D.
- Slope: one S for every thread, computed by scan_geometry.py's method; DEM 1 reproduces 0.0704
  (`S_t = 0.0769 along x, sinuosity 1.093, S along the thread = 0.0704`); DEM 2 gives 0.0502.
- q_x Wong-Parker (and Lajeunesse et al. 2010 Eq. 35 with tc 0.0597 from equilibria.py's
  Soulsby-Whitehouse line); q_y = - lambda G dq_x/dy - G q_x dz/dy, lambda 0.12 D, G 0.25 and 0.88.
- Thalweg zone: h >= F h_max of that thread, F 0.5, 0.6, 0.75. I = sum of (- dq_y/dy) dy over it.
  r = I/Q_x [1/m]; L_fill = 1/r; T_fill = A_zone (1 - 0.35) / I with A_zone = sum of
  (h - F h_max) dy over the zone.
- Main thread: largest discharge in the section. "Active": wet and Q_x > 0. Pairs: each minor
  thread with the main thread of its section. Chains: the same pair in consecutive 2-cm sections
  (both thalwegs within 2 cm), counted once by the median difference, because pairs 2 cm apart
  are the same threads.
- Along the flume (1-cm sections): threads linked to the nearest active thread within 2 cm
  (scan_geometry.py's JUMP); a thread ends where no active thread lies within 2 cm in either of
  the next two sections.

Three cases carried in full: A = sigma 10, prominence 2 (scan_geometry's threshold); B = sigma 10,
prominence 1; C = sigma 5, prominence 1. All with one stage, k_s 6.8 D, G 0.25, F 0.6.

## Results (measurement; pasted from the .out files)

### How many threads

| | case | sections | active threads | sections with >= 2 | pairs | chains |
|---|---|---|---|---|---|---|
| DEM 1 | A | 53 | 55 | 2 | 2 | 2 |
| DEM 1 | B | 53 | 68 | 14 | 15 | 8 |
| DEM 1 | C | 53 | 71 | 16 | 18 | 12 |
| DEM 2 | A | 50 | 56 | 5 | 6 | 4 |
| DEM 2 | B | 50 | 68 | 17 | 18 | 6 |
| DEM 2 | C | 50 | 66 | 14 | 16 | 7 |

At 3 mm prominence there are 0 to 3 multi-thread sections in every setting. At the scan_geometry
threshold DEM 1 is a single-thread floor at the stage in 51 of 53 sections. Minor threads
are 1.5 to 3.0 mm deep (median h_max by case), one to three times the vertical resolution.

### Discharge shares (one stage)

- DEM 1, B: main median 0.61 (range 0.51 to 1.00); minor median 0.367 (0.003 to 0.492).
- DEM 1, C: main 0.62 (0.51 to 1.00); minor 0.372 (0.004 to 0.493).
- DEM 2, B: main 0.69 (0.48 to 0.98); minor 0.304 (0.017 to 0.491).
- DEM 2, A: main 0.73 (0.48 to 0.88); minor 0.228 (0.079 to 0.443).

### Main against minor (medians over pairs; "minor > main" counts pairs)

| | case | r main / minor [1/m] | minor r > main | L_fill main / minor [m] | T_fill main / minor [s] | theta_mean main / minor | h_max main / minor [mm] | W main / minor [cm] |
|---|---|---|---|---|---|---|---|---|
| DEM 1 | A | 0.81 / 0.55 | 1 of 2 | 1.64 / 2.41 | 26 / 563 | 0.50 / 0.26 | 3.85 / 1.55 | 12.5 / 4.0 |
| DEM 1 | B | 0.131 / 0.113 | 7 of 15 (sign p 1.00; chains 3 of 8) | 7.6 / 8.9 | 162 / 301 | 0.40 / 0.27 | 2.54 / 1.82 | 14.7 / 14.3 |
| DEM 1 | C | 0.88 / 0.83 | 14 of 18 (p 0.031; chains 9 of 12, p 0.15) | 1.40 / 0.76 | 19 / 56 | 0.40 / 0.27 | 3.57 / 1.84 | 14.5 / 9.0 |
| DEM 2 | A | 0.147 / 0.69 | 4 of 6 (p 0.69; chains 2 of 4) | 6.8 / 1.44 | 232 / 73 | 0.32 / 0.31 | 3.28 / 2.55 | 24.2 / 6.3 |
| DEM 2 | B | 0.150 / 0.69 | 16 of 18 (p 0.001; chains 4 of 6, p 0.69) | 6.7 / 1.45 | 238 / 73 | 0.33 / 0.38 | 3.39 / 2.96 | 21.6 / 6.1 |
| DEM 2 | C | 0.25 / 0.85 | 12 of 16 (p 0.077; chains 4 of 7) | 3.9 / 1.18 | 95 / 61 | 0.32 / 0.39 | 3.71 / 2.89 | 22.1 / 5.8 |

Median of the paired ratio L_fill minor/main: DEM 1 A 2.45, B 1.05, C 0.69; DEM 2 A 0.21, B 0.25,
C 0.33. Thalweg Shields stress, main / minor: DEM 1 B 0.75 / 0.54, C 1.06 / 0.55; DEM 2 B 0.72 / 0.62.
No thalweg zone had I <= 0 except one minor thread (DEM 1, C).

G: both lateral terms carry G, so G multiplies every I by 0.88/0.25 and changes no comparison
(the "but G 0.88" lines are identical). Transport law: r under Lajeunesse et al. is within a few
percent of r under Wong-Parker for nearly every thread (column "r LMC"), and the paired counts do
not change; r is set by the shape of the thread, not by the transport law.

### Sensitivity (F 0.6; grid in the .out files, F 0.5 and 0.75 alike)

- DEM 1: the paired direction turns with smoothing. sigma 5, prominence 1: minor r > main in 14 of
  18 (k_s 6.8 D), 12 of 17 (2.5 D); stage (b) 9 of 12, 7 of 10; L ratio 0.61 to 0.69. sigma 10,
  prominence 1: 7 of 15, 6 of 14, 5 of 9, 5 of 8; L ratio 0.94 to 1.05. sigma 20, prominence 2:
  0 of 8 (p 0.008, 2 chains), L ratio 3.7. No chain-level sign test below p 0.15.
- DEM 2: minor r > main in most settings with pairs: L ratio 0.20 to 0.37 in every setting at
  1 or 2 mm prominence; chains 6 of 6 at sigma 20, prominence 1 (p 0.031), 3 of 3 at sigma 20,
  prominence 2, and 2 of 5 to 4 of 6 elsewhere. At 3 mm prominence 1 to 2 pairs, L ratio 1.5 to 2.7.
- Stage (b) keeps about half the multi-thread sections of (a). It leaves the direction unchanged
  except on DEM 1 at sigma 20, prominence 1, where the L ratio goes from 2.41 under (a) to 0.59
  under (b) (6 and 2 chains).

### Across all threads

Spearman rank correlation of r with (n = active threads, every section):

| | case | discharge share | h_max | theta_mean | wet width W |
|---|---|---|---|---|---|
| DEM 1 | A (n 55) | -0.33 (p 0.014) | +0.89 | +0.82 | -0.84 |
| DEM 1 | B (n 68) | +0.14 (p 0.25) | +0.78 | +0.76 | -0.76 |
| DEM 1 | C (n 71) | -0.13 (p 0.29) | +0.52 | +0.54 | -0.81 |
| DEM 2 | A (n 56) | -0.10 (p 0.48) | +0.50 | +0.03 | -0.51 |
| DEM 2 | B (n 68) | -0.25 (p 0.039) | +0.32 | +0.08 | -0.56 |
| DEM 2 | C (n 66) | -0.33 (p 0.006) | +0.46 | +0.20 | -0.57 |

T_fill against h_max: rho -0.65 to -0.93 in all six (deeper thalweg zones fill sooner by lateral
input alone). Inside multi-thread sections only, r against W: DEM 1 B -0.82 (n 29), C -0.76 (n 34);
DEM 2 B -0.71 (n 35), C -0.69 (n 30).

### Along the flume (1-cm sections, cases B and C)

- DEM 1 has one long two-thread reach, x 0.71 to 0.98 m, threads at y about 1.17 and 1.48 m,
  30 cm apart. Downstream the north thread's share falls from 0.85 to 0.37 and the south thread
  takes over as main at x 0.89. The north thread ends at x 0.97 (B) / 0.98 (C). Just upstream its
  L_fill was 10 m (B; r 0.10, 0.10, 0.10 over the last three sections) and 5.35 m (C), against a
  median of 2.4 to 2.9 m for continuing main threads: its filling length grew as it lost water.
  Smoothed thalweg elevations (10 mm): the north thalweg goes from 3.2 mm below the south one at
  x 0.72 to 1.2 mm above it at x 1.04, and the bar between them from 3.3 mm to 0.3 mm above the
  lower thalweg; the thread ends where the bar drops below 1 mm, i.e. the floor becomes one sheet.
- The other minor-thread ends in DEM 1: four (x 0.67, 1.21, 1.41, 1.42) have the main thread 2.9 to
  4.2 cm away in the next section, i.e. confluences; three (x 0.48, 1.41, 1.42) are wet patches of
  0.4 to 1.0 mm depth carrying 0.2 to 3.8 % of the water (below the resolution), with L_fill 0.96
  and 1.24 m or I < 0. Minor threads, ending against continuing,
  r: Mann-Whitney p 0.14 (B, n 3 and 24), 0.81 (C, n 6 and 28).
- DEM 2: 1 minor thread ends in each case (x 1.24 to 1.26, next thread 10 cm away), against 36 (B)
  and 32 (C) continuing minor thread-sections. Its L_fill was 0.94 and 0.45 m one and two cm
  upstream in B (r 1.06, 2.24), but 8.6 m at its end and 3.2, 0.85 m upstream in C. The persistent
  minor threads of DEM 2 have L_fill 1.13 to 1.45 m (medians), longer than the 1-m reach. The DEM 2
  minor threads lie 2 to 6 cm from a wall foot (e.g. y 1.53 to 1.54 against a floor edge at 1.58
  to 1.60 for x 1.23 to 1.43).
- The "main thread ends" (4 to 5 per case) are jumps of the largest-discharge thalweg by 9 to 35 cm.

## Verdict (measurement)

UNDECIDED on DEM 1, and on DEM 2 supported in direction for a reason other than the one proposed.

- DEM 1: whether minor threads have the shorter L_fill depends on the smoothing (14 of 18 pairs
  at 5 mm, 7 of 15 at 10 mm, 0 of 8 at 20 mm) and no chain-level test is significant. Across all
  threads r rises with depth and Shields stress and falls with width; it does not follow
  discharge share. The one thread seen to disappear lost water downstream while its L_fill grew to
  5 to 10 m; it did not have a short L_fill before it ended.
- DEM 2: minor threads have the shorter L_fill in most settings (median ratio 0.2 to 0.37), but
  they are not starved threads: their Shields stress is the same as or higher than the main
  thread's (theta_mean 0.38 against 0.33, B) and they are a quarter as wide (6 cm against 22 cm).
  They persist along the reach.
- Sensitivity: G changes nothing; the transport law changes nothing; k_s and the stage rule move
  counts by one to three pairs; smoothing and prominence decide the sign on DEM 1.

## Interpretation (hypothesis, marked)

- The flux law used makes I/Q_x a property of the thread's shape. Both lateral terms are linear
  in q_x, so a thread whose export falls also loses lateral input in proportion; only the shape
  (cross slope at the zone edge, width, how close the zone edge is to threshold) sets r. A thread
  that shallows toward threshold has its zone edge drop to threshold first, which lowers r. Under
  this law, "flanks still feed while export falls steeply" does not happen by itself; it would need
  the starved thread to stay narrow and steep-sided. The data show narrow threads have short L_fill
  (r against W, rho -0.51 to -0.84), deep threads short T_fill.
- The DEM 1 north thread is the one case of a losing thread. Its thalweg rose relative to the
  other by about 4 mm over 30 cm and its bar flattened; this is consistent with the losing thread
  aggrading, but by a gentle, wide thread whose lateral input was small, so in this scan the
  closure (if it is one) is not carried by lateral input to the thalweg. One scan cannot say if
  it was filling or the other thread incising.
- A weak or negative result here does NOT reject the mechanism: (1) the lateral input in the
  hypothesis is driven by a thread's shrinking stage, which a single dry scan cannot see; (2)
  second threads are 1 to 2 mm deep, one or two DEM levels, and appear only at a prominence equal
  to the vertical resolution; (3) one slope serves every thread, while the two DEM 1 threads have
  different slopes over x 0.72 to 1.04 (thalweg drop 23.4 mm and 27.8 mm over 0.32 m: about 0.073
  north and 0.087 south along x), which shifts discharge shares; (4) neither scan is shown to be at
  equilibrium; (5) L_fill of 1 to 10 m against a reach of 1 m means few threads can be seen to
  close inside the scan.

## What could not be done

- A test with more than a handful of independent threads: the reaches hold 6 to 12 chains.
- Per-thread slopes, and stage measured rather than computed (scans are of drained beds).
- A time series (only one scan per run on this machine), so filling cannot be observed directly.
- DEM 2's discharge of 126 mL/s comes from the run log (SCAN.md: a "2 gpm" step at 180 min); its
  reach and slope were taken from this DEM only, with the same method as DEM 1.
- The 20-mm smoothing at 2 mm prominence gives more multi-thread sections on DEM 1 (8) than the
  10-mm smoothing (2); I did not find why. The north thread there lies 3 to 4 cm from the wall foot,
  within reach of a 20-mm Gaussian, so the wall may enter that case.
