# Field-scale bar field in ANUGA: where do thread-margin fluxes equalize?

STATUS: COMPLETE (2026-12-07; started 01:30 CET)

Folder: docs/analysis-bar-field-fieldscale/. Sibling at laboratory scale: docs/analysis-bar-field/ (another agent).

## Log
- 01:30 folder and notes created.
- 01:35 COPIED from docs/analysis-bar-field/ (the laboratory agent's folder; read only): bars.py (mtime
  01:21:42) -> bars_lab_copy.py, unchanged, used by fieldbars.py; run_anuga.py (01:23:29) ->
  run_anuga_lab_copy.py, reference for run_field.py; analyze.py (01:27:36) -> analyze_lab_copy.py,
  reference for analyze_field.py. Definitions kept from the lab: theta_c 0.0495, Wong and Parker
  3.97 (theta - theta_c)^1.5, tau = rho g n^2 |u| u / h^(1/3), flow angle atan2(v, u), bed-load vector
  q s - G q dz/dn n - l_d dq/dn n, lambda = 0.12 D, cross-valley terms A = q sin phi, Gy, Dy.
  The lab uses G = 0.25 and 0.88; this brief asks 0.25 and r / sqrt(theta), r = 0.5: used here.
- scale.py / scale.out: PROPOSED S = 0.005, D = 0.045 m, k_s = 6.8 D = 0.306 m, n = 0.0324.
  THRESHOLD THREAD (theta = 1.2 x 0.0495): h_t = 0.882 m (19.6 D), u 2.01 m/s, q_w 1.773 m2/s,
  Froude 0.683; for Q_t = 100 m3/s: b_t = 56.4 m, b_t / h_t = 63.9.
- fieldbars.py: lab bar shapes with lab RATIOS to row spacing (W_ROW = 100 m) and wavelength (L = 400 m);
  H = h_t; S_STOSS 0.01, S_LEE 0.10 (lab 0.02, 0.20), S_MARGIN 0.04; plane run-out of 0.6 L.
  Base bed: detrended relief -0.51 to 1.01 m; construction classes: bar top 0.48, scour 0.16,
  stoss 0.14, margin 0.13, thalweg 0.075, lee 0.02 of the bar field.
- run_field.py: field flow is subcritical (Froude 0.68), so the outlet is a set-stage boundary at the
  normal depth of the plane run-out (not the lab's free outlet); wet start at plane + h_n.
  TEST (dx 8 m, 18000 triangles, base, Q 200): steady by 1500 s (dh max 3.6e-5 m; outflow 200.0
  against 200 in; sections 201.4, 199.8, 201.9, 199: the lab's 'section interpolation' error);
  ANUGA mass imbalance 1e-9 m3 of 1.9e5. Wet (h > 1 cm) over 100 % of the domain at Q = 200.
- MATRIX (PROPOSED), dx 4 m, 3000 s each, run_matrix.sh, two lanes of 4 threads:
  base (m 2, L 400, H/h_t 1, S_margin 0.04) at Q = 50, 100, 200, 400, 800 m3/s;
  at Q 200: H/h_t 0.5, 2; S_margin 0.02, 0.08; L 200, 800; mode 1 at Q 100, mode 3 at Q 300
  (Q per row spacing kept at 100 m3/s). Mesh check after: nL 2, dx 4 against 2.5 m.
- 01:38 the first run_matrix.sh was stopped and restarted (my pkill also stopped its lanes); base_Q200 and
  Hr0.5_Q200 kept running; the queue resumed behind them (run_matrix.sh as it now stands). L800 runs
  with nL 2 and m3 with tend 2500 s to stay near 15 min each.
- analyze_field.py: lab definitions + THREADS (transporting runs per cross-section split at bar crests)
  and MARGINS (margin line h = 0.5 h_max; fluxes in the valley-y frame as the lab, and in a MARGIN FRAME
  whose normal is the gradient of smoothed theta, inward). Cases G 0.25 / G 0.5/sqrt(theta), l_d = lambda G
  or 0, and a helical sensitivity (A = 7, as the lab agent).
- BASE (base_Q200, dx 4 m, 3000 s): CONVERGED: last-interval depth change mean 6.2e-6 m (max 1.2e-3 m at
  one spot), volume change 4.7e-13, section discharges 200.5 199.8 200.5 199.5 against 200 in;
  periodicity: depth at x vs x + L mean |dh| 0.006 m, corr 0.9987.
  MEASURED: wet everywhere (bar tops under 0.256 m median, 0.29 H); 24 % of the window transports.
  Transport sits on the BAR HEADS (stoss: 71 % transporting, theta/theta_c 1.06 median) and the diagonal
  crossings between rows; confluence scours 0 % transporting (theta/theta_c 0.84), thalweg class 21 %.
  tau / (rho g h S_V): median 1.03 wet, 1.46 transporting; by depth 1.5 (0.1-0.3 m) falling to 0.39
  (> 1.5 m): shallow cells over-stressed, pools under-stressed; load from tau / load from depth-slope 0.28.
  Flow angle |phi| median 11.8 deg, p90 41 deg.
  Threads: 0.89 per section; b_perp median 44 m, h_mean 0.61 m, b/h 93, theta/theta_c section-mean 1.27,
  thalweg (deepest cell) 1.02. Margins (256, threshold-bounded), margin frame, G = r/sqrt(theta):
  flow angle INTO the thread median -18 deg (IQR -58 to +36): flow crosses the threshold lines;
  sum F / sum q = -0.708 (net OUTWARD: margins accrete), A/q dominates; G/q = +0.011 (inward, as expected
  on a bed falling to the thalweg; 0.0014 with G = 0.25); diffusion ~1e-8 m2/s (l_d ~ 1 cm against
  margins tens of m wide: negligible at field scale). Share of margins with F > 0: 0.39.
  dx 8 m (test) vs dx 4 m: transporting share 0.235 vs 0.244; ratio median 1.01 vs 1.03; margin F/q
  -0.58 vs -0.71.
- base_Q50: transport only in small patches at the saddles where flow spills diagonally from one
  gap between bars to the next (4.3 % of the window; bar tops under 0.058 m median); the diagonal
  thalwegs carry the flow at theta/theta_c 0.3 to 0.7. Margin F/q -0.07 (near balance), share F>0 0.60.
  Maps: fig_maps_base_Q200.png, fig_maps_base_Q50.png.
- ADDED (PROPOSED), because in the bar field the transporting 'threads' are riffle patches crossed by
  the flow rather than channels between bars, and the matrix does not vary thread width at fixed Q:
  (1) bar width b/W_ROW 0.5 and 0.85 at Q 200 (run_extra.sh), with the mesh check (mode 1, nL 2,
  dx 4 against 2.5 m); (2) a SECOND BED: one sinuous thread (L 400, amplitude 30 m, cut 1.5 h_t into a
  flat bar-top surface, margin slope 0.04), width at half depth b = 25, 40, 56, 80, 120 m at Q 100,
  and b = 56 at Q 50 and 200 (run_thread.sh; fieldbars.thread_params). Outlet stage for the thread bed
  is the Manning-Strickler normal stage of the straight outlet section. Smoke test (dx 8 m, 1500 s):
  sections 99.9 to 100.4 against 100.
- collect.py also gives a THREAD-level widening index Wi = (F_L + F_R)/(q_L + q_R) and a migration
  index Mi = |F_L - F_R|/(q_L + q_R) for sections bounded by threshold lines on both sides.
- 03:05 MATRIX DONE except mode 3 (stopped at 1000 s of 2500: m1_Q100 reproduced base_Q200 to the
  printed digits, because the staggered rows with reflective walls at the outer rows are MIRROR-SYMMETRIC
  about every row: mode m is m mirrored copies of mode 1. Mode is degenerate in this construction.)
  Convergence of the matrix runs: last-interval mean |dh| 5e-8 to 1.6e-4 m, max 1.5e-5 to 1.4e-2 m (local
  unsteady spots); section discharges within 1 % of inflow (collect.out, derived/*.out).
- STAGE SERIES (base): bar-top depth / H 0.065, 0.136, 0.290, 0.616, 1.184 at Q 50, 100, 200, 400, 800;
  window transporting 0.043, 0.077, 0.244, 0.630, 0.951. Scours: 0 % transporting up to Q 200, 80 % at
  400, 94 % at 800 (theta/theta_c 0.21 -> 1.53); bar tops 0 -> 100 %; the 'thalweg' class (low ground
  along the bar flanks) the least transporting at Q 800 (48 %). Exner imbalance mean|E| L / mean q:
  45, 50, 41, 19, 13: the fixed bed is closest to Exner balance above bar-top stage.
- MARGINS (all runs): A/q dominates; |G/q| 0.008 to 0.048 (G = r/sqrt(theta)), 0.001 to 0.006 (0.25);
  |D/q| <= 0.006. F/q -0.07 to -0.71, +0.31 only at Q 400. Thread level (1057 sections, both sides
  threshold): Wi -0.446, Mi 0.678: one margin cut while the other accretes (shifting) dominates.
  Wi against section-mean theta/theta_c: +0.29 (1.0-1.1), +0.004 (1.1-1.2), -0.42 (1.2-1.3), -0.63, -0.13,
  -0.66; per run below/above 1.15: below > above in 9 of 11 runs (exceptions Q50, Q400).
  On base_Q200 the section Wi correlates with the along-stream change of theta at 0.908 (new column
  dthds): widening where the thread accelerates, narrowing where it decelerates.
- 03:26 machine load average about 40 (other users' jobs and the laboratory agent's three ANUGA runs): my
  runs slowed to ~20 min. run_extra.sh and run_thread.sh (not yet started) REPLACED by run_final.sh:
  mesh check (mode 1, nL 2, dx 4 vs 2.5 m) at tend 1500 s (base steady by 1500 s: mean |dh| 1.1e-5 m),
  and four thread runs at tend 2000 s (b 25, 56, 120 at Q 100; b 56 at Q 200). NOT RUN: thread b 40, 80
  and b 56 at Q 50; mode 3 (degenerate, above).

## RESULTS, bar field (collect.out, fig_balance.png, fig_maps_base_Q200.png; numbers pasted from them)

Definitions: analyze_field.py docstring. Threads = transporting runs of a cross-section split at bar
crests; margins = the line h = 0.5 h_max on each side; fluxes in the margin frame (normal = grad theta).

1. STRESS AGAINST THE DEPTH-SLOPE PRODUCT (S_V = 0.005). Median tau / (rho g h S_V) on wet cells 0.89 to
   1.24 across the runs; on transporting cells 0.90 to 2.40 (highest at low stage). By depth (base_Q200):
   1.52 at 0.1-0.3 m, 1.62 at 0.3-0.6, 0.91 at 0.6-1.0, 0.46 at 1.0-1.5, 0.39 deeper. Load computed from
   tau over load computed from the depth-slope product: 0.21 (Q 50), 0.32, 0.28, 0.54, 0.78 (Q 800).
   Shallow ground over bar heads is over-stressed, pools and scours under-stressed; the depth-slope
   product over-predicts the load 1.3 to 5 times.
2. WHERE TRANSPORT IS. Below bar-top stage the transporting zones are the bar heads (stoss) and the
   saddles where flow crosses diagonally from one gap to the next (|phi| up to 40 to 60 deg); the
   confluence scours do not transport (theta/theta_c 0.21 to 0.84) until Q 400 (0.80 of scour cells)
   and Q 800 (0.94). 'Threads' in this fixed bed are short transport patches crossed obliquely by the
   flow, not channels parallel to their banks.
3. MARGIN TERMS. Advection by flow crossing the margin (A) is the whole net flux: |A/q| 0.09 to 0.73;
   gravity |G/q| 0.003 to 0.048 with G = r/sqrt(theta) (theta near critical gives G about 2), 0.001 to
   0.006 with G = 0.25; diffusion |D/q| 0.0007 to 0.006 with l_d = 0.12 D G (about 1 cm against margins
   tens of meters wide; l_d = 0 changes F/q in the third decimal). The helical correction (A = 7)
   changes F/q by at most 0.05. Margin flow angle (into the thread) median -20 to +22 deg by run.
   Balance A = -G would need flow within 0.1 to 5 deg of the margin; the fixed bars give tens of deg.
4. WIDEN OR NARROW (bar-field runs pooled, m1_Q100 excluded as a mirror copy of base_Q200; final
   collect.out). Thread sections bounded by threshold lines on both sides (1276): one margin cut
   while the other accretes dominates (migration index 0.653 against widening index -0.420).
   Share of sections widening falls with section-mean theta/theta_c: 0.72 (bin median 1.05), 0.52
   (1.15), 0.37 (1.26), 0.31 (1.33), 0.38 (1.49), 0.10 (1.76); load-weighted Wi +0.04, -0.03, -0.38,
   -0.58, -0.17, -0.66: the sign changes between theta/theta_c 1.05 and 1.15. Per run (split at 1.15,
   a PROPOSED split), sections below widen more than those above in 9 of 12 distinct runs;
   counter-cases base_Q50 (-0.60 below, +0.01 above), base_Q400 (+0.05, +0.57), bw0.85 (-0.81, -0.49).
   Against b_perp / h_mean: share widening 0.54 (bin median 15), 0.43 (29), 0.50 (49), 0.37 (69),
   0.34 (89), 0.30 (122), 0.20 (186): Wi negative in every bin below b/h 100 and not monotonic: no
   sharp attractor in b/h.
   MECHANISM (measured): section Wi against the along-stream change of theta (dthds): sections
   accelerating faster than 0.01 /m widen (0.95 of 380; Wi +0.37), those decelerating faster than
   0.01 /m narrow (0.02 of 264 widen; Wi -0.92); correlation 0.65 pooled (0.91 in base_Q200);
   corr(theta_mean, dthds) -0.11.
5. STAGE (base). F/q -0.07, -0.53, -0.71, +0.31, -0.22 at bar-top depth / H 0.065, 0.136, 0.290, 0.616,
   1.184. Above bar tops (Q 800) 95 % of the belt transports, threshold-bounded threads nearly vanish
   (10 sections with both sides threshold), the lowest-stressed ground is the 'thalweg' class along the
   bar flanks; Exner imbalance mean|div q| L / mean q falls from 41 to 50 below bar-top stage to 19
   (Q 400) and 13 (Q 800).
6. MESH CHECK (mode 1, nL 2, window 0.75 L, 1500 s; dx 4 against 2.5 m): transporting share 0.231 /
   0.238; median tau/tau_DS wet 1.003 / 1.001, transporting 1.40 / 1.37; load ratio 0.257 / 0.281;
   section-mean theta/theta_c 1.26 / 1.29; thalweg 1.021 / 1.019. Gradient-based quantities move more:
   margin F/q -0.61 / -0.76, G/q 0.017 / 0.009, share F > 0 0.46 / 0.39, Exner imbalance 40.5 / 48.6.
   Signs and orderings hold; magnitudes of margin terms carry about 25 % (F/q) to a factor 2 (G/q)
   mesh uncertainty. dx 2.5 at 1500 s: mean |dh| 2.2e-4 m (less settled than dx 4: 1.0e-7 m).
7. SINUOUS THREAD (second bed; width b at half depth, Q 100, bank height 1.32 m = 1.5 h_t; tend 2000 s;
   last-interval mean |dh| 6e-6 to 3.4e-4 m). b = 25, 40, 56, 80, 120 m (b / b_t 0.44 to 2.13):
   section-mean theta/theta_c 1.23, 1.27, 1.24, 1.12, 1.05; thalweg 1.32, 1.40, 1.32, 1.12, 1.01;
   transporting-zone width b_perp 26.7, 33.0, 36.9, 38.2, 26.6 m; b/h 27, 32, 38, 45, 42.
   Flow is within about 1 deg of the margins (median phim 0.2 to 0.6 deg; 2.2 deg at b 120): A/q 0.002
   to 0.006 (0.036 at b 120, where transport is in patches at the bends).
   G = r/sqrt(theta): G/q 0.074, 0.070, 0.055, 0.034, 0.022; D/q -0.006 to -0.004; net F/q +0.069,
   +0.070, +0.050, +0.030, +0.053; share of margins cut 0.89, 0.83, 0.75, 0.60, 0.52.
   G = 0.25: G/q 0.0087 to 0.0025, D/q -0.0007 to -0.0005, F/q +0.010, +0.014, +0.007, +0.005, +0.038;
   with the helical correction b 80 turns to -0.008 (the only negative thread value).
   At Q 200 (b 56; bar tops under 0.23 m, not transporting): theta/theta_c 1.48 mean, 1.69 thalweg;
   F/q +0.089, share cut 0.86.
   Every thread width cuts its margins on balance; the net inward flux falls with width as the
   section's theta approaches critical, and diffusion is 8 to 20 % of gravity (either G; largest at b 120).
   fig_thread.png.

## THE QUESTION: where do the fluxes equalize? (measurement first, then hypothesis)

MEASURED:
- In the sinuous thread, where the flow runs along the margins, gravity on the stress-driven load is the
  net flux and points into the thread at every width tried; it falls from 0.074 q to 0.022 q as the
  width grows from 0.44 to 2.13 b_t and the section's stress falls from 1.23 to 1.05 critical.
  Diffusion (borrowed length 0.12 D G, about 1 cm) is 8 to 20 % of it. No width tried balances; the
  trend points to balance only as the margin stress reaches critical, i.e. a threshold margin.
- In the bar field, the flow crosses the threshold lines at tens of degrees; the advective term is the
  net flux and gravity is 1 to 5 % of load. The sign follows the along-stream acceleration of the
  thread (widening where it accelerates, narrowing where it decelerates), so most sections shift
  sideways (one margin cut, one accreting) rather than widen or narrow.
- Pooled over the bar-field runs, the share of threads widening crosses one half near section-mean
  theta/theta_c = 1.15 (0.72 at 1.05, 0.52 at 1.15, 0.37 at 1.26), and the load-weighted widening
  index changes sign between 1.05 and 1.15. Against b/h, no sign change in the load-weighted index
  below b/h 100.
- Above bar-top stage (base Q 800, 1.18 H over bar tops) 95 % of the belt transports, threshold-bounded
  threads nearly vanish (10 sections), the least-stressed ground is the low ground along the bar flanks,
  and the reach is closest to Exner balance (imbalance 13 against 41 to 50 below bar-top stage).

COMPARISON WITH THE THRESHOLD THREAD (b_t 56.4 m, h_t 0.882 m, b_t/h_t 64, theta 1.2 theta_c):
the bar-field crossing at section-mean 1.1 to 1.15 theta_c lies just below Parker's 1.2; the threads that
carry it have run medians b_perp 12 to 96 m, h_mean 0.38 to 1.47 m, b/h 28 to 84
and their thalweg (deepest-cell) stress is 1.02 to 1.23 critical below bar-top stage. The sinuous
thread at b = b_t (56 m) is the Parker-like case: 1.24 mean, 1.32 thalweg, margins cutting at 0.050 q.

HYPOTHESIS (mine; NOT established): "A thread's margins are in balance where its section-mean Shields
stress is about 1.1 to 1.15 times critical." Support: the pooled crossing in the bar field (1276
sections, 13 runs); the per-run split in 9 of 12 runs; the sinuous thread's net flux falling towards
zero as its mean stress falls towards 1.05. Scatter: the share widening is never below 0.3 or above
0.75 in the bins between 1.05 and 1.5. Range: S 0.005, D 0.045 m, bar relief 0.5 to 2 h_t, wavelength
3.5 to 14 b_t, margin slopes 0.02 to 0.08, stages 0.07 to 1.2 H over bar tops, one bar geometry family.
Against it: (1) base_Q50, base_Q400 and bw0.85 split the other way; (2) the sign in the bar field
follows the along-stream acceleration (corr 0.65) more closely than the stress level (corr of stress with
acceleration -0.11), so the stress crossing may reflect where along the bars the sections sit, not a
balance of the margin itself; (3) in the sinuous thread no width balances at all (net cut at every width,
closest at 1.12 theta_c: +0.030 q); (4) margin terms change by 25 % (F/q) to a factor 2 (G/q) between
4-m and 2.5-m meshes. The simplest statement the runs support without the hypothesis: margins
parallel to the flow are cut by gravity until their stress is critical (Parker's argument, with
diffusion too small at field scale to hold a supercritical margin); margins crossed by the flow move
with the flow's convergence and divergence, so in a braided bar field the margins are set by where
the flow accelerates, not by a local flux balance.

## LIMITS
- Fixed schematic beds: Exner tendencies say how the beds would start to change, not where they end.
- Steady flow; depth-averaged; near-bed direction = depth-averaged direction except the helical
  sensitivity (Engelund-type, A = 7, PROPOSED; changes F/q by at most 0.05).
- Diffusion length 0.12 D G borrowed from laminar flume work, ASSUMED at field scale; l_d = 0 gives the
  same F/q to the third decimal.
- Mode is degenerate in the staggered construction with walls at outer rows (mirror symmetry).
- Thread and margin definitions (transporting runs per cross-section, margin line h = 0.5 h_max,
  normal = grad theta) are PROPOSED; the threshold theta_c 0.0495 and k_s 6.8 D as the laboratory agent.
- Mesh: dx 4 m for the matrix; margin terms carry 25 % to factor-2 mesh uncertainty (item 6).
NOT RUN: mode 3 (stopped; degenerate); sinuous thread at b 56, Q 50; a second slope or grain size;
unsteady flow; morphodynamic evolution; a laterally periodic domain (which would make mode meaningful).

## FILES
scale.py/.out (threshold thread); bars_lab_copy.py, run_anuga_lab_copy.py, analyze_lab_copy.py (copies
of the laboratory agent's files, versions 01:21, 01:23, 01:27); fieldbars.py (field beds); run_field.py
(ANUGA); run_matrix.sh, run_final.sh, run_final2.sh (runs; logs in runs/*.log; raw runs/*.npz ignored by
git); analyze_field.py (derived/TAG.out, _threads.csv, _summary.json, _fields.npz); collect.py/.out;
fig_maps.py -> fig_maps_base_Q200.png/.pdf, fig_maps_base_Q50.png/.pdf; fig_balance.py ->
fig_balance.png/.pdf; fig_thread.py -> fig_thread.png/.pdf.
- .gitignore: runs/*.npz (raw, 60 MB) and derived/*_fields.npz (20 MB, regenerable with analyze_field.py --save) are ignored; kept: logs, .out, threads csv, summaries, pooled npz.
