# Speed of the "section" fitted length

STATUS: COMPLETE

Branch feature/section-speed (worktree ~/models/FluvTree-section-speed), from feature/dynamic-width at
0a48b28. The job: the default tier went from about 80 s to 140 s when "section" became the default
fitted length (docs/analysis-section-default/NOTES.md); profile, make it faster without changing results
beyond round-off, show identity, measure.

## Result (read first)

Every change is bit-identical to the reference it replaced, which stays in the source as
`_section_fast = False` (EvolvingChannelSolver, class attribute) and is checked by
tests/test_section_speed.py (51 default-tier tests, 0.2 s or less each, and 2 long-tier ones; each
change shown to bite at a one-ulp change).

Identity (after cdfdb0d, against 0a48b28): default hashes with no fitted weight and with 10/3
(default_hash_{nofit,asis}_{before,after}.out) identical; the 36 flow cases of the default tier, on
1000, 100 and 10 m, from both starts: 432 of 432 depth arrays bit-identical, max |dh| = 0
(flow_cases_after.out against flow_cases_before.npz); the light Y, divided, fitted weight, 200 steps:
sha256 of z_t, z_f, h, b a5138ac2... before and after (light_y_after.out), so max |dz_t| = max |dh| = 0;
the floor run of floor_evolve.py (60 nodes, 5 x 20 yr, plain and scaled): bitwise equal.

Times, base (0a48b28, a `git archive` copy run from the scratchpad) then this branch, back to back on
the same machine (16 threads, 8 workers; load at the start 2.1 and 5.1, the second mostly the first
run's tail; nothing else heavy running):
- default tier 128 s -> 85 s (default_tier_base.out, default_tier_after.out; the tier at the start of
  the day, 0a48b28 alone: 132 s, default_tier_before.out). Per job (times_default_*.tsv):
  test_scaled_hydraulics.py 58.9 -> 26.9 s; test_fixed_channel_flow.py's four jobs 49.7, 45.5, 44.3,
  43.5 -> 33.5, 31.6, 30.8, 30.3 s; test_junction_level.py 38.3 -> 9.7 s; test_depth_weight.py
  26.6 -> 19.8 s; test_mixed_regime_flow.py 22.9 -> 18.9 s; test_bed_odd_even.py 21.0 -> 13.9 s.
  The tier is now set by test_fixed_channel_flow.py's jobs.
- long tier 164 s -> 155 s (load 5.0 at its start, 5.8 between; long_tier_*.out, times_long_*.tsv),
  sum of job times 996 -> 1022 s with the two new long tests (12-14 s each). Unchanged in the main: its
  longest job (the light Y with two flows, 123-125 s) and most others have two flows (where "section"
  is "exact") or no floor; test_mixed_regime_flow.py's Jacobian with the fitted weight 68.2 -> 48.7 s,
  test_evolving_channel.py's bed-material conservation [0.1-0.0001-0.5] 40.0 -> 22.5 s.
- the 36 flow cases (216 solves, 8 processes): 21.5 -> 12.4 s.
- a run with the floor and the fitted weight (floor_evolve.py, _section_fast True vs False in one
  process): set-up 10.45 -> 0.10 s plain, 13.57 -> 0.12 s scaled; 5 steps 3.95 -> 2.40 s plain,
  5.19 -> 3.37 s scaled (floor_evolve.out).
- the light Y evolve with the fitted weight and no floor: 5.3 s -> 5.4 s (no change: the fitted
  ratio was 13 % of it under the profiler and is 4 % now, which the noise covers).

## Log (newest at the end)

- 2026-12-08: started.
- Baseline, 0a48b28, load 3.9 at start (16 cores, nothing else heavy running): default tier 132 s,
  1132 passed (default_tier_before.out, times_default_before.tsv); longest jobs
  test_scaled_hydraulics.py 61 s, test_fixed_channel_flow.py 50 s and 47 s.
  Hashes (default_hash.py of docs/analysis-section-default, run from there):
  default_hash_nofit_before.out, default_hash_asis_before.out (with the fitted weight 10/3).
  The 36 flow cases (flow_cases.py before): 216 solves in 21.5 s on 8 processes, flow_cases_before.npz.
  The light Y, 200 steps of 0.0005 yr (light_y_evolve.py): 5.3 s, sha256 a5138ac2...
- Profiles (cProfile, one process):
  - test_scaled_hydraulics.py (55.0 s under the profiler): 52.9 s in one test (the Jacobian of the
    scaled form with the fitted weight and the floor); 49.2 s of it in _floor_table (909 builds: the
    finite-difference Jacobian changes the banks, so the table is rebuilt per residual), of which
    _floor_kink_section 26.3 s (93 e evaluations per build: 32 golden-section, 1 grid, 60 bisection),
    _floor_grid 18.2 s; _section_energy_slope 37.9 s in 375297 calls (27.3 s of it _geometry_two, i.e.
    call overhead on small arrays: 73 us per call).
  - test_fixed_channel_flow.py (112 s under the profiler, 185 tests): _floor_table 71 s (188 builds,
    0.38 s each on up to thousands of nodes), _floor_drop_from_above's quadrature 14.5 s;
    _section_energy_slope 67 s in 149445 calls, _geometry_two 45 s own time (0.3 ms per call: array
    work on (scan, nodes) arrays, not overhead); _floor_raw 14 s.
  - The light Y evolve (9.6 s under the profiler): no floor; _fit_ratio 1.3 s (13 %); the rest is the
    width law and the system as before.
  So the time is in the floor's table (its scans of e and n, and the bisection of e's corners), and in
  _geometry_two's array work on those scans; the fitted ratio's nine calls matter where arrays are small.
- 63e2fc9: stacked secants (one geometry call where there were three, nine). Bit-identical
  (identity_unit.py; flow cases 432/432 arrays; light Y hash unchanged); test_scaled_hydraulics.py
  45.0 -> 40.2 s; the flow cases 21.5 -> 21.2 s (array-bound: no gain).
- 8a3beab: E and S of the section from the geometry without its derivatives (`derivatives=False` of
  _geometry_two, _geometry_two_scaled, _shape_two_scaled). Bit-identical (16 configurations: form,
  Debord, relief, hydraulic radius; flow cases 432/432; hashes unchanged). Flow cases 21.2 -> 15.2 s;
  _section_e_s on a 363 x 2000 scan 167 -> 100 ms. The light Y: _fit_ratio 1.29 -> 0.28 s of the
  profiled evolve (4 % of it now).
- d196acc: the initial channel's search over widths left the floor out (`_section(..., floor=False)`):
  the scaled Jacobian test's two solver set-ups had spent 19.5 s of 37 s building the floor's table
  at each trial width (E is not read there). Bit-identical (long-tier test against the reference;
  default-tier test that the initial channel is the one with no floor). test_scaled_hydraulics.py
  40.2 -> 15.7 s. This cost was not new with "section", but "section" made each table build dearer.
- ff0a080: the floor's corners (_floor_kink_section) halved until a halving moves no bound (the step
  is a function of the bounds alone, so the bounds are those of all 60): corners stand still from the
  44th-48th halving on four 100-m cases. Small gain (about 12 of 93 evaluations of e per table).
- Mid-point default tier (ff0a080): 88 s, 1169 passed (default_tier_mid.out), longest jobs now the
  four of test_fixed_channel_flow.py (34-38 s each under 8 workers; the file alone 62 s serially).
- 8390e12: the floor's drop (_floor_drop_from_above, every residual) takes its quadrature at the nodes
  where the floor acts alone (_floor_parts, _floor_raw take nodes=). Flow cases 15.1 -> 13.6 s.
- 56fda28: the floor's table takes its quadrature over the (range, node) pairs where n < mu alone.
  Flow cases 13.6 -> 12.3 s; one table of F_banks_fall on 10-m nodes (2000 nodes) 0.60 -> 0.51 s.
- 31705c1: _floor_parts takes E, S at h +- d in one call of _floor_raw (per-call cost on small arrays).
- floor_evolve.py (a run with the public options stability_floor=0.1, friction_fit=10/3: the gravel
  network of test_scaled_depth.py, 60 nodes, 5 steps of 20 yr), _section_fast True vs False in one
  process, after 31705c1: plain set-up 10.29 -> 0.10 s, evolve 3.89 -> 2.41 s; scaled set-up
  13.34 -> 0.12 s, evolve 5.11 -> 3.31 s; z_t, z_f, b, h bitwise equal (floor_evolve.out).
- Left as they are (measured, judged not worth it): the golden-section searches of _floor_grid (30
  steps, no fixed point to stop at); sharing e between the corners' scan and n's scan (their grids
  differ in hc's arithmetic, so the values are not the same numbers); the cubes K**3 of E (x**3 is a
  general power in numpy 2.4, 5.5 times x*x*x, but x*x*x differs in the last bit at 27 % of values);
  restricting the regula falsi and the corners' halving to the elements still open (some 10 % of a
  table at most, by the counts above).
- Final measurements (above, "Result"): after cdfdb0d. flow_cases_after.npz was bit-identical to
  flow_cases_before.npz and is not kept (1.4 MB; flow_cases.py after remakes it).
