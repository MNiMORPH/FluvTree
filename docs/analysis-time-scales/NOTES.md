# Time scales and step length (analysis/time-scales, from feature/relief-floor at fbf857b)

STATUS: COMPLETE (2026-12-08)

Task (main session, 2026-12-08): (1) per-node physical time scales from the solver's
own quantities for E (floor on, s = 0.05 m, start and after 5 yr), C and D; compare with
the part lengths used (K = 1) and where the plateau began. (2) the plateau check with the
relief floor on C and D at K = 1, 4, 16, against the floor-off references
(docs/analysis-newton-failures/reference_out).

## Log

### 1. C and D with the relief floor at K = 1, 4, 16 (ref_floor.py, compare_floor.py)
The floor applies to both: C (flow_parts "two") ran with it without refusal (b_r = 1 m,
B = 500 m). Commands:
`python docs/analysis-time-scales/ref_floor.py docs/analysis-time-scales/out C|D K`
(three at once); `python docs/analysis-time-scales/compare_floor.py docs/analysis-time-scales/out C|D 16 1 4`
-> out/compare_C_K16.txt, out/compare_D_K16.txt. Logs out/log_*.txt:
```
C_floor_s0.05_K1: 150.4 s, 53 parts, 50 failed, shortest part 0.001648 yr
C_floor_s0.05_K4: 164.8 s, 63 parts, 50 failed, shortest part 0.001953 yr
C_floor_s0.05_K16: 127.1 s, 88 parts, 34 failed, shortest part 0.0009766 yr
D_floor_s0.05_K1: 3.3 s, 6 parts, 1 failed, shortest part 0.25 yr
D_floor_s0.05_K4: 2.8 s, 21 parts, 1 failed, shortest part 0.0625 yr
D_floor_s0.05_K16: 104.0 s, 124 parts, 42 failed, shortest part 0.0001907 yr
```
Largest |z_t(K) - z_t(16)| (node), floor on: C K=1 0.7649 (6), K=4 1.0580 (7);
D K=1 0.9462 (1), K=4 0.2172 (1). Floor off, against its own K=16: C K=1 0.0244, K=4
0.0077; D K=1 1.8972 (0), K=4 2.4657 (0). No plateau at K <= 16 with the floor for C
(K = 4 is further from 16 than K = 1 is) nor for D (falling about 4x per 4x in K: first
order, not yet flat). Floor on against floor off at K = 16: C 0.8678 (6), D 1.7638 (0).
Next: K = 64 for both (decisive).

### 2. K = 64 for C and D with the floor (decisive)
```
C_floor_s0.05_K64: 95.3 s, 207 parts, 13 failed, shortest part 0.001953 yr
D_floor_s0.05_K64: 152.7 s, 370 parts, 47 failed, shortest part 0.0001907 yr
```
`compare_floor.py ... C|D 64 1 4 16` -> out/compare_C_K64.txt, out/compare_D_K64.txt.
Largest |z_t(K) - z_t(64)| (node) / median, floor on:
- D: K=1 1.0003 (1) / 1.17e-03; K=4 0.2713 (1) / 1.48e-04; K=16 0.0541 (1) / 2.65e-05.
  First-order convergence, every error at node 1 (the channel that fills after the
  doubling); no plateau to 4 mm by K = 64, but monotone (about 4-5x per 4x in K).
  Floor off: K=1 1.9369 (0), K=4 2.5054 (0), K=16 0.0888 (1): not monotone.
- C: K=1 0.6833 (7) / 7.60e-02; K=4 0.1276 (6) / 1.88e-02; K=16 0.9935 (7) / 2.53e-03.
  The median converges first order; nodes 6-7 do not (K=16 further than K=4). Floor off,
  the same: K=1, 4, 16 all 0.78 m from K=64 at node 7 (the branch at node 7 of
  newton-failures section 7). The floor does not remove C's branch.
- Floor on against floor off at K = 64: C 0.1645 (5), D 1.7533 (0) (different starts:
  the floor-on start is built with relief).

### 3. Time scales (ts.py; out/ts_<case>_floor<0|1>.txt)
`python docs/analysis-time-scales/ts.py docs/analysis-time-scales/out CASE FLOOR`.
Definitions are in ts.py's docstring and at the top of each output. Fastest over the
nodes (node), floor on, with the K = 1 parts of the following step:
- E: T_w 0.0209 (1), T_db 0.0166 (30), T_cb 0.099 (30), T_fill 317 (30) at t = 0 (first
  step: 27 parts, 0.00122-1.09 yr); from t = 10 yr on T_w 0.021, T_db 0.014-0.016,
  T_cb 0.02-0.05, T_fill 1.2e3-8.2e3 yr, and every step is one part of 5 yr. The plateau
  (K = 1, 4, 16, 64 within 4 mm, docs/analysis-relief-floor) is at parts 240-350 times
  the fastest of these.
- D: T_w 7.1e-05, T_db 0.185, T_cb 0.0025-0.0054 yr throughout; T_fill 0.166 (0) at t = 0,
  then 0.00244 (1) right after the doubling at 150 yr (the node that carries all the
  K-error); parts 50 yr, then 0.25 yr (two), 0.5 yr.
- C: T_w 0.95-5.7, T_db 0.0028-0.0031, T_cb 0.0002-0.0014, T_fill 0.09 (9, then 7) to
  10.5 yr; parts 0.0017-0.42 yr.
Floor off the fastest scales are of the same size (out/ts_*_floor0.txt).

Reading (hypothesis, not tested further): the fastest relaxing scales (T_w, T_db, T_cb)
do not set the plateau: E plateaus with 5-yr parts against 0.015-0.02 yr scales,
because backward Euler damps a relaxed mode at any part length; those modes are at
their equilibrium (T_wg, the width's own change time, ~1e13 yr in E). The error sits
where a quantity is actually changing fast: D's node 1, T_fill 0.0024 yr, with parts
from 0.25 yr down to 0.008 yr (K = 64) still longer than it. C's nodes 6-7 do not
converge even at parts below T_fill there, which points at a branch, not resolution.
