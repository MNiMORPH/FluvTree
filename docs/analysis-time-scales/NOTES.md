# Time scales and step length (analysis/time-scales, from feature/relief-floor at fbf857b)

STATUS: IN PROGRESS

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
