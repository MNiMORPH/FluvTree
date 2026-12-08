STATUS: COMPLETE (question answered; follow-up on K = 64's path at the end)

# Is there a growing mode that only short parts let grow? (analysis/growing-mode)

Branch analysis/growing-mode from feature/relief-floor at fbf857b. Analysis only (no src/).

Question (coordinator, 2026-12-08): case E with the relief floor (s = 0.05 m, b_r = 20 s,
docs/analysis-relief-floor/): K = 1-64 agree to 4 mm, K = 256 departs by 0.74 m, already
0.68 m after the first 5-yr step. Hypothesis: the semi-discrete system has an eigenvalue
with Re lambda > 0 near the bank top; backward Euler damps it when lambda dt > 2, so long
parts suppress it and only short parts let it grow.

Method: the linearization of the one-part map and of the semi-discrete rate, by central
differences of the solver's own one-part solve (_newton), about states early in case E.

## Log
- probe.py (out/probe_output.txt): K = 64 and K = 256 from E's start through 0.3125 yr via
  evolve. n = 132 nodes (tributary 0: 0-30, stripped tributary 1: 31-61, trunk 62-131).
  The first 5-yr call is split by _march into short parts (K = 64: 0.001221 ... 0.039 yr;
  K = 256: 0.001221 ... 0.00977 yr) before the nominal length. Where they part, at equal
  times (K256 - K64), largest at node 30 (tributary 0's last node, at the junction; NOT the
  stripped tributary), in z_t and b, not z_f:
    t = 0.0781 yr  z_t 0.07294 (node 30)  b 21.33 m (node 30)  z_f 1.5e-4
    t = 0.1562 yr  z_t 0.3025  (node 30)  b 110 m   (node 30)
    t = 0.2344 yr  z_t 0.1114  (node 30)  b 54.46 m (node 30)
    t = 0.3125 yr  z_t 0.1627  (node 29)  b 49.13 m (node 30)
  Not monotone: it oscillates. common.part (the solver's _newton, cells held open)
  reproduces evolve's part exactly (max diff 0 in z_t, z_f, b).
- lin.py (out/lin_K256_1_output.txt, out/lin_K256_4_output.txt): D = dPhi_dt/dx by central
  differences (dz = 1e-6 m, db = 1e-6 b), Newton tol 1e-12 (worst residual 8.6e-13 m).
  A = (D - I)/dt at dt = 1e-4 and 1e-3 yr. (I - D^-1)/dt is useless: D is near singular
  (eigenvalues 1e19-1e31; some directions are slaved), so A is read from (D - I)/dt.
  Largest Re lambda [1/yr], state K256_1 (t = 0.0195 yr):
    dt 1e-4: 6.2033 +- 14.1i, 6.1359 +- 14.48i, 5.9443 +- 13.97i
    dt 1e-3: 6.1239 +- 14.37i, 6.0615 +- 14.66i, 6.0502 +- 14.51i
  state K256_4 (t = 0.078 yr):
    dt 1e-4: 6.2298 +- 14.19i, 6.0769 +- 14.6i, 6.0664 +- 13.95i
    dt 1e-3: 6.1237 +- 14.4i, 6.0856 +- 14.69i, 6.0802 +- 14.42i
  So yes: a cluster of complex pairs with Re lambda ~ +6.1/yr, Im ~ 14/yr, the same at
  both short dt (it is the rate, not the step).
- lin.py, the one-part maps (same outputs): largest |mu| of D at dt = 5/256 yr:
  1.0683 +- 0.4864i (|1.174|), state K256_1; 1.0687 +- 0.4861i (|1.174|), K256_4.
  At dt = 5/64 yr: -3.38833 (real), then 1.29218, K256_1; -3.07168, then 1.00138, K256_4.
- analyze.py K256_4 (out/analyze_K256_4_output.txt): A = (D - I)/dt at 1e-3 yr has 55 of 396
  eigenvalues with Re > 0 (50 with Re > 0.5/yr). Leading: 6.124 + 14.4i /yr; crossing dt
  (|1 - lambda dt| = 1) 0.05002 yr (K ~ 100). BE factor |1/(1 - lambda dt)|: 5-yr part
  0.01285, K64 0.8065, K256 1.082. Eigenvector: width b (z_t 0.00428 m per m of b, z_f
  3.9e-6), tributary 0 (never stripped) nodes 24-30 at the junction, H ~ 4.9 m (full
  banks, NOT the floor/bank top); phase turns ~60 deg node to node (a wave about 6 nodes
  long), not odd-even (2 of 8 adjacent pairs alternate). Over all 55 Re>0 modes the b
  weight is on trunk 127-130 and trib0 27-30 (the junction).
  D at K256: 52 eigenvalues |mu| > 1.001; top 1.0687+0.4861i on the same fields, trib0
  22-28. D's factor on A's leading mode: |1.189| at K256, |0.3224| at K64.
  D at K64: 2 eigenvalues |mu| > 1.001: mu = -3.0717 (real), b at node 30 (trib0's
  junction node) = 1, nodes 21-25 alternate in sign (-0.306, 0.201, -0.196, 0.179, -0.164);
  and 1.0014. A second, different mode that only the long part shows (unexpected).
  (d) dead end: the departure's coefficients in A's eigenbasis are meaningless (V near
  defective: |d along Re>0| 84.68 against |d| 0.1986 for z_t, cancellation).
- check.py (out/check_output.txt): both modes are linear, not differences across a corner.
  K64 mode (mu = -3.0717): forward/backward quotient -3.072 for eps 1e-6 to 1e-2 m of
  width (-3.072/-3.11 at 0.1 m). K256 mode: on Re v, 1.064 for eps 1e-6 to 0.1 m.
  (d) Departure K256 - K64 at t = 0.0781 yr against the 55-dim Re>0 invariant subspace of
  A (ordered real Schur, orthonormal basis): per field |proj|/|d|: b 0.882 (b/240), 0.855
  (b in m); z_t 0.364, 0.366; random vector expectation sqrt(55/396) = 0.37. Share of |d|^2:
  0.2595 (b/240), 0.7313 (b in m), random 0.1389. So the width part of the departure lies
  along the growing modes, the thalweg part no more than chance; both are largest at node
  30, inside the modes' support (trib0 24-30).

## Answer
The hypothesis holds in its essentials, with two corrections. The semi-discrete system
(A = (D - I)/dt, dt = 1e-4 and 1e-3 yr, which agree) has growing modes: 55 eigenvalues with
Re > 0, the leading cluster 6.1 +- 14.4i /yr, complex (oscillatory, period ~0.44 yr), not
real. For complex lambda the backward-Euler test is |1 - lambda dt| > 1 (damped), which
crosses at dt = 2 Re/|lambda|^2 = 0.050 yr, between K = 64 (0.078 yr) and K = 256
(0.0195 yr), at K ~ 100. Measured one-part maps agree in sign: the factor on A's leading
mode is |0.32| for a K = 64 part and |1.19| for a K = 256 part (BE of A predicts 0.81
and 1.08; the scheme is not pure BE: width and exchange relax exponentially in dt).
Correction 1: the mode is NOT at the bank top or the floor: it is a width-bed wave (b
dominant, z_t 4 mm per m of width, z_f ~ 0) on the never-stripped tributary 0, nodes
22-30 at the junction, banks full (H ~ 4.9 m), phase turning ~60 deg per node, not
odd-even. Correction 2 (open): the K = 64 one-part map has its own growing mode,
mu = -3.07 per part (real, sign-flipping), on the width of node 30 with odd-even tails
on 21-25; it is not BE of any eigenvalue of A (that would need a real lambda ~ 17/yr; A
has none), so it is a property of the long-part scheme itself, measured at a state on
K = 256's path, not yet at a state on K = 64's own path.

## Follow-up (coordinator): the K = 64 map on K = 64's own path
`python lin.py K64_1`, `python lin.py K64_4` (out/lin_K64_*_output.txt), then
`python mu64.py K64_1|K64_4` (out/mu64_output.txt).
- K64_1 (t = 0.078 yr, after K = 64's first 5-yr call; H min 0.3744 at node 61): D at
  dt = 5/64 yr has 1 eigenvalue with |mu| > 1.001: mu = -2.6707 (real), then 1.0008. Its
  vector: b at node 30 = 1 (H 4.75 m), tails alternating on trib0 22-26 (-0.367, 0.252,
  -0.247, 0.231, -0.217); z_t 0.00288 m per m of b at node 30; z_f ~ 7.6e-7. The same
  mode as at K256_4 (-3.0717), present on K = 64's own path.
- K64_4 (t = 0.3125 yr; H min 0.509 at node 61): no real mu < -1. 13 eigenvalues with
  |mu| > 1.001; largest 1.1876 (real, positive), then 1.0807, 1.0372. The 1.1876 vector:
  b at node 60 = 1 (stripped tributary, one node above its junction, H 2.91 m), z_t
  -0.00291; small elsewhere (b 61: 0.112, 59: 0.0766).
- Same maps at the short dt agree with the K256 states: A's leading |mu| at 1e-3 yr
  1.00622 (K64_1), 1.00625 (K64_4); the K256-part map |mu| 1.17392 (K64_1), 1.17353 (K64_4).
So the -3 mode exists on K = 64's path at 0.078 yr and is gone by 0.3125 yr, replaced by
a real, non-oscillating growth of 1.19 per K = 64 part at the stripped junction node.
