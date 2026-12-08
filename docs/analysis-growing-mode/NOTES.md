STATUS: IN PROGRESS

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
