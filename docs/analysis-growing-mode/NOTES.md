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
