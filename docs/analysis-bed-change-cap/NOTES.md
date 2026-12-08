# A cap on the bed change of a part of the march

STATUS: IN PROGRESS (2026-12-08)

Queue item 3 (AW away; "Continue working on items through" the saved queue). Branch
feature/bed-change-cap (from feature/dynamic-width at 22fa6ab), worktree ~/models/FluvTree-bed-cap.

Background: docs/analysis-bed-odd-even/NOTES.md (rounds 1-4): one long backward-Euler step of an
aggrading creek near bankfull alternates node to node; 200 steps do not. The literature
(docs/analysis-bed-odd-even/literature/) limits the bed change per computational step: HEC-6 to
1 ft or 10 % of the depth, whichever is less; Delft3D FM to dzbdtmax (0.1 m by default).

Plan: (1) diagnostic, no change of results: per node and part, the bed change, its ratio to depth,
and the bed Courant number, on the light Y and the 5- and 8-node bankfull fills, one 0.1-yr step
against 200 steps; (2) a cap in `_march` behind a private switch (off); (3) its effect and cost;
(4) tests, both tiers, defaults hash-identical.

## Log

### Step 1: the diagnostic (instrument.py, diag_parts.py, err_vs_measure.py, ref_check.py)

Measured per converged part and node (instrument.py wraps `_newton`; results bit for bit those of
round 3, e.g. light Y exact, one step: 0.2362 -0.0556 0.2413 -0.0577 0.3836):
- dz, the channel bed's change; dz / h0, over the depth at the part's start;
- the bed Courant number Cr = c_b dt / dx, c_b = d(net outflow of the cell)/d(z_t) / ((1 - lambda) b),
  from the solver's own Jacobian (`_system`) at the part's end, the flow (h, and sigma) eliminated
  through the energy rows, z_f and the width held. Checked against a finite difference with the
  flow solved again (light Y start, dt 0.01 yr): node 6 1.1834 against 1.1842, node 8 (at the
  bank top) 1.5434 against 1.5718. Also the least real eigenvalue eig_min of the whole matrix C
  (backward Euler multiplies a mode by 1 / (1 + e)).
Methods: divided with the fitted weight 10/3 ("exact"); two flows with the modal weight (it needs
the fitted weight: a first run without it had the modal weight off, `_modal_on`; rerun, the old
results kept out of git). Cases: light Y (creek nodes 5-9), lone 5- and 8-node bankfull fills at
+0.1 and +0.3 m. 0.1 yr in N = 1, 4, 20, 50, 100, 200 equal steps; error = max |dz(0.1 yr) - dz of
N = 200| over the nodes. The 200-step reference against 1000 steps: within 0.0012-0.0096 m in all
ten (ref_check_output.txt).

One 0.1-yr step against 200 steps (largest over parts and nodes; the ten case-method pairs):

| | one step | 200 steps |
|---|---|---|
| max abs(dz) [m] | 0.10-0.37 | 0.0028-0.0041 |
| max abs(dz) / h0 | 0.24-0.88 | 0.0065-0.0167 |
| Cr, largest | 1.1-9.4 | 0.083-0.121 |
| Cr, least | -0.88 to -4.00 | -0.014 to -0.032 |
| eig_min | -0.43 to -3.56 | -0.010 to -0.017 |
| error [m] | 0.12-0.52 | 0 (the reference) |

Cr < 0 is the bank-top trap in the solver's own derivatives: a node over its banks whose raised
bed sends less bed material out (the channel's load falls as the flow leaves it). eig_min < 0 is a
growing mode of the space-discrete system itself, present at every step length (200 steps:
-0.010 to -0.017 per part); backward Euler grows it by 1 / (1 + e) where the equation grows it by
exp(-e): at e = -0.886 (the light Y's second part) 8.8 against 2.4. So the long step does not cause
the growth; it exaggerates it and turns the response over node to node.

Which measure predicts the error (err_vs_measure_output.txt; 50 runs of N < 200): rank
correlation with the error 0.929 for max abs(dz), 0.928 for abs(dz)/h0, 0.919 for -eig_min, 0.908 for
max abs(Cr). Separation, runs with error < 0.02 m (15) against > 0.05 m (26): abs(dz) 0.0056-0.0157 m
against 0.0377-0.3746 m; abs(dz)/h0 0.013-0.064 against 0.110-0.877; -eig_min 0.021-0.049 against
0.115-3.56; abs(Cr) 0.158-0.466 against 0.390-9.36 (overlaps). So the bed change itself separates good
from bad, and the Courant number of the diagonal does not quite. The threshold for an error under
2 cm over 0.1 yr: abs(dz)/h0 per part below about 0.06 (HEC-6's 10 % sits between the two groups);
for an error near 1 cm, near 0.03.

Absolute against depth: here every depth is near 0.43 m (one creek), so the two are the same
measure scaled (rank correlations 0.929 and 0.928) and these cases cannot choose between them.
