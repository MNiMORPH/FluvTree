# Creek backflow: phi > 1 at the creek's last node under strong backwater

STATUS: IN PROGRESS

Branch analysis/creek-backflow (worktree ~/models/FluvTree-creek-backflow), from feature/dynamic-width at
17e5ab0. Asked (AW, 2026-12-08, "Send an agent to chase" this): on the light Y
(docs/analysis-split-weight/y_test.py) with base level raised 1.0 m, phi at the creek's last node (9) is
2.60 (junction "level") and 2.71 (junction "energy"), found in docs/analysis-two-flow-level-scaled/NOTES.md.
phi > 1 means Q_c = Q (1 - phi) < 0: the creek's channel flows upstream there. Questions: (1) valid
solution or artifact; (2) is it physical (literature); (3) mechanism and proposals. No fix in src.

## Log (newest at the end)

- 2026-12-08: started.

## 1. Does it persist on 17e5ab0? (persist.py -> persist.out)

Flow alone (solve_flow, store=False, no floor), base level +0.5 and +1.0 m. Measured at +1.0 m, phi at
nodes 5-9 and Q_c at node 9 [m3/s]:
  level  fit 10/3, split None or fitted, depth None   phi9 0.834  Qc9 +0.982
  level  fit 10/3, depth modal (either split)          phi9 0.849  Qc9 +0.895
  level  fit None, split None (psi 1/2)                phi 5-9 [0.005 0. 0.131 0.638 1.955]  Qc9 -5.661
  level  fit None, split fitted                        phi9 0.833  Qc9 +0.989
  energy fit 10/3, split None or fitted, depth None   phi9 0.836  Qc9 +0.972
  energy fit 10/3, depth modal                         phi9 0.847  Qc9 +0.905
  energy fit None, split None (psi 1/2)                phi 5-9 [8.3e-05 0. 0.0116 0.272 2.970]  Qc9 -11.682
  energy fit None, split fitted                        phi9 0.835  Qc9 +0.978
At +0.5 m every case has 0.19 <= phi9 <= 0.41 and Q_c > 0.
So: the reversal at fit 10/3 is GONE on 17e5ab0 (there the fitted weight now always carries the split
weight, decision 4 of docs/analysis-depth-weight/BUILD.md; the 2.60 / 2.71 were the mirrored
floodplain weight). It PERSISTS under the old split with the constant weight 1/2 (fit None,
split_weight None): phi9 1.955 (level), 2.970 (energy). Every case with the split weight, and the
modal weight, gives phi9 0.83-0.85 at +1.0 m.
Also measured: in the two reversed cases the creek's water surface at node 9 is BELOW the trunk's at
node 10 (level 2.1277 vs 2.1475 m; energy 2.0536 vs 2.1462 m); in the others it is at or above it
(level 2.1472 vs 2.1472; energy 2.1572 vs 2.1469). phi alternates along the creek in the reversed cases
(0 at nodes 6, and 8 under level... see the rows above).
