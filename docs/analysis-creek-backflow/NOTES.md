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
