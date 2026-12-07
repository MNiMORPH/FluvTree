# A friction weight for the split (two-flow option, split relaxation length)

STATUS: IN PROGRESS

Branch feature/split-weight (worktree ~/models/FluvTree-split-weight), from feature/dynamic-width at b5ca285.
AW's request (2026-12-07): "Attempt it with the derived relaxation length. Use a light Y test at a
tributary junction."

Plan: (1) verify the split's relaxation length lambda against the code's own rows; (2) build a friction
weight for the split, psi_s = psi(L / lambda), as an option off by default; (3) a light Y test at a
tributary junction against the divided channel (floor on and off) and two-flow at psi 1/2.

## Log (newest at the end)

- 2026-12-07: started. Read docs/analysis-two-flow/NOTES.md, `_fitted_psi`, `_fitted_pair`,
  `_energy_rows_two`, `_rows_two_system`, `_jacobian_two_system`.
