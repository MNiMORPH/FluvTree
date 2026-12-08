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
