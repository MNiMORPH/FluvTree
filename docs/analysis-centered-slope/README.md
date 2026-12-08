# Energy slopes as drops of the energy line, at faces and at centers (2026-11-28)

**What exists.** `EvolvingChannelSolver` (f269b62) takes every energy slope from the energy line (thalweg plus
specific energy at the cell centers). On 1-km gravel cells with a doubled supply it now differs from the
self-formed finite-volume solver by 0.07 m, where the one-sided rule it replaces differed by 4.0 m and the
scheme before the face sections by 1.0 m. The sand river at weak exchange still runs 2,000 yr without a failed
solve, and at zero exchange its channels no longer fill.

## AW's rule (2026-11-28)

On the reach's friction slope taken from its upstream center alone: "this feels like a definite problem. We should
consider averaging either at cell centers or cell faces." Then: "Should we calculate the energy slope directly on
the faces?" and "it sounds like the answer is to calculate the energy slope on the faces."

| Where | Energy slope | What it sets |
|---|---|---|
| Face between two centers | drop of the energy line from the one center to the other, over their distance | the face's flow depth (the face carries the discharge at that slope), and so the sediment that crosses it |
| Center with a node above and a node below | drop of the energy line from the node above to the node below, over that distance; on even cells, the mean of its two faces | the center's flow depth (the center carries the discharge at that slope), and so its exchange and its width law |
| Head (no node above) | the slope of the face below it | as a center |
| Outlet, `water_level="normal"` | the bed slope to base level (unchanged) | as a center |
| Outlet, a water level given | drop from the node above to the level at base level | as a center |

Choices of mine inside it, for AW: at a confluence each node above counts by its share of their discharge; the
head is one-sided; a trial state with the energy line rising downstream is refused (the step is shortened).

## Against the self-formed solver (`against_self_formed.py`, `refine_output.txt`, `../analysis-stage2-benchmark/transient_output.txt`)

Gravel, $\Xi = 1$, fast widening, 8 steps of 250 yr; largest difference of valley floor along the reach:

| Supply | Cells | Before face sections (45848f9) | Faces, one-sided slope (5045a44) | Faces, centered slope (f269b62) |
|---|---|---|---|---|
| doubled | 1 km | 1.04 m | 4.01 m | 0.071 m |
| doubled | 500 m | | | 0.027 m |
| doubled | 250 m | | | 0.015 m |
| halved | 1 km | 0.49 m | 2.12 m | 0.103 m |
| halved | 500 m | | | 0.081 m |
| halved | 250 m | | | 0.076 m |

(First two columns: `transient_output.txt` at those commits, widening time 1e-6 yr; third: `against_self_formed.py`,
`k_w = 1`. The benchmark's own numbers at f269b62: gravel 0.150 m doubled, 0.130 m halved; sand 0.074 m doubled,
was 0.023; 0.012 m halved, was 0.028.) Widths agree to 1.0 % (doubled) and 1.9 % (halved) on 1-km cells, and that
difference halves with the cell length.

With the supply halved the first 250-yr step of the gravel river is now taken in two halves: Newton's method does
not converge on the whole step (it did under the one-sided rule). The comparison above has the self-formed solver
take the same two halves. The remaining 0.08 m does not fall with the cell length; not diagnosed.

Head floodplain, doubled supply, widening time 1e-6 yr (`refine_output.txt`; "face" there is this tree): 594.150,
595.200, 595.716 m on 1-km, 500-m and 250-m cells, against the self-formed solver's 594.300, 595.303, 595.808 m.

## Weak exchange, supply doubled, target steps of 1 yr (`fill_steepen_reopen_*.txt`)

| Run | One-sided slope (`../analysis-face-sections/`) | Centered slope |
|---|---|---|
| Sand, $\Xi = 0.1$ | no notch; 0 failed solves; 2,000 yr in 177 s | no notch; 0 failed solves; 2,000 yr in 169 s |
| Sand, $\Xi = 0$ | no notch for 1,440 yr, then the whole reach a sheet; 2 failed solves | no notch in 2,000 yr; 0 failed solves; 90 s |
| Gravel, $\Xi = 0.01$ | head at the notch at 0.125 yr; 9.898 yr in 330 s; 2,528 failed solves | head at the notch by 0.109 yr; 8.956 yr in 330 s; 1,128 failed solves |

Sand at $\Xi = 0.1$: lowest bank height / flow depth 0.498 at 15 yr, 0.915 at 1,973 yr; valley-floor slope near the
head peaks at 2.967 times its start at 87 yr; `final_pattern_sand_0.1_40.txt`.

Sand at $\Xi = 0$ (`shoaling_history_output.txt`): the shoalest channel is that of cell 1 throughout. Its bank
height falls from 0.56 m at 50 yr to 0.088 m at 1,299 yr (0.088 of the flow depth), then rises to 0.48 m by
1,450 yr and stands at 0.52 m at 2,000 yr. No cell reaches the notch. Why it turns at 1,299 yr is not diagnosed.

**An alternation remains, in the width.** `final_pattern_sand_0_1600.txt`: at 1,600 yr the channel widths of
cells 4 to 23 alternate between about 3,460 m and 3,340 m (falling slowly down the reach: 3,484.7, 3,360.8,
3,470.5, 3,348.4, ...), and bank height / flow depth comes in pairs (0.4212, 0.4212, 0.4286, 0.4285, ...). At
$\Xi = 0.1$ and 40 yr the width falls down the reach in steps that alternate in size (22, 182, 243, 161, 215,
135 m). Hypothesis: a center's slope, the drop from the node above to the node below, does not see an energy
line that alternates from cell to cell. It has not grown into filled cells in these runs.

## Tried and set aside: a ghost face above the head set by the supply (`ghost_head.patch`, not in the tree)

AW, 2026-11-28: "yes, use the ghost node". Built: a ghost face one cell length above each head, with the energy
slope at which the head's own section carries the supply; the head's slope is then the drop from the ghost to the
node below. Gravel, supply doubled, 1-km cells, 8 steps of 250 yr: head floodplain 594.300 m (self-formed solver
594.300 m; without the ghost 594.245 m), largest difference along the reach 0.070 m. Supply halved: the first
250-yr step in two or three parts, largest difference 0.104 m, and the steady-state test on 20,000-yr steps does
not finish (solves fail down to steps of 5 yr and go on failing). The Jacobian matches differences at the head.

AW, the same day: "I might have suggested too soon. In the past, we had slopes and hydraulic geometries in
equilibrium with sediment supply. If this is not the case, or cannot reasonably be assumed to be the case, then
keeping them separate might be necessary." That is the case here: the head's width and bank height are states,
and the slope that carries the supply through the head's present shape is not the slope of an equilibrium. The
supply also already enters as a flux in the head cell's balance, so the ghost gave it a second, immediate path
into the head's flow depth. Hypothesis, not tested: that second path (ghost slope from the head's shape, shape
from the head's depth, depth from the ghost slope) is what stalls the solve when the supply is cut. The head
keeps the slope of the face below it, which is the same as extending the energy line upstream in a straight line.

## Tried and set aside: a center's flow depth as the mean of the depths at its two faces (`center_depth_mean_of_faces.patch`, not in the tree)

AW, 2026-11-28, after HEC-RAS's warning that a slope across two reaches gives "leap-frog errors": "A staggered grid
sounds like the right answer ... keep all the fluxes, all the energy, everything like that on the edges, and then
in the centers simply compute mass balances". The smallest step in that direction: no energy slope at a center;
its flow depth is the mean of the depths solved at the face above it and the face below it (a head: the face
below). Same check as for the centered slope (`centered_check.py` of the session; gravel, supply doubled, widening
time 1e-6 yr, 8 steps of 250 yr; sand, $\Xi = 0.1$, 40 steps of 1 yr): gravel head floodplain 593.909 m (centered
slope 594.150 m; self-formed solver 594.300 m); sand channel widths of the first ten cells 4,389.6, 4,367.0,
4,398.3, 4,104.2, 4,043.5, 3,730.9, 3,684.9, 3,393.0, 3,426.8, 3,240.6 m, which fall in pairs (centered slope:
4,765.3, 4,743.5, 4,561.4, 4,318.8, 4,157.5, 3,942.1, 3,807.3, 3,607.7, 3,499.5, 3,333.0 m). Worse on both. This
is one variant, not the whole of AW's proposal (flow depths as unknowns at the edges was not built).

## Tests (253 in the suite, 77 s; was 252, 34 s)

- `tests/test_face_sections.py::test_energy_slopes_are_drops_of_the_energy_line_at_faces_and_at_centers`: after
  a step that bends the profile, each face's slope and each center's friction slope are those drops (fails with
  the center's slope put back to the face below it alone: 65 of 99 centers off, by up to 8 %).
- `tests/test_evolving_channel.py`: the gravel comparison allows 0.15 m (was 4.5 m) and 2.5 % in width (was 7 %),
  and still requires the difference on 500-m cells to be under 0.6 of that on 1-km cells; the self-formed solver
  takes in halves any step this solver did. These limits are mine, for AW.
- the conservation test passes over a step that the solver took in two halves (the first, supply halved): its
  identity holds for one backward-Euler step.
- `tests/test_arrival_rule.py`: the hand-set "leaving" state is read on all cells but the last.

## Open

1. The alternation in channel width above.
2. Gravel at $\Xi = 0.01$ still crawls once its head is at the notch.
3. The first step of the gravel river with its supply halved (250 yr) needs two halves.
4. The suite takes 77 s (34 s before); not profiled.
5. `check_head_cell.py`, `which_cause.py`, `sweep.py`, `spill_trial.py` (stage 3) not rerun on this scheme.

## Reproduce

From this directory, `PYTHONPATH=../../src python against_self_formed.py`; `python shoaling_history.py`; from
`../analysis-stage3-closing`, `python fill_steepen_reopen.py sand 0.1 1 2000 330` (and `sand 0`, `gravel 0.01`);
from `../analysis-face-sections`, `python refine.py` and `python final_pattern.py sand 0 1600`.
