# Enhancement: interaction of channel and floodplain flow (the Debord formula)

Status: **built as an option for the flow alone, off by default** (`floodplain_interaction="debord"` on
`EvolvingChannelSolver`, `CompoundChannelFlow`, and the process presets; cffe05a; AW, 2026-11-28: "Focus first on
creating the same flow hydraulics. We can think about transport next."). With it, FluvTree's overbank water
surface is within 5 to 6 mm of MASCARET's (was 26 to 29 mm; `analysis-mascaret-check/README.md`). **Open, AW's
to decide: what the channel's shear stress, and so its transport and width, become under it** (Sect. "Bearing on
the model"); and whether it becomes the default.

Before that it was held as a design note (AW, 2026-11-28). His reason, as dictated: "I'm not sure how much
complexity I want to add to this whole system before I just go more full complexity and solve, for example, array
isoval solution across the channel cross-section and flow tubes downstream." "Array isoval" is a ray-isovel
solution for the flow across the section (confirmed by AW). He added: "I want to make sure that different solution
methods retain some amount of simplicity versus complexity, and that we have different solutions versus solution
times nicely categorized. I believe Debord could be used, but I would like to think more about it first." So the
decision is his and pending; the wider aim is a set of solution methods ordered by complexity and run time, each
kept simple at its own level. The choice held
open here is between (1) a factor on each conveyance of the present two-part section, and (2) leaving the two-part
section as it is until a resolved cross-section replaces it.

Related: `analysis-mascaret-check/README.md` (the measured difference), `analysis-existing-codes/backwater-solvers.md`
(the survey agent's account of MASCARET, from which the formula and the table below are taken; neither is verified
by me against the theory guide line by line).

## What FluvTree does now

Channel and floodplain share one water level and one energy slope, and each carries water in proportion to its own
Manning conveyance (the divided-channel method). Nothing passes between them across the bank line.

## The Debord formula

An empirical rule, "derived from experiments on physical models" (MASCARET theory guide,
`2_1_Engines_FD_Principles.tex` lines 277 to 335), for the drag of the slow floodplain flow on the fast channel
flow. With `K_c`, `K_f` the conveyances, `A_c`, `A_f` the flow areas, `n_c`, `n_f` Manning's n, and
`r = R_f / R_c` the ratio of the hydraulic radii:

    K_c  ->  A K_c
    K_f  ->  K_f sqrt(1 + (A_c / A_f) (1 - A^2))
    A = A_0 = 0.9 (n_c / n_f)^(1/6)                      for r > 0.3
    A = (1 - A_0)/2 cos(pi r / 0.3) + (1 + A_0)/2        for 0 <= r <= 0.3

`A = 1` is the divided-channel method, and `A = 1` at bankfull (`r = 0`), so the correction starts continuously.
In MASCARET's source: `Sarap/repar.f90` lines 208 to 239.

## Size

The survey agent's evaluation of the formula (not a MASCARET run) for a rectangular channel 100 m wide with 3 m
banks, a 900 m floodplain, and Manning's n 0.03 in both:

| Depth over floodplain [m] | r | A | Total conveyance, Debord / divided | Channel share of Q, divided | Channel share of Q, Debord |
|---|---|---|---|---|---|
| 0.10 | 0.034 | 0.9968 | 0.9972 | 0.9703 | 0.9699 |
| 0.25 | 0.081 | 0.9829 | 0.9876 | 0.8849 | 0.8806 |
| 0.50 | 0.151 | 0.9493 | 0.9730 | 0.7326 | 0.7148 |
| 1.00 | 0.264 | 0.9034 | 0.9691 | 0.5190 | 0.4838 |
| 2.00 | 0.422 | 0.9000 | 0.9844 | 0.3305 | 0.3022 |

Measured in this work (`analysis-mascaret-check/mascaret_side_output.txt`, sand river, base level 3.0 m above
normal): FluvTree's water level differs from MASCARET's by up to 26 to 29 mm in about 7.8 m of depth, and the
floodplain carries 0.5651 of the discharge at the outlet in FluvTree against 0.5988 in MASCARET. With the option
on: 5 to 6 mm, and 0.5994.

## Bearing on the model

As built, the option changes the conveyances and nothing else: the channel's shear stress is still
`rho g R_c S_f` with the section's friction slope, which under Debord is slightly higher at a given depth. Read off
the formula (not from MASCARET, whose steady kernel stops at the water surface): the channel's own flow is slower
by the factor `A`, so the stress consistent with it on the channel's bed would be `A**2 rho g R_c S_f`, up to 19 %
lower for equal roughness, and with it the channel's transport capacity and the width that the channel holds.
Not built; AW: transport next.

## What building it would take

Built: `fluvtree.hydraulics.debord_conveyances`, called where each of the two sections forms its conveyances
(both sections are differenced numerically, so no derivatives were written). Tests: `tests/test_debord.py`.
The constants 0.9 and 0.3 come from laboratory compound channels; this is a closure to choose, not a correction of
an error.

## Not done

- The channel's shear stress, transport, and width under the option (above).
- Its effect on a morphodynamic run (channel width and floodplain deposition in overbank flow).
