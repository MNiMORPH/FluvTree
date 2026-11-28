# Enhancement: interaction of channel and floodplain flow (the Debord formula)

Status: **built as an option, off by default** (`floodplain_interaction="debord"` on `EvolvingChannelSolver`,
`CompoundChannelFlow`, and the process presets). Flow (cffe05a; AW, 2026-11-28: "Focus first on creating the same
flow hydraulics. We can think about transport next."): with it, FluvTree's overbank water surface is within 5 to
6 mm of MASCARET's (was 26 to 29 mm; `analysis-mascaret-check/README.md`). Stress (the commit after; AW: "use the
rho CF U squared one with Debord"): each part is stressed by its own mean velocity (Sect. "Bearing on the model").
Open: no morphodynamic run with it yet; whether it becomes the default is AW's.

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

Without drag between the parts, `rho g R S_f` with the section's friction slope is `rho C_f u**2` of each part's
own mean velocity, with `C_f = g / (K_r**2 R**(1/3))` (checked on a backwater in which the friction slope falls to
0.028 of the bed slope: the two agree to twelve digits at every cell). With Debord they part, because the channel
is slowed by the factor `A`. AW, 2026-11-28: "use a friction factor that is appropriate for equating the rho CF U
squared equation and the depth-slope product ... and use the rho CF U squared one with Debord."

As built: with the option, the slope in a part's stress is the friction slope of that part's own mean velocity,
`S_part = (u_part / (K_r R**(2/3)))**2`, so that `rho g R S_part = rho C_f u_part**2`. It goes into the
channel's transport, the bank stress and the narrowing of the width law, and the Rouse profile; the section's
friction slope stays in the energy equation. **My extension, for AW:** the floodplain's transport takes the
floodplain's own velocity by the same rule (he named the channel).

Measured (sand river, base level 3.0 m above normal, one 5-yr step, 1-km cells): where the floodplain carries
2.4 m of water the channel's stress is 0.8100 of the depth-slope value and the floodplain's load 1.21 times its
value at the section's slope; with 0.41 m over the floodplain, 0.9833 and 1.05. Engelund and Hansen's load goes as
the stress to the 5/2, so 0.81 in stress is 0.59 in the channel's load.

## What building it would take

Built: `fluvtree.hydraulics.debord_conveyances`, called where each of the two sections forms its conveyances
(both sections are differenced numerically, so no derivatives were written). Tests: `tests/test_debord.py`.
The constants 0.9 and 0.3 come from laboratory compound channels; this is a closure to choose, not a correction of
an error.

## Not done

- Its effect on a morphodynamic run (channel width and floodplain deposition in overbank flow).
- The overbank backwater used for the check is hard for the solver with or without the option: without it, the
  first 5-yr step takes 2 substeps and the second did not finish in 250 s; with it, the first takes 13 substeps
  (38.6 s). Not diagnosed.
