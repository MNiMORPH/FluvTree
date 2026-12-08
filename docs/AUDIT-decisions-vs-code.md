# Audit: decisions made against what the code does (2026-11-29)

> **Status at the end of 2026-11-29** (the list below is as it was written that morning). 1: the capacity rule,
> the width relaxation and the channel that is erased and formed are now defaults; the tapered law is still an
> argument of the closure; relief, the blend and Debord are off and set aside by AW. 2: a valley-wide channel is
> erased, no error. 3 and 4: there is no seed. 5: faces unchanged (mean geometry); the capacity rule removes the
> one-sided drain of a head channel. 6: reopening needs both the floodplain balance and more leaving than
> arriving. 7: not built. 8: relief set aside. 9: the forming channel has its own share of the water by
> conveyance. Tests now exist for the erased and formed channel, the capacity rule, the blend, the width
> relaxation, and two whole runs (`tests/test_dynamic_runs.py`); relief has none. Docstrings rewritten.

AW: "search for other changes to the code that haven't been properly made ... decisions that we have made that we
think should be implemented but have not been implemented. This is an area where I will not debug successfully
because I will believe that the code is different than it actually is."

Read for this: `src/fluvtree/solvers/evolving_channel.py` (constructor, `_read_initial_channel`, `_flow`,
`_section`, `_faces`, `_system`, `_march`, `_width`, `_finish_step`), `closures/gravel.py`,
`analysis-gravel-threshold/library_run.py`, the tests' use of each switch (grep), `DIAGNOSIS.md`, the checklist.
Not read line by line: `_newton`, `_advance`, the sand closure, the process presets.

## Decided, and the code does otherwise

1. **A solver built with its defaults is not the model of the discussion.** On by default: the exchange as a
   relaxation; states switched between steps. Off by default, each a private switch or an option: floodplain
   relief (`_floodplain_relief = 0`), the width as a relaxation (`_width_relaxed`), the reforming channel
   (`_reform`), the tapered transport law (`transport_law="wong_parker"`, sharp), the bank taper, Debord. The
   filling runs set the tapered law and, by environment variables, the trials; a run of mine names its switches
   in its output header.
2. **A channel as wide as its valley stops the run.** `_finish_step` calls `_check_width`, which raises
   `NotImplementedError` at `b >= 0.99 B`. AW's rule: a channel under wall-to-wall flow persists until erased.
   The relaxation's upper bound is `(1 - 1e-9) B`, so it can walk into the refusal.
3. **The seed is still inside the bank laws,** with or without `_reform`: `Hb = max(H, seed height)` in the
   widening and in the divisor of the narrowing (`_section`). AW: no bank laws on the seed; the seed deleted.
4. **Seed depth and floodplain relief are two numbers.** AW: one parameter for both. Seed: `(8.1 g**0.5 n)**6`
   (0.2045 m here); relief: `_floodplain_relief`, set by hand; neither reads the other.
5. **A face has the mean width and bank height of its two cells, closed or open.** AW's concern (the notch
   "amplified by the width of its downstream neighbor") is not addressed in the default; under `_reform` a
   closed cell has zero bank height and the width a channel would have, and the face is still the mean.
6. **Reopening by the default rule** is the floodplain's balance over the step (`_F_accepted < 0`), not "more
   sediment leaves the cell than enters"; the latter is in `_reform` only, and there it is in addition.
7. **Closing is forecast by a straight line** between the bank heights at the two ends of a step; the forecast by
   the time integral (AW, 2026-11-29) and a forecast of reopening are not built.
8. **The starting channel ignores the relief** (checklist item 4) and is found by the root of widening =
   narrowing, never by the relaxation.
9. **The newborn channel under `_reform` is sized with the cell's whole discharge,** bankfull, on the valley
   floor's slope. Which discharge it gets is AW's, not asked yet. The 0.9-of-the-valley cutoff is mine.

## Not covered by any test

Floodplain relief, the width relaxation, `_reform`, `_closed_width_threshold`, `_velocity_head_factor`: no test
names any of them. No test runs a filling river with channels closing in sequence (checklist item 2; one test
closes one channel). The 276 tests therefore say nothing about the configuration of the filling runs.

## Text that describes an older model

The module docstring and the class docstring of `evolving_channel.py`: "one scalar root per cell" for the width,
"A channel that forms anew ... later steps", "A cell whose channel would fill its valley is not yet supported",
the seed as "the smallest channel that a cell keeps". `docs/NOTE-filling-channel.md` describes the seed.

## Checked, and as decided

Energy slope from the energy line; sediment across faces at the face's section; the exchange relaxation (ETD1
form); stress from each part's own velocity under Debord, also in the face sections; the transport laws and
`k_Qs`; the bank taper (built as asked; measured not to move the stall, `DIAGNOSIS.md`, so the runs leave it
off); the closure's equilibrium width used only as a bracket and, in the trials, as the test of whether a channel
can exist.
