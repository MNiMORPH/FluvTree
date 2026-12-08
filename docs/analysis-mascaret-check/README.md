# MASCARET as an independent check of the flow solver (2026-11-28)

**What exists.** MASCARET's steady kernel (SARAP; TELEMAC-MASCARET v9.1.1 from conda-forge, in its own conda
environment `mascaret`) runs from Python through TelApy, and its water surface over a fixed bed is set beside
that of `EvolvingChannelSolver`'s flow equations (98d5777: energy slopes as drops of the energy line at faces and
at centers). In bank the two agree to 3.3 mm of water level in 4.915 m of depth at normal flow, and on a drawdown
curve FluvTree approaches MASCARET as its cells shorten. Overbank they differ by up to 26 to 29 mm, which does
not shrink with the cells; with the Debord formula switched on in FluvTree's section
(`floodplain_interaction="debord"`, cffe05a) that difference is 5 to 6 mm, and the floodplain's share of the water
at the outlet is 0.5994 against MASCARET's 0.5988.

AW, 2026-11-28: "Yes, use masquerade as an independent check."

## The case

Sand river of the tests (D 0.5 mm, n 0.035, Q 12,000 m³/s, valley 20 km, slope 1.5e-4, 202 km to base level),
closure with the hydraulic radius, channel 2,419.8 m wide and bankfull at normal flow (bank 4.9154 m), as the solver
starts it. The bed, floodplain and width are held. FluvTree: depths from the energy rows of `_system` alone
(`ours.py`), on cells of 2 km, 1 km and 500 m. MASCARET: the same section (rectangular channel in the middle of a
flat floodplain, vertical valley walls), two cross-sections with linear interpolation between them, sections
every 100 m, Strickler 1/n in channel and floodplain (`mascaret_side.py`). Not the same equations: MASCARET's
steady kernel is the momentum equation with the harmonic mean of two sections' friction slopes, and it composes
channel and floodplain by the Debord formula; FluvTree uses the energy equation and the divided-channel method.

## Measured (`mascaret_side_output.txt`; FluvTree minus MASCARET, water level, largest along the reach)

| Case (water level at base level) | 2-km cells | 1-km cells | 500-m cells |
|---|---|---|---|
| normal flow (normal level) | 3.3 mm | 3.3 mm | 3.3 mm |
| drawdown, in bank (1.5 m below normal) | 33.6 mm | 10.0 mm | 7.8 mm |
| backwater, overbank (3.0 m above normal) | 28.6 mm | 26.3 mm | 25.8 mm |

Drawdown, at the outlet cell (x = 200 km): -33.6, -10.0, -1.2 mm. Overbank: the largest difference is near
x = 180 km, where the flow first leaves the channel (-27.0, -25.6, -25.3 mm); the floodplain's share of the water
at the outlet cell is 0.5988 in MASCARET and 0.5651 in FluvTree (2-km cells).

Hypothesis, not tested: the 3.3 mm at normal flow is MASCARET's tabulation of the section (every 0.025 m of
level here).

## With the Debord formula in FluvTree's section (`mascaret_side_debord_output.txt`, solver cffe05a)

AW, 2026-11-28: "Focus first on creating the same flow hydraulics. We can think about transport next." The option
changes the two conveyances alone (`fluvtree.hydraulics.debord_conveyances`, written from MASCARET's
`Sarap/repar.f90`); the channel's shear stress is still that of its hydraulic radius and the section's friction
slope.

| Case | 2-km cells | 1-km cells | 500-m cells |
|---|---|---|---|
| normal flow | 3.3 mm | 3.3 mm | 3.3 mm |
| drawdown, in bank | 33.6 mm | 10.0 mm | 7.8 mm |
| backwater, overbank | 6.1 mm | 5.2 mm | 5.0 mm |

The in-bank cases are unchanged, as they must be. Overbank, near x = 180 km: -4.6, -3.2, -2.9 mm (were -27.0,
-25.6, -25.3); the floodplain's share of the water at the outlet cell is 0.5994 (MASCARET 0.5988; was 0.5651).
The overbank difference was the Debord formula. What is left overbank (5 mm near x = 160 km, where the 3.3 mm of
normal flow is already present) is not examined.

## Not done

- Gravel river (higher Froude number, where the energy and momentum forms differ more); a confluence.
- A check of the coupled model: MASCARET's sediment module COURLIS is channel-only, single-reach.

## Reproduce

`conda create -n mascaret -c conda-forge opentelemac numpy` (done on this machine 2026-11-28). Then, here:
`PYTHONPATH=../../src python ours.py` and `conda run -n mascaret python mascaret_side.py`; each with the
argument `debord` for FluvTree's section with the Debord formula.
`sarap_template.xcas` is the steering file of MASCARET's example `03_Compound_Channel`, edited by
`mascaret_side.py`.
