# Kim and Jerolmack (2008), "The pulse of calm fan deltas": reading for FluvTree

COMPLETE (2026-11-27). Read in full from the PDF AW supplied
(`~/Dropbox/references/Kim, Jerolmack - 2008 - The pulse of calm fan deltas.pdf`; J. Geology 116, 315–330,
doi:10.1086/588830), main text only. **The online appendix, which holds the model's equations (A1–A5), is not in
the PDF and was not read.** Page numbers are the journal's. Measurement first; my reading for FluvTree is in the
last section and marked as such.

## What the paper reports

**Experiments** (p. 317; Table 1): two fan deltas in the XES basin (about 3 m wide, 6 m long), noncohesive
quartz and coal sand, steady supply and base level. XES 02: $Q_s$ = 0.0182 m³/h, $Q_w$ = 1.5 m³/h. XES 05:
$Q_s$ = 0.0035 m³/h, $Q_w$ = 0.35 m³/h.

**The cycle** (pp. 319–320; Fig. 3E): (1) channel cutting and flow focusing, (2) channel avulsion and lateral
migration, (3) backfilling, (4) sheet-flow deposition.
- Wet fraction: 15 to 45 % over 2–3 h (XES 02); 20 to 75 % over 8–10 h (XES 05). Peak-to-peak periods used in the
  model: 5 h and 12 h (p. 323).
- Sheet flow: deposition, a fan-shaped deposit, little shoreline advance. "Generally, a scour hole would initiate at
  some point on the fan surface and migrate rapidly upstream, focusing the flow into a more channelized pattern."
- Channelized flow eroded the surface and delivered sediment to the shoreline; the "newly formed channels migrated
  rapidly across the delta topset, reworking the entire fluvial surface."
- The end of the channelized phase: "Once the surface was reworked, a flow divergence generally developed somewhere
  downstream on the fan and gradually shifted upstream, backfilling the fluvial surface and returning the flow to a
  tabular style." During backfilling, little sediment reached the shoreline.

**Slopes** (p. 321): XES 05 surface slopes, averaged along the fan, of 0.0470 (channelized, 85 h) and 0.0497
(sheet, 95 h): a difference of 0.0027, or 6 % of the slope. XES 02: mean slope 0.036; a difference of 0.004
inferred from the 100-mm foreset wavelength, not measured.

**Storage and its time scale** (their Eqs. 1–2): $\Psi_s = 0.5\,\Delta S_t\,s^2 B_t$ and $T = \Psi_s/Q_{so}$.
They give $\Psi_s$ = 0.0318 m³ and $T$ = 9.1 h for XES 05 (observed 8–10 h), and 0.0456 m³ and 2.5 h for XES 02
(observed 2–3 h). The shoreline step per release (their Eq. 3) is 91 mm for XES 05.

**The one-dimensional model** (pp. 322–323): Parker et al. (1998) sand-bed fan with the active flow width
$B_{ch} = \chi B_t$, a delta foreset of fixed slope, no tuning.
- *Equilibrium:* at the mean wet fraction the slopes are 0.037 and 0.070 against measured 0.036 and 0.048. Between
  the extreme wet fractions the equilibrium slopes differ by 0.015 (XES 02: 0.028 at $\chi$ = 0.15, 0.043 at 0.45)
  and by 0.034 (XES 05), which is 4 and about 11 times what was observed or inferred.
- *Dynamic:* **the wet fraction is imposed as a sine wave in time over the whole profile**; the model then gives
  slope ranges of 0.005 (XES 02) and 0.003 (XES 05) against 0.004 and 0.003. The damping follows from the period
  being much shorter than the response time $T_{eq} = L^2/\nu$, $\nu = Q_{so}/(B_t S_t)$: about 60 h and 390 h.
- The model does **not** predict channelization. p. 327–328: it "does not include the fundamental instability that
  causes flow to transition from a sheetlike pattern to a more channelized regime."

**Their conjecture for the trigger** (pp. 325–326; Fig. 9): channel initiation as on hillslopes (Smith and
Bretherton, 1972; Loewenherz, 1991): convex surfaces resist channelization, concave ones channelize. Sheet-flow
deposition raises both slope and curvature; the profile is convex above, concave towards the shoreline, with a
slope maximum at the inflection. Mapped scour holes in XES 05 (82–87 h) "coincide very well with the point of
maximum slope at the inflection" (outside the first 0.6 m, which the inlet dominates), and migrate upstream as
knickpoints. They call the support qualitative and say a test needs denser topography and a two-dimensional model.

## A check of the paper's arithmetic (run 2026-11-27)

| quantity | from the paper's stated inputs | paper prints |
|---|---|---|
| XES 05, Eq. 1, $\Delta S_t$ = 0.0027, $s$ = 3.3 m, $B_t$ = 3 m | 0.0441 m³ | 0.0318 m³ (ratio 0.72) |
| XES 05, Eq. 2 with the paper's $\Psi_s$ | 9.09 h | 9.1 h |
| XES 02, Eq. 2 with the paper's $\Psi_s$ | 2.51 h | 2.5 h |
| XES 05, Eq. 3, shoreline step | 90.6 mm | 91 mm |

Eqs. 2 and 3 reproduce. Eq. 1 does not with $s$ = 3.3 m and $B_t$ = 3 m: the printed volume needs $s^2 B_t$ of
23.6 m³ (for example $s$ = 2.80 m at $B_t$ = 3 m; XES 02's printed volume likewise implies $s$ = 2.76 m). Which
input differs is not stated in the main text. With 0.0441 m³ the time would be 12.6 h, against 8–10 h observed
and their 12-h peak-to-peak period.

## Reading for FluvTree (interpretation)

1. **It is not a model of channel inception.** The flow width is an input. So it cannot be borrowed for plan
   step 4; it is the *consequence* half (width in, slope and shoreline out), and FluvTree's finite-volume solver
   with an imposed width already is that model.
2. **It supports the steepen-then-channelize sequence** of design hole 8 and adds two things the design lacks:
   *where* (at the slope maximum, the convex-to-concave inflection, not at the head), and *how it spreads* (a scour
   hole that migrates upstream as a knickpoint). A one-dimensional thalweg store can carry both: the trigger tested
   cell by cell fires first where the slope is greatest, and the incision then travels upstream through the
   thalweg's own Exner equation. No curvature criterion is needed for that; whether one improves it is open.
3. **How the channelized phase ends is a hole in the design.** In the experiments it ends by backfilling from a
   flow divergence downstream, once the surface is regraded and the shoreline has advanced. The design has the
   channel filling when its capacity falls below its load, which may give this at an advancing delta front, but it
   has not been run. This is the "channel must outgrow infilling" condition met from the other side.
4. **The damping result sets expectations for long reaches.** Slopes swing by only 6 to 11 % (0.0027 on 0.047;
   0.004 on 0.036) although the equilibrium sheet and channel slopes differ by tens of percent, because the cycle is
   far shorter than the response time. This agrees with the earlier finding that the large contrasts of hole 8
   (2.45 and 3.27 times) are local extremes, and it is the behavior a two-store model should show unprompted.
5. **A free test for step 4.** XES 05 gives a target that nothing in FluvTree is fitted to: with the experiment's
   supply, discharge and length, a model that channelizes by itself should cycle with a period near 8–12 h, a
   surface-slope range near 0.003 about 0.048, a wet fraction between about 0.2 and 0.75, and shoreline steps
   near 90 mm. It needs a moving shoreline with a foreset, which FluvTree does not have; a fixed-outlet version
   would test the period and slope range only. The disagreement in the storage volume above bears on the period.
