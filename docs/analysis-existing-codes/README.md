# Existing codes for open-channel flow and river morphodynamics: what they do with our problems (2026-11-28)

At AW's request: "one of the benefits of the scientific community is using others' code"; "I would like to know
whether they've already solved some of the problems that we're facing, and or whether we could directly include
their code." Six agents read manuals and, where open, source. `BRIEF.md` is what they were given. **Everything
below is from their reports; I (Claude) read the reports, not the manuals or sources, so each statement is as
good as the citation beside it in the report named.** Nothing here was run except one ANUGA test
(`mike-anuga.md`).

| Report | Covers |
|---|---|
| `backwater-solvers.md` | open steady 1-D flow solvers: MASCARET (SARAP), STREAM-1D, SWMM, wrappers of HEC-RAS, others |
| `morphodynamics-codes.md` | MAST-1D (both versions, source read), OTTAR, Parker's e-book codes, SedFlow, Elv, Landlab, others |
| `hec-ras.md` | HEC-RAS hydraulics and 1-D sediment manuals, HEC-6 |
| `delft3d-sobek.md` | Delft3D 4, D-Flow FM 1D, SOBEK, SOBEK-RE (manuals and source) |
| `mike-anuga.md` | MIKE 11, MIKE 21C (manuals); ANUGA (source, one test run) |
| `other-packages.md` | MASCARET and COURLIS (source), SRH-1D, GSTARS, BASEMENT, CONCEPTS, iRIC, CCHE1D, MAST-1D |

## The comparison

**1. No code can be taken as a dependency for what we are building.** Every open backwater solver marches a
fixed bed section by section and returns a profile; none gives the derivatives a joint solve of flow and bed
needs. No open 1-D code has channel and floodplain stores, an evolving width, and a coupled implicit solve.
Every morphodynamic code read is split (flow, then bed) and explicit.

**2. Where the slope lives (the brief's problem 1). All of them have met a grid-scale mode.**

| Code | Friction loss between sections | Slope for transport | How grid-scale noise is held down |
|---|---|---|---|
| HEC-RAS | default average conveyance, $((Q_1+Q_2)/(K_1+K_2))^2$; also arithmetic, geometric, harmonic means | at the section; the option of the energy drop across two reaches "causes numerical instabilities (leap-frog errors)" | upwind sediment balance on a control volume around each section |
| MASCARET, COURLIS | harmonic mean of the two sections; option: upstream section alone | energy drop "led to high bed instabilities"; the section's own (Strickler) slope "highly recommended" | capacity of the upwind section |
| MAST-1D | average conveyance, as HEC-RAS | the node's own $(Q/K)^2$ | upwind, explicit |
| Delft3D, D-Flow FM, SOBEK | staggered: friction at the face only, nothing averaged | capacity at centers, upwinded to faces (the central option is "less stable") | staggering and upwinding |
| SOBEK-RE (older) | weighted mean of two sections' friction slopes | | |
| MIKE 11 | staggered (h and Q points alternate); steady option: centered mean shifting to 0.9 on the upstream section near critical flow | at h-points; "may generate short wave oscillations (wave length 2 dx)" | a space-centering weight |
| BASEMENT | | bed load wholly at sections "tend[s] to generate jags" | weighted edge flux |
| ANUGA (2-D bed load) | cell friction | centered face flux gave the same mode | a Rusanov (diffusive) term scaled by the bed-wave speed |
| SedFlow | head differenced over two and three cells, weighted at confluences | | |
| FluvTree, f269b62 | none: energy slope of a face is the drop of the energy line between its two centers | the face's, from that drop | the face's flux feels the difference between its two cells; no upwinding |

FluvTree's face flux is compact in the bed, which is what the others obtain by upwinding. Its two-cell slope is
used only for a center's flow depth and width law, not for transport; whether HEC-RAS's "leap-frog errors" is
the same thing as our width alternation is a hypothesis. A test here
(`../analysis-centered-slope/width_alternation_output.txt`): the alternation is 9 times smaller once narrowing
is on, and absent at $\Xi = 0.1$.

**3. Sediment between channel and floodplain (problem 3).** Delft 1-D, MIKE 11, COURLIS, CONCEPTS, GSTARS: the
floodplain carries water and no sediment. HEC-RAS: one store per section and a set of partition rules; its
Rouse-Diffusion method (Rouse profile above bank elevation, then lateral diffusion only) "does not account for
floodplain deposition by advection", "tends to chronically under-predict floodplain deposition", and was withdrawn
in 6.6. MAST-1D: two stores; exchange by migration with a point-bar height; overbank sand from the Rouse profile
above floodplain level with its base at 0.05 of the depth, times a calibrated trapping factor and the floodplain's
whole discharge. AW's arrival rule (water leaving a channel carries the concentration of the layer above its
banks) is the advective mechanism, with the same Rouse construction as MAST-1D and HEC-RAS.

**4. A channel that fills; valley walls (problem 4).** HEC-RAS: the run stops. Delft: the next level of the
section table. COURLIS: level filling. MAST-1D gravel: an instant avulsion (bed dropped one substrate spacing,
mass conserved), and widening capped at the valley margin. MAST-1D sand: all water as a sheet over the
floodplain width and a floor on bank height, which is what FluvTree's notch does.

**5. Width (problem 5).** No width change: Delft 1-D, MIKE 11, COURLIS. Retreat only: HEC-RAS (BSTEM), CONCEPTS
($E = K(\tau - \tau_e)$, the form of our widening term), MIKE 21C. Extremal hypothesis: GSTARS, SRH-1D (Chang).
Widening and narrowing as rates: MAST-1D gravel (widening at the rate the flow removes bank material; narrowing
relaxing to a minimum width) and MAST-1D sand (Eke et al., 2014: migration and width change are the mean and
the difference of the two banks' rates).

**6. Boundaries, coupling, speed (problems 6, 8, 9).** Upstream sediment: imposed load or equilibrium load
everywhere; no ghost node found. Coupling: split and explicit everywhere; speed from a morphological
acceleration factor (Delft) or quasi-steady flow series (HEC-RAS), not from the solver.

## What to use (AW's decisions so far in bold)

| Code | License | Use |
|---|---|---|
| MASCARET (SARAP), with COURLIS | GPL-3.0-or-later, as FluvTree | **independent check of the flow solver (AW, 2026-11-28: "use masquerade as an independent check")**; ideas: Debord correction for channel-floodplain interaction, critical-depth fall-back |
| MAST-1D 2.0 (gravel, Python) | none stated | **comparison (AW: "would be a good option for comparison")**; can be run and read, not copied |
| MAST-1D sand and mud (VBA); Viparelli and Eke equilibrium geometry | MIT | check of sand equilibrium widths; Eke et al. bank closure as an alternative width law |
| OTTAR 0.7.0 | GPL-3.0 | single-cell check of the width law |
| AgDegBW (Parker, C port) | none stated | fixed-width backwater benchmark, run locally |
| ANUGA | Apache-2.0 | 2-D check of water leaving and returning to a channel (needs its DE1 scheme and a mesh series) |
| HEC-RAS | closed | check of fixed-bed backwater only |
| STREAM-1D | MIT | convenient single-reach check; young |

## Not done

No comparison run has been made yet. Items the agents could not obtain or verify are listed at the end of each
report and marked UNVERIFIED in its text.
