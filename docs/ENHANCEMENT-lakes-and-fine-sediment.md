# Enhancement (draft): standing water in the valley, and the fine sediment it traps

Status: **parked enhancement** (AW, 2026-11-26) – to be filed as a GitHub issue (label: enhancement).
Related: `DESIGN-general-width.md` (backwater, project 2; the non-erodible bed, project 3);
`ENHANCEMENT-mechanistic-bedrock-erosion.md` (the fate of abrasion fines).

## The idea

Valleys hold standing water: a lake behind a sill, a moraine or a landslide dam; a reach drowned by a rise in base
level; a tributary mouth ponded by a trunk stream that aggrades faster than the tributary can follow. A lake traps
sediment, the fine sediment included, which a river carries through without leaving a deposit. FluvTree moves bed
material only (gravel or sand), so at present a lake is a place where the bed-material flux stops and nothing else
happens.

The same accounting is wanted for a second problem, raised earlier by AW: fine sediment that fills in during rapid
aggradation. (AW to point to that earlier work so that it is linked here.) One record of it is the Whitewater River,
below.

## Evidence: the Whitewater's floodplains rose while its channels cut down (2026-12-07)

AW asked for this note after the evolving channel was set up on the sand-bed lower Whitewater (the September example,
`examples/whitewater/`, rebuilt for this solver). The record is Happ's valley transects, resurveyed in 1939, 1964 and
1994 (Wood, 2023, MS thesis, conservancy.umn.edu/handle/11299/259610; Wood et al., 2025, Scientific Data). Read from
the working copy `~/Dropbox/Papers/InProgress/WhitewaterHapp/GIS/WW_sedimentation_surveys.gpkg` (2024-05-28; the
published DRUM version may differ). Per transect, the bed is the lowest point and the floodplain the median station
elevation over the stations both surveys share (both definitions mine, not AW's):

| interval | transects | bed, median [cm/yr] | floodplain, median [cm/yr] | both rising | bed down, floodplain up |
|---|---|---|---|---|---|
| 1939-1964, all | 53 | -0.39 | +0.32 | 18 | 16 |
| 1939-1964, main stem | 13 | +1.28 | +0.95 | 10 | - |
| 1964-1994, all | 94 | -0.20 | +0.35 | 27 | 41 |
| 1964-1994, main stem | 13 | -2.33 | +0.72 | 5 | - |

Before 1964 the main stem's bed and floodplain rose together; after it, floodplains kept rising almost everywhere
while most beds cut down. The legacy sediment on those floodplains is fine (Wood, 2023).

**What the evolving channel does with bed material alone.** One reach at a time (8 Pa banks, `k_w` 3.149e-7,
`k_n` 1e-3), the head supply doubled for 100 yr: the floodplain rises at 55 to 80 % of the thalweg's rate, for `Xi`
of 0.00404, 0.0398 and 0.4 alike (cat 17 at 0.00404: thalweg +1.92 m, floodplain +1.47 m in 80 yr), because overbank
flow carries sand onto it. So the first pattern is within reach. The second is not, as I read the code (not tested):
a cell divides its net gain or loss of bed material between channel and floodplain by capacity, so a cell that loses
bed material loses it from its floodplain too; only the exchange moves bed material from channel to floodplain, and
only where the flow is deeper than the banks. A floodplain that rises over an incising channel needs material
outside the bed-material budget: item 2 and item 5 below.

**A stand-in exists now.** The segment field `floodplain_source` (`network.set_floodplain_source`) raises the
floodplain at a given rate, counted as bed material in the budget. At the junction at Elba (cats 6, 14, 16), 1 cm/yr
(about Happ's main-stem rate) took the run through its first 20 yr with no channel erased or cut, against 12 erased
or cut in 110 yr without it; 4 cm/yr did not prevent one in year 2. Where the start is far from equilibrium the
heads in a trunk's backwater fill at 0.95 to 1.06 m/yr, which no realistic rate of overbank fines matches; where
aggradation runs at centimeters a year, the banks it builds keep a channel open. Logs: `reach_runs/J_*fp*.log` in
the session scratchpad (not kept).

## What it needs

1. **Where the water stands.** With normal flow, a pool is a reach of adverse or zero bed slope; the finite-volume
   solver already carries no bed material up an adverse slope, so a pool behind a sill traps it and fills. With
   backwater (project 2), a lake is the reach in which the water surface is set by its outlet and not by the bed:
   depth is large, the friction slope is close to zero, and the transport capacity falls smoothly towards zero.
   Backwater is therefore the natural way to find lakes, their extent and their depth.
2. **A second sediment class.** Fine sediment (wash load: silt and clay, and sand where the bed is gravel) needs its
   own supply, its own flux down the network, and its own deposit. It does not take part in the bed-material
   transport law.
3. **A rule for where fines settle.** The simplest is a trapping efficiency for each lake, a function of its
   residence time or of depth over settling velocity. Fines that are not trapped pass downstream.
4. **Storage and stratigraphy.** The valley fill then holds two materials, so the stored volume per cell is tracked
   per class, and the bed rises by both. If the lake later drains and the river cuts down, what it erodes is a
   mixture, and the fines released rejoin the wash load. This needs at least a bulk fine fraction per cell, and at
   most a layered record.
5. **Fines during rapid aggradation.** When the bed rises quickly, fine sediment is buried in the pores of the bed
   material and on floodplains before it can be winnowed. The same second class and the same per-cell fine fraction
   serve: the rule in item 3 is replaced by one that depends on the aggradation rate.

## Consequences for the design now

- The finite-volume solver conserves one stored volume per cell. A second class means a second conserved quantity
  on the same cells and faces; the face-and-cell structure carries over unchanged.
- The porosity `lambda_p` becomes a property of the deposit and not a constant, once fines fill pores.
- A deposit of cohesive fines changes what the banks and the bed are made of, which touches the bank condition of
  the closures and the choice between the sand and gravel closures (`NOTE-sand-braided-noncohesive.md`, on its own
  branch).

## Open questions

- Is a single trapping efficiency per lake enough, or do the lakes of interest (for example Lake Pepin) need a
  settling calculation along their length?
- How much stratigraphy: a bulk fraction per cell, or layers? (TerraPIN and the valley-geometry coupling may already
  hold part of the answer.)
- The supply of fines to each channel head and from the valley walls.
