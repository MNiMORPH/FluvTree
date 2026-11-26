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
aggradation. (AW to point to that earlier work so that it is linked here.)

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
