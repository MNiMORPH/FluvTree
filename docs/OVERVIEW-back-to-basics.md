# Back to basics: what this work is for, what is core, and the simplest build

Written 2026-11-27 at AW's request to zoom out: "I would like to bring this back to basics and the core things that
we've done here ... back towards the goal of involving backwater hydraulics, and ... holding alongside that the
goals that we developed of having more realistic channel and floodplain morphodynamics built into this model."

**This is a proposal for AW's review, not a decision.** `FRAME.md` remains the record of state; this note is the
map of what matters.

**Revised by AW's decision of 2026-11-27 (later the same day).** Sect. 4 below had the channel width at the
closure's equilibrium value in all three levels. That does not survive a backwater: at a low friction slope the
relation narrows and deepens the channel without limit. AW's decision: the equilibrium-width relation is limited to
the base GRLP and SRLP style models (level A), kept as benchmarks; levels B and C carry the width as a state and
never call the relation during a run. Width dynamics therefore move from "parked" (Sect. 7) to core, and the
coefficient count of the dynamic models is $\Xi$, $k_w$, and $k_n$ (default $8\,\Xi$). The 2:1 channel and the
seed channel belong to the dynamic models only. Read Sects. 4, 5 and 7 with this in mind; `FRAME.md` holds the
decision.

## 1. The goal, in two parts

1. **Backwater hydraulics** in a long-profile model on a network: rivers that enter lakes, base-level rise, and
   junctions where one river ponds another.
2. **Channel and floodplain morphodynamics realistic enough for the backwater to act on**: where the sediment goes
   when the flow slows, and what the channel leaves behind when it cuts down.

Everything else is in service of these, or it is parked.

## 2. The chain of reasoning that got us here

Each step was forced by the one before it.

1. A backwater needs a real cross section: a flow depth and a width. So the channel width $b$ had to be separated
   from the valley width $B$, for any river type. (*Width.*)
2. A bed that evolves under a backwater needs a conservative scheme and hydraulics solved together with the bed.
   (*Finite-volume solver; standard-step backwater in one Newton system; step-size control.*)
3. A deep, slow flow in a channel narrower than its valley spills. So the hydraulics needed the floodplain, and a
   resistance law that does not assume a wide channel. (*Compound channel; hydraulic radius.*)
4. Once the flow knows a channel from a floodplain, the sediment must too. GRLP's one bed elevation spread over the
   valley is right only where the channel sweeps the valley quickly. In a backwater with frozen channel geometry the
   channel stays narrow and deep, which is wrong. (*Two stores, thalweg and floodplain, with an exchange.*)
5. The exchange needs a rate. (*$\Xi$; the field database.*)
6. A channel whose bank height changes changes its width. (*Width dynamics: widening and narrowing coefficients.*)
7. A filled or buried channel has to start again somewhere. (*Channel inception; fans.*)

Steps 1 to 5 are the goal. Steps 6 and 7 are where the complication grew faster than the need.

## 3. What is core and built

| | State |
|---|---|
| Valley width against channel width; valley-confined rivers of any type | built, tested |
| Finite-volume Exner solver | built, tested |
| Step backwater solved with the bed; step-size control | built, tested |
| Channel with a floodplain in the hydraulics | built, tested |
| Two bed-material stores with exchange at $\Xi$ | built; runs at $\Xi = 1$ only |

194 tests pass. At $\Xi = 1$ the two-store solver follows the single-elevation solver to within 0.23 to 1.07 m over
32 to 364 m of bed change and conserves sediment to 3e-9 (measured earlier in this work).

## 4. The simplest build

**Three levels, each containing the one before, and one new parameter.**

| Level | Bed | Hydraulics | New parameters | When it is enough |
|---|---|---|---|---|
| A. GRLP | one elevation over the valley | normal flow | none | no backwater; the channel reworks its valley quickly |
| B. GRLP with backwater | one elevation over the valley | step backwater, channel and floodplain | none | backwater matters; reworking is still quick |
| C. Channel and floodplain | thalweg and floodplain | step backwater, channel and floodplain | $\Xi$ | reworking is slow against the forcing: terraces, incision that leaves the floodplain behind, a channel that fills first |

**The same choices as a 2x2 grid (AW, 2026-11-27).**

| | Normal flow | Backwater |
|---|---|---|
| **One bed elevation over the valley** | GRLP (level A). Built. | Level B. Built. |
| **Channel and floodplain, exchange at $\Xi$** | Level C. Runs at $\Xi = 1$; weak exchange does not yet converge. | Level C. Accepted by the solver (`water_level` as an elevation); not yet run or tested. |

The top row has no new parameter; the bottom row has one. The bottom row at $\Xi = 1$ returns the top row.

**Level C also works without a backwater (AW's note, 2026-11-27).** The channel-and-floodplain exchange does not
need a ponded reach: with normal depth at the outlet (`water_level="normal"`, the default of
`EvolvingChannelSolver`) there is none, and every test of level C so far runs this way. So the table is two
independent choices, the bed (one elevation, or channel and floodplain) and the flow (normal, or backwater), and
level C covers both flows. One qualification on the code as built: level C always solves the gradually varied flow
equations, which give close to normal flow where nothing ponds the river; it has no separate algebraic normal-flow
path as levels A and B's solver does.

In all three the channel width is the closure's equilibrium width, capped by the valley. No width dynamics, so no
widening or narrowing coefficient. Level C at $\Xi = 1$ is level B.

- **Levels A and B exist.**
- **Level C needs two things:** weak and zero exchange made to converge, and the exchange run under a backwater
  (steps 1 and 2 of the plan in `DESIGN-evolving-channel.md`). Then the build can stop.

Whether level C behaves well in a backwater with the width held at its equilibrium value is not known. It is the
first thing that step 2 will show, and it is what would bring width dynamics back in as a need and not as a design.

## 5. The coefficients

- **In the simple build:** one, $\Xi$.
- **If width dynamics are added later:** three per river (exchange $\Xi$, narrowing $k_n$, widening $k_w$), or two
  when $k_n$ is left to its default $8\,\Xi$. AW, 2026-11-27: the combination "seems like a reasonable simplification,
  although not always necessary". It is best supported for gravel (`NOTE-narrowing-and-exchange.md`).

## 6. Scoping: two numbers per river (deferred)

**AW, 2026-11-27: this can wait; the focus is building the tool.** These numbers say which cell of the grid a given
river needs. They do not change what is built, so they belong to applying the model, not to building it.

1. **Does backwater matter?** Backwater length, flow depth over slope, against the length of the reach.
2. **Does the channel keep up with its valley?** Reworking time, valley width over migration rate with
   $\dot\zeta = \Xi\,q_s / [(1-\lambda_p)\,h]$, against the time scale of the forcing.

Together they place each river at level A, B or C. They use only values in hand: the field $\Xi$, valley widths, and
the closures' depths and transport rates. Not yet computed.

## 7. Parked, with the work kept

| | Where it is kept | Why parked |
|---|---|---|
| Width dynamics (widening and narrowing at their own rates) | `DESIGN-channel-width-dynamics.md`, `NOTE-widening-coefficient.md`, `NOTE-narrowing-and-exchange.md` | equilibrium width may be enough; step 2 will say |
| Channel inception at 2:1; fans; XES 05 | `DESIGN-evolving-channel.md` hole 8, `analysis-fan-literature/` | needed only when a channel is fully buried |
| Fines, lakes filling with suspended load | notes in the design | AW deferred it |
| Engineered width; hydraulic radius as an option | built | special cases; they stay, and need no more work |
| More field values of $\Xi$ | `analysis-migration-field-data/` | enough in hand for scoping |

## 8. Not parked, and not started

From AW's four projects: the non-erodible bed with an exponential taper, and BDF2 at a bound. Neither depends on
level C. Whether they come before it depends on what the terrace research is waiting for.

## 9. Order of work proposed

1. (Deferred by AW: the scoping numbers of Sect. 6.)
2. AW's review of the stack from the bottom: width, then backwater, then the compound channel. These are levels A
   and B, and they are the goal's first half.
3. Level C: weak exchange, then exchange under a backwater. Stop and look.
4. The non-erodible bed and BDF2, before or after 3 as the research needs.
