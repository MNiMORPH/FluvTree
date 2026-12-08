# DESIGN (draft): a continuous thalweg, a floodplain beside it, and backwater on the two together

> **The plan of record is `DESIGN-evolving-channel.md`.** This note is the record of the discussion that led to
> it, in order, and is kept for its reasoning, measurements and AW's own words.

Status: **stage 2a built** (branch `feature/compound-backwater`, 2026-11-26; Sect. 6); stage 2b is a draft for
discussion. AW: this step "is quite significant and possibly quite
heavy". It follows `DESIGN-general-width.md` (width, backwater) and `ENHANCEMENT-hydraulic-radius.md` (step 1).

## 1. The problem

`z`, as GRLP and FluvTree track it, is a representative elevation of the whole valley cross-section: sediment is
stored across the valley width `B`. The backwater code uses the same `z` as the channel bed (water surface =
`z + h`). The two agree only where the flow runs wall to wall, or where the channel's geometry varies slowly along the
river. In a backwater they part: the channel bed decouples from the surface around it.

Two consequences already seen:

- a self-formed channel in deep standing water becomes narrow and keeps passing sediment (22.7 % of the supply at
  three normal depths), where a lake should hold it;
- with the hydraulic radius, a self-formed section in deep water lies below the discharge floor, where its width must
  be inherited from the channel's history, and there is no history to inherit from.

## 2. AW's thoughts (2026-11-26), kept as given

> The correct answer, I believe, requires significantly more floodplain and channel dynamics than we have in the
> model, and these would potentially bog it down, or at very least add much more complication than I think is
> appropriate at this moment.

> We should have a continuous river channel long profile through the thalweg. So the thalweg should be continuous
> from one cell to the next.

> If the river channel needs somehow to become narrower and deeper to pass sediment, this is going to require
> floodplain deposition. And this sort of deposition will raise the floodplain elevation there. But might actually
> become difficult because we're considering primarily bedload sediment.

> If we consider these channels to generally come with their own semi-infinite supply of fine sediment, then we
> could have gravel loss against the channel banks and fine sediment, sand and fine sediment deposition on the
> floodplain to create this transition. In the sand bed case, I imagine that we could just use sand everywhere or
> some combination of sand and fines across the floodplain itself as we find appropriate. Of course, the wishy-washy
> nature of my comments here makes it hard to think about real mass balance in these cases.

> Let's think about the case of the backwater. In this case, the channel could start out by depositing upon its
> floodplain, which is going to require that it narrow as well in order to maintain a bankfull flow carrying the
> same discharge, and that eventually this deposition and narrowing will lead to the channel no longer being viable
> and filling in.

> I'm wondering, in fact, if it's possible to run our step backwater on a combination rectangular channel with a
> width little b and depth h and floodplain. From this, we can find out if the whole system is ponding or not, and
> this can also help us to choose how to partition the backwater effect up the channel versus on the floodplain
> itself.

## 2a. The GRLP conception, as AW states it (2026-11-26)

> In GRLP, we use a single representative elevation with water and sediment moving in the way that allowed us to
> have a straightforward analytical solution. What we are really saying inside of GRLP is that there is a channel of
> some self-formed width that was smaller than that of the valley, and there is sediment moving through the channel,
> and the channel is always held at its bankfull condition and flowing for a fraction of time that is given by the
> intermittency. The sediment moving through the channel in this case is implicitly bed material sediment, which is
> capable of causing aggradation and incision. We do not explicitly include suspended sediment because in our
> conception, my initial conception, aggradation and channel-lateral migration would naturally just remove any
> deposits of finer sediment and replace them with bed material sediment. And incision would therefore also go
> through that bed material sediment, with any fine sediment that's there, which there shouldn't be in the
> conception, being able to be instantly removed. This would just simply be grains sitting interstitially between
> the gravels and therefore passively appearing and disappearing.

What follows from it for this note: (1) the valley fill is bed material throughout, so the sediment balance acts
over the whole valley width `B` (the limit `f_ch = 1`); (2) lateral migration is fast compared with aggradation and
incision, which is what lets one representative elevation stand for the cross-section; (3) the channel is always
self-formed and bankfull, so the representative elevation and the bankfull water surface move together; (4) fine
sediment carries no volume in the balance.

## 2b. A second set of ideas: channel, floodplain, and the partitioning of sediment (AW, 2026-11-26)

> Any expansion upon this that's well-principled should be made to be consistent with this principle of the
> bankfull hydraulic geometry and equilibrium with gravel bed channel.

A fully transient channel, with lateral and downstream stress distributions solved and a full sediment transport
profile, is wanted and is saved for later. For now, as AW gives it:

- The channel carries bed material load at its transport capacity, and in addition a finer suspended load with a
  concentration and a characteristic grain size. That finer load is what can deposit on the floodplain, to allow
  vertical aggradation.
- In a sand-bed river there may be both sandy and fine material carried high in the flow; in a gravel-bed river,
  fine material only. The Rouse number says which. For a representative class of fines it may be so low that the
  concentration is uniform over the depth, and need not be computed each time step.
- When the channel is filled just to its brim under normal bankfull flow, it transports material as in GRLP.
- In a backwater that floods it, the channel starts to fill in its own bed, and some of the channel's sediment moves
  laterally onto the floodplain: channel deposition to keep continuity through the channel, and lateral diffusion of
  sediment away from the channel to build up the floodplain.
- A floodplain with one elevation builds up uniformly, by how much sediment goes in.
- Where floodplains carry sediment there is a floodplain sediment discharge: another field beside the channel's
  sediment discharge, usually zero, whose divergence changes the floodplain's elevation.

AW notes that there are holes in this, to be described.

**On the Rouse number (computed 2026-11-26).** In a self-formed channel at bankfull the banks hold the boundary
shear stress at their threshold, so the shear velocity does not depend on discharge or slope: it is a constant of
the closure. With `P = w_s / (kappa u*)`, `kappa = 0.41`, and settling velocities from the Ferguson and Church form
(coefficients 18 and 1; from memory, to be verified):

| | u* [m/s] | 4 um | 20 um | 62 um | 125 um | 500 um |
|---|---|---|---|---|---|---|
| gravel, D = 0.03 m, at S = 0.002, 0.005 and 0.01 | 0.1698 | 0.000 | 0.005 | 0.045 | 0.159 | 1.020 |
| sand, bank stress 6 Pa, at S = 5e-5, 1.5e-4 and 5e-4 | 0.0849 | 0.000 | 0.010 | 0.091 | 0.318 | 2.042 |

So for silt and clay the Rouse number is far below 0.1 (a uniform profile), and for a given grain size it is one
number per closure for every self-formed bankfull section: it need not be computed each step. It changes only where
the flow is no longer the bankfull self-formed flow (wall-bound, engineered, or in a backwater), where the shear
velocity falls and the fines begin to settle.

## 2c. The holes, as AW sees them (2026-11-26), and one way to close the main one

AW's points, in brief and in his terms:

- The channels keep their shape so that there is a bankfull channel-forming discharge all the time. For a channel to
  aggrade, or to narrow while its bed stays consistent with the reaches upstream and downstream, either the whole
  channel system of the reach incises to gain that geometry, or it fills in its floodplains to gain it.
- In a backwater there is overbank flow at low and decreasing shear stress, deposition on the channel bottoms, and
  so channels that get smaller while more material goes onto the floodplains.
- "The problem in this case is that I'm implicitly imposing a digital switch, in which case these backwater affected
  channels suddenly stop behaving like the equilibrium hydraulic geometry channels." A good way to smooth that
  transition is wanted.
- A channel too big for its flow: some widening and erosion and some deposition re-form its hydraulic geometry, and
  steepen the river a little locally, with a feedback while the bed elevation is tracked. AW expects this case not to
  be hard, since it can keep the equilibrium hydraulic geometry.
- The depositional case in a backwater is the harder one: the equilibrium hydraulic geometry may go away there,
  because the channel is no longer simply transporting sediment.

**A suggestion (Claude, for AW to weigh): the channel re-forms as fast as it moves bed material.** A channel can
only rebuild its banks and bed by moving sediment, so let the rate at which its width and bank height approach the
self-formed geometry scale with its bed-material discharge. GRLP's `valley-realism` branch already drives the lateral
migration rate from the sediment discharge in this way (`set_lateral_migration_coefficient`).

- Where the flow is bankfull and competent, transport is vigorous, the channel re-forms quickly, and the model is
  GRLP: the equilibrium hydraulic geometry is the limit of fast adjustment.
- In a backwater the friction slope and the stress fall continuously, the bed-material discharge falls with them,
  and the channel loses its ability to re-form. It keeps the shape it had and fills. Nothing switches: the same rule
  runs everywhere, and the backwater is its slow limit.
- The measure of departure from equilibrium is continuous too: the boundary shear stress over the bank threshold
  stress, which is 1 at bankfull self-formed flow and falls below it in a backwater. The Rouse number of the fines
  rises as that ratio falls (as its inverse square root), so their deposition on the floodplain turns on gradually
  over the same range.

This needs one coefficient, relating the re-forming rate to the sediment discharge, and it does not by itself say
where the deposited bed material and fines go; those are the partitioning rules of Sect. 2b and 3.

## 2d. The transition between the two modes: equilibrium as an attractor (a suggestion, 2026-11-26)

AW's framing: within the normal-flow regime the discharge is constant and bankfull, as in GRLP; outside it the
discharge is the same but the channel need not keep pace, and may fill, widen and narrow under its own rules. "Anything
that is categorical and sharp seems necessarily wrong", and yet shallowing and broadening with deposition is the
opposite of what the equilibrium channel does. AW's OTTAR (transient channel width from bank erosion and from sediment
delivered to the banks, with a channel-and-floodplain depth relation) is held to the side as the fuller model.

**Suggestion (Claude): do not switch; let the equilibrium geometry be the state the channel is drawn to, at a rate
that the channel has to earn.**

- Width: `db/dt = (b_eq - b) / T`, with `b_eq` the self-formed width for the discharge and the *friction* slope.
  Widening (`b < b_eq`, banks above their threshold) is fast. Narrowing (`b > b_eq`) is built from sediment, so its
  time is `T_n = b H / (k_n q_s)`: the channel's cross-section over its bed-material discharge per unit width, with a
  dimensionless coefficient `k_n` (OTTAR's narrowing coefficient for noncohesive sediment plays this part).
- Depth: the thalweg moves only by erosion and deposition of bed material; the bank height is the valley floor less
  the thalweg.
- Taken implicitly, `b_new = (b_old + (dt / T) b_eq) / (1 + dt / T)`: for `dt >> T` this is exactly `b_eq` (GRLP,
  unchanged), and for `dt << T` the channel keeps the width it has.

Why this is graceful: in normal flow the channel moves bed material, `T_n` is short beside the time over which slope
changes, and the channel is slaved to its equilibrium. Into a backwater the bed-material discharge falls smoothly and
`T_n` grows without bound, so the channel stops following the equilibrium (which there is the narrow, deep channel
that would give the adverse thalweg) and instead keeps its width while its bed fills. One rule runs everywhere; the
two modes are its limits; what moves a reach from one to the other is the continuous ratio `dt / T`.

Sizes, for the self-formed bankfull channels of the two test rivers and `k_n = 1` (computed 2026-11-26):

| | b | H | q_s | T_n at bankfull | fraction of the way to `b_eq` in a 5-yr step, with q_s at 100 %, 10 %, 1 %, 0.1 % |
|---|---|---|---|---|---|
| gravel (Q = 100 m3/s, S = 0.005, D = 0.03 m) | 103.7 m | 0.588 m | 8.173e-05 m2/s | 0.024 yr | 0.9953, 0.9548, 0.6786, 0.1743 |
| sand (Q = 12,000 m3/s, S = 1.5e-4) | 2,429.7 m | 4.895 m | 2.376e-04 m2/s | 1.589 yr | 0.7588, 0.2393, 0.0305, 0.0031 |

The times are in years of bankfull flow; the intermittency lengthens them. For the sand river `T_n` is already
comparable with a 5-yr step at bankfull, so there the width would lag even in normal flow unless `k_n` is larger:
the coefficient needs a value from AW or from OTTAR's calibrations before this is trusted.

## 2e. What OTTAR gives for the response times (an agent's reading, 2026-11-26)

The full report, with source locations, scripts and outputs, is in `docs/analysis-ottar-reading/` (`FINAL.md`). It is
an agent's reading of the EGUsphere preprint (https://doi.org/10.5194/egusphere-2026-1018), the Overleaf manuscript
and the OTTAR code (v0.7.0), not reviewed by AW. In brief, and in OTTAR's symbols:

- **No response time is written down** in the preprint or in any draft on disk; the early outline has one sentence on
  "an exponential decay towards a new steady state". The times below are the agent's linearizations, checked against
  OTTAR's own numerics.
- **Widening** is linear in the excess bank stress, the slower of a cohesive law (`k_d`) and a noncohesive law
  (`k_E`). Linearized about the threshold width it is an exponential relaxation, `db/dt = (b_thr - b) / T_w`, with
  `T_w = b h_bank / (2 m k h tau_c)` (`m = -dln(h)/dln(b)`, 3/5 for a wide channel). It does not depend on the
  sediment supply.
- **Narrowing** is a transport-set rate, not a relaxation: the sum of a suspended-load term (lateral eddy diffusion to
  the banks, `f_stickiness`) and a bed-load term proportional to the difference in bed-material discharge per unit
  width between mid-channel and the bank, over the bank height. For bed load,
  `T_n = b / |db/dt| = 4 (1 - lambda_p) b h_bank / (k_n dq_s)`: the form of Sect. 2d, with bank height for `H`, the
  flux *difference* for `q_s`, and a coefficient `0.385 k_n(OTTAR) dq_s / q_s`. The rate does not scale with
  `b - b_eq`, so the approach from above is at a nearly constant rate; and bed-load narrowing stops exactly when the
  bed falls below the threshold of motion (for gravel, a channel wider than 1.36 threshold widths), while the
  suspended term falls smoothly and never quite stops.
- **Equilibrium** in OTTAR is a flux balance of widening against narrowing, with the bank stress slightly above its
  threshold (1.05 to 1.06 in two cases), not Parker's threshold channel itself.
- **Coefficients.** `k_n` is constrained by data only for the Green River (0.121, medium sand); gravel values are
  3e-4 to 5e-3 and weakly constrained or schematic.
- **Widening is not always fast.** With the calibrated values and gauged hydrographs: about a year for a gravel-bed
  river with low noncohesive banks (Diamond Fork), but decades for the Green River and a century or more for the
  Cannon and Minnesota Rivers, where widening starts at a cohesive threshold reached only in floods. At steady
  discharge, narrowing takes 5 to 60 times as long as widening.
- **The code and the manuscript disagree** (the first three seen at source in the session): the grain flight time in
  the noncohesive widening law (`ottar.py` L433-435 computes `sqrt(D g / R)`; the manuscript has
  `sqrt(D / (R g))`); a factor `1 / (1 - porosity)` in the code's widening rate that the manuscript lacks; the
  porosity itself (0.35 in the code, "approximately 0.65" in the manuscript's notation list); and the channel flow
  relation. By the agent's computation the code's noncohesive widening rate is 0.157 of the manuscript's at equal
  `k_E`, and the calibrated `k_E` belong to the code's form.

## 3. A reading of them, in two stages

### Stage 2a: the hydraulics on a channel with a floodplain (standard; buildable now)

Each cell has a **thalweg elevation** (continuous along the river, the profile the water flows over), a **channel**
of width `b` and bank height `H`, and a **floodplain** of width `B - b` at the elevation of the bank tops. The step
backwater runs on this compound section by the divided-channel method, which is standard practice: the channel and
the floodplain share one water surface, each carries flow in proportion to its conveyance, and the friction slope is
`(Q / (K_channel + K_floodplain))**2`.

What it gives, with no new morphodynamics:

- **Is it ponding?** Water above the bank tops is overbank flow, and deep water over the floodplain is a lake. This
  is the geometric test that the self-formed rule lacked.
- **The partition.** The channel's share of the discharge is what moves bed material, at the channel's own hydraulic
  radius. The floodplain's share moves none.
- **The inherited width.** `b` and `H` are fields of the cell, not re-derived from the instantaneous depth, so the
  section below the discharge floor is well defined, and the hydraulic radius can be used under backwater.

Floodplain conveyance grows from zero as the 5/3 power of the depth over the floodplain, so the section relation and
its first derivative are continuous at bankfull, which suits the Newton solve.

In this stage `b` and `H` are given (set at the start from the self-formed channel at the initial state, and held).

### Stage 2b: how the channel and the floodplain change (new physics; AW's decisions; heavy)

The lightest rules that follow AW's account, each with its limiting case:

1. **Bed material is conserved; fine sediment is not accounted.** The fines are in semi-infinite supply, so the
   floodplain's elevation follows a rule and not a balance. The cost is stated plainly: total sediment is not
   conserved by design; bed material is.
2. **The floodplain builds when it is overtopped**, towards the water surface of the formative flow. Limiting case:
   at once, so the floodplain *is* the bankfull water surface. (Under GRLP's assumption that the channel-forming flow
   is bankfull, that is what `z` already means.)
3. **The channel follows its self-formed width for the flow it carries**, narrowing as its banks build. Limiting
   case: at once.
4. **A channel narrower than twice its depth is not viable** (the floor of the hydraulic-radius correction): it
   fills, and the section becomes valley-wide standing water.
5. **How much of the valley fill is bed material.** Today all of it is (`B` in the Exner balance). If the floodplain
   is built of fines, the bed material fills less, and the bed responds faster by the same factor. GRLP's
   `valley-realism` branch already carries this as a channel-deposit fraction `f_ch` (storage and transport act over
   `f_ch * B`; `f_ch = 1` reproduces the standard run) together with a lateral migration rate; FluvTree should take
   its form from there rather than invent one. **This is the most consequential choice of the five**: it sets the
   time scales of every response.

AW's backwater story then follows from rules 2 to 4: the floodplain builds up to the raised water surface, the
channel deepens and narrows to stay bankfull, it reaches the viability limit, and it fills.

## 4. What it would cost

- Stage 2a: a compound-section relation in `fluvtree.hydraulics` (conveyances, their derivatives), two new segment
  fields (`b` as a state field, and the bank height or the thalweg), the choice of which elevation the Exner balance
  moves, and the hydraulic radius under backwater. Moderate. Tests: uniform flow in the channel alone; a textbook
  compound-channel conveyance; the flow split; continuity at bankfull.
- Stage 2b: one or two new state variables that evolve, up to three rates (floodplain building, width adjustment,
  lateral reworking) or their instantaneous limits, the fraction `f_ch`, and the documentation of what is and is not
  conserved. Heavy, and each rule is a modeling decision.
- Both change what `z` means in the output, and so touch every reader of it (plots, the research runs).

## 5. Questions for AW before stage 2a (answered 2026-11-26: "I agree with you here")

1. Which elevation does the Exner balance move, and over what width: the thalweg over `b`, the valley floor over
   `B`, or a stated share (the `f_ch` form)? Stage 2a can keep today's balance (valley floor over `B`) and place the
   thalweg one bank height below it.
2. Is holding `b` and `H` fixed in time acceptable for stage 2a, as a first look at ponding and partition?
3. Roughness of the floodplain against that of the channel (one value, or a floodplain value).

Taken as agreed: (1) today's balance is kept, the valley floor over `B`, with the thalweg one bank height below it;
(2) `b` and `H` are held fixed in time; (3) the floodplain has the channel's flow resistance unless a Manning's `n`
is given for it (my default; AW to confirm).

## 6. Stage 2a as built

`fluvtree.hydraulics.CompoundChannelFlow`, or `backwater=True, floodplain=True` on `GravelBed` and `SandBed`
(`floodplain_manning_n` optional).

- **Section.** A rectangular channel (`b`, bank height `H`) and a flat floodplain of width `B - b` at the bank tops.
  Divided-channel method: conveyance `K = K_r A R**(2/3)` for each part, with the closure's own resistance
  coefficient; friction slope `(Q / (K_channel + K_floodplain))**2`; the velocity head with the coefficient `alpha` of
  the two parts. With the hydraulic radius, the channel's wetted perimeter is `b + 2 h` in bank and `b + 2 H` over
  bank, and the floodplain's is `B - b + 2 y`. A cell whose channel fills its valley has no floodplain.
- **Elevations.** `z`, which the sediment balance moves over `B`, is the valley floor; the water flows over the
  thalweg, `z - H`. Fields written: `thalweg`, `bank_height`, `h` (channel depth), `water_surface`, `b`, `overbank`,
  `Q_channel`.
- **Channel given.** `b` and `H` are set when the hydraulics is bound: the self-formed channel of the initial bed
  (limited to the valley, or engineered) and its normal depth, so the initial flow is bankfull; the optional field
  `bank_height` overrides `H`.
- **Sediment.** Only the channel moves bed material, at its own width, hydraulic radius and the section's friction
  slope (the closure's rate per unit width).
- **The hydraulic radius under backwater** is available with this section, since the channel's width is given.

Measured (sand river, Q = 12,000 m3/s, valley slope 1.5e-4, valley 20 km wide; channel 2,429.7 m wide, banks
4.895 m high):

| water over the floodplain at base level | channel's share of the water | bed material passing the outlet |
|---|---|---|
| 0.5 bank heights | 49.8 % | 0.4074 % of the supply |
| 1 bank height | 31.6 % | 0.0083 % |
| 2 bank heights | 21.7 % | 0.0001 % |
| 5 bank heights | 15.8 % | 0.0000 % |

The single self-formed channel of `GraduallyVariedFlow`, given the same water-surface elevations above its `z`,
passes 163.4 %, 100.0 %, 56.8 % and 26.4 % (there the first two are at or below its normal depth, since it reads `z`
as the bed). With a normal outlet the flow is bankfull everywhere to rounding, the friction slope is the valley
slope, and the channel carries the supply. A raised water level: 4 Newton iterations per 5-yr step, single steps, no
warnings, with or without the hydraulic radius.

Checks (`tests/test_compound_backwater.py`): bankfull uniform flow; the overbank section against a divided-channel
calculation by hand; a rougher floodplain; smoothness at bankfull (continuous slope; a step of under half a percent
in the derivative with the hydraulic radius, where the channel's wetted perimeter stops growing); a lake;
conservation; the process option. Shown to fail when the floodplain carries no flow (4 tests), when the water flows
over the valley floor instead of the thalweg (4), and when bed material is moved across the whole valley width (3).

Seen, and left as it is: the `overbank` flag is true wherever the water is above the bank tops by any amount, so
the exponentially small tail of a backwater curve flags reaches that are bankfull for every practical purpose (194
of 201 nodes in one case).

Not in this stage: any change of `b` or `H` in time (stage 2b). A reach that aggrades keeps its bank height, so its
thalweg rises with the valley floor.
