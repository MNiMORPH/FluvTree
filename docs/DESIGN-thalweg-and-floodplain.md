# DESIGN (draft): a continuous thalweg, a floodplain beside it, and backwater on the two together

Status: **draft for discussion; nothing built** (2026-11-26). AW: this step "is quite significant and possibly quite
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

## 5. Questions for AW before stage 2a

1. Which elevation does the Exner balance move, and over what width: the thalweg over `b`, the valley floor over
   `B`, or a stated share (the `f_ch` form)? Stage 2a can keep today's balance (valley floor over `B`) and place the
   thalweg one bank height below it.
2. Is holding `b` and `H` fixed in time acceptable for stage 2a, as a first look at ponding and partition?
3. Roughness of the floodplain against that of the channel (one value, or a floodplain value).
