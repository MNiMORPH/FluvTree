# DESIGN: a channel that evolves inside its valley (thalweg, floodplain, and their exchange)

Status: **design for review, 2026-11-26; not built.** This note gathers the design reached in discussion with AW
into one statement, lists the holes found in it and how each is filled or left open, and gives the plan. The
discussion itself, in order, with AW's words, is in `DESIGN-thalweg-and-floodplain.md` and
`DESIGN-channel-width-dynamics.md`; this note supersedes them as the plan of record.

## 1. Principle

GRLP's conception (AW): a channel of self-formed width, narrower than its valley, always at bankfull for a fraction
of the time; bed material only; and lateral migration fast enough that the whole valley floor is reworked, so that
one representative elevation stands for the cross-section. Fine sediment carries no volume.

Any extension must return to this where its assumptions hold. The extension here keeps every assumption except one:
it does not assume that lateral migration is fast. It gives the channel a rate at which it reworks its surroundings,
set by the bed material it moves. Where that rate is high the model is GRLP; where the channel moves nothing, as in
a backwater, it stops being GRLP, and no switch is thrown.

## 2. Two cases in the code

1. **Equilibrium width, no backwater** (exists; unchanged). The channel has its self-formed width at every
   instant, limited by the valley walls (`valley_confined`); `valley_confined=False` is GRLP and SRLP exactly.
2. **Evolving channel, with or without backwater** (this design). Whether there is a backwater is a property of
   the downstream boundary (a water level, or normal depth), not a separate code path.

Case 1 is the limit of case 2 for fast exchange and fast width adjustment, which gives the test that ties them.

## 3. State and geometry (case 2)

Per cell: the **thalweg** $z_t$, the **floodplain** elevation $z_f$, and the **channel width** $b$. The bank height
is $H = z_f - z_t \ge 0$. The valley width $B$ is given. The thalweg is the profile that is continuous along the
river and that the water flows over. A cell whose channel fills its valley ($b = B$) has no floodplain.

## 4. Hydraulics (built: `CompoundChannelFlow`)

Step backwater on the channel and its floodplain together (divided-channel method; flat here, with relief $s$ by
default since 2026-12-08, Sect. 7), solved with the bed in one
Newton system. It gives, per cell, the flow depth $h$ in the channel, the friction slope $S_f$, and the channel's
share of the discharge. Water above the bank tops ($h > H$) is overbank flow. The hydraulic radius is available.

## 5. Sediment: two stores, two fluxes, one exchange

Bed material only. Each part of the section carries what the closure gives for its own depth and the friction slope:

$$Q_{s,c} = I\,b\,q_s(R_c, S_f), \qquad Q_{s,f} = I\,(B-b)\,q_s(R_f, S_f).$$

$Q_{s,f}$ is zero for gravel below its threshold, which on a floodplain is nearly always, and small for sand. All of
the sediment arrives along the channel. Each part has its own balance:

$$(1-\lambda_p)\,b\,\frac{\partial z_t}{\partial t} = -\frac{\partial Q_{s,c}}{\partial x} - X + \dots, \qquad
(1-\lambda_p)\,(B-b)\,\frac{\partial z_f}{\partial t} = -\frac{\partial Q_{s,f}}{\partial x} + X + \dots$$

(the dots are the terms from a changing width, Sect. 6). Their sum conserves bed material over the valley.

**The exchange** is the sediment that lateral migration moves from the channel to the floodplain. A channel that
migrates at the rate $\dot\zeta$ cuts into a floodplain standing $H$ above its bed and leaves a surface built to the
water surface of the formative flow, $h$ above its bed:

$$X = (1-\lambda_p)\,\dot\zeta\,(h - H), \qquad
\dot\zeta = \Xi\,\frac{Q_{s,c}}{(1-\lambda_p)\,b\,h} .$$

The second relation is Eq. 29 of Wickert et al. (2013): $\Xi$ is the ratio of channel mobility to sediment flux,
the fraction of the sediment in transport that exchanges with the banks.

- $\Xi$ of order one: the channel hands its gains and losses to the floodplain as fast as they arise. $H \to h$,
  so the channel is bankfull as a result; bed and floodplain move together over $B$. This is GRLP.
- $\Xi = 0$: a channel that lives inside its floodplain. It incises without the floodplain following, and when it
  aggrades it fills its own bed first ("channel first, then floodplain").
- In a backwater $Q_{s,c}$ falls, so $\dot\zeta$ and $X$ fall with it, whatever $\Xi$ is: the deposit stays in the
  channel and the channel fills.

No equilibrium depth appears. The target of the exchange is the water surface that the hydraulics give.

## 6. Channel width

After OTTAR (`DESIGN-channel-width-dynamics.md`, Sect. 1 and 2): widening where the stress on the banks exceeds
their threshold, narrowing by sediment delivered to the banks.

$$\frac{\mathrm db}{\mathrm dt} = W - N, \qquad
W = \frac{2\,U_w}{\tau_c}\,\frac{h \wedge H}{H}\,(\tau_\beta - \tau_c)^+, \qquad
N = \frac{k_n\,\big[q_s(\tau_b) - q_s(\tau_\beta)\big]}{4\,(1-\lambda_p)\,H},$$

with $\tau_\beta = \tau_b/(1+\varepsilon)$ the bank stress from the hydraulics, and $U_w$ the rate at which a bank
retreats under an excess stress equal to its threshold. Near the threshold width this is a relaxation with time
$T_w = b_\mathrm{thr} H / (2 m h U_w)$. In a backwater the stress is below both thresholds: $W = 0$ and, for gravel,
$N = 0$; the channel keeps its width.

**Sediment moved by a change of width.** Widening by $\mathrm db$ turns a strip of floodplain into channel and
releases $(1-\lambda_p) H\,\mathrm db$ of bed material to the channel; narrowing takes the same from it. In the
balances of Sect. 5 this is a term $+(1-\lambda_p) H\,\dot b$ on the channel's side, with nothing on the
floodplain's, since the floodplain keeps its elevation and changes its width.

## 7. Bounds, and a channel that forms anew

**Built since (AW, 2026-12-08), and the default: the relief floor.** The floodplain has relief $s$
(`floodplain_relief`, default 0.1 m): its ground is spread evenly from the bank top to $2s$ above it, so that
water leaves the channel only above the bank top, and $s$ is the vertical scale of the small-scale topography that softens
the forming of a channel. Every cell keeps a channel: $H \ge s$ and $b \ge 20\,s$, held inside the solve
(`relief_floor`, `docs/analysis-relief-floor/NOTES.md`). A channel that fills stops at the floor, and its
floodplain takes what would have filled it below; none is erased or formed. The bounds below are those of a
flat floodplain (`floodplain_relief=0`), the design as it was first written.

- **$H \ge 0$.** A channel that has filled to the level of its floodplain is no channel: the cell is one surface of
  width $B$, and its deposit spreads over it. The model cannot perch a channel above its floodplain; where nature
  would avulse, the deposit spreads sideways.
- **$b \le B$.**
- **A new channel begins at an aspect ratio of 2:1** (AW). Where a cell with no channel undergoes net erosion, the
  eroded volume is taken from a channel with $b = 2H$; its size is set by the volume eroded. It then widens under
  Sect. 6. This is the narrowest self-formed channel of the hydraulic-radius correction.

## 8. Parameters

| | meaning | source and values |
|---|---|---|
| $\Xi$ | fraction of the load exchanging with the banks (migration) | Wickert et al. (2013), Table 2 (read with its layout, 2026-11-27): braided unvegetated BV-1 1.02; the same vegetated, BV-2, 0.39; delta XES02 in five stages 0.11, 0.24, 0.25, 0.17, 0.11; delta DB03-2 (subcritical) 0.22; delta DB03-1 (supercritical) 0.06. Laboratory systems, noncohesive sediment. Lower for cohesive or vegetated banks; no field values. **Required input, no default** (AW, 2026-11-27); near 1 for a noncohesive braided river |
| $k_w$ (with $U_w = k_w\tau_c$) | **widening coefficient** (AW's name, 2026-11-27; see `NOTE-widening-coefficient.md`): bank retreat per unit excess bank stress, m/(Pa s) | OTTAR: $k_d \tau_c$ or $3.6 k_E \tau^*_c D / \Delta t_m$; fast (days) for noncohesive gravel, decades or more where widening starts at a cohesive threshold |
| $k_n$ | narrowing by bed load | **Optional (AW, 2026-11-27). When not given, $k_n = 8\,\Xi$**, so that one coefficient serves exchange, migration and narrowing (`NOTE-narrowing-and-exchange.md`, Sect. 3a). To set it apart, OTTAR: 0.121 for the Green River (sand), the one case constrained by data; 3e-4 to 5e-3 for gravel, weakly constrained |

First version: $\Xi$ and the widening coefficient as required inputs with no defaults.

**The widening coefficient in FluvTree's form.** One law for both kinds of bank,
$E = k_w\,(\tau_\beta - \tau_c)^+\,(h \wedge H)/H$, with the threshold $\tau_c$ already held by the closure
(the critical bank stress of the sand closure; $\tau^*_c (\rho_s - \rho) g D$ for gravel). OTTAR's cohesive
coefficient $k_d$ is $k_w$ itself; its noncohesive law maps onto the same form with
$k_w = 0.34\,k_E / \sqrt{\rho(\rho_s - \rho) g D}$ (manuscript form; the code's rate is 0.157 of it). It
sets the widening time, $T_w = b H / (2 m h\,k_w\tau_c)$, and it does **not** set the migration rate, which
is $\Xi$'s: $\dot\zeta = \Xi\,Q_s / ((1-\lambda_p) b h)$, times the intermittency.

Sizes for the two test rivers (computed 2026-11-27; continuous bankfull flow unless an intermittency is given):

| | gravel (b 103.7 m, H 0.588 m, $\tau_c$ 24.02 Pa) | sand (b 2,429.7 m, H 4.895 m, $\tau_c$ 6 Pa) |
|---|---|---|
| migration at $\Xi = 1$ | 6,735 m/yr | 2,352 m/yr |
| $\Xi$ for 1 and 10 m/yr at intermittency 0.05 | 2.97e-3 and 2.97e-2 | 8.50e-3 and 8.50e-2 |
| $k_w$ for a widening time of 1 yr and of 100 yr | 1.142e-7 and 1.142e-9 m/(Pa s) | 1.071e-5 and 1.071e-7 m/(Pa s) |
| noncohesive, $k_E = 1$ and $3.4\times10^{-3}$ | 4.880e-4 and 1.659e-6 m/(Pa s); $T_w$ 0.000234 and 0.0688 yr | – |

A check that ties the two: a bank that retreats at the migration rate needs an excess stress of
$\dot\zeta / k_w$; if that is far above $\tau_c$ (that is, $\dot\zeta \gg U_w$), the banks could not
erode as fast as $\Xi$ asks, and one of the two values is not right for the river.

## 9. What has been shown, and what has not

- The frozen channel does not recover GRLP after a change of supply (steady slope 1.522 against 2.297 times the
  initial for a doubling; 0.705 against 0.435 for a halving): the bank height must be free. Measured.
- With water standing over the floodplain the channel's share of the flow falls and almost no bed material passes
  (0.0001 % of the supply under two bank heights of water). Measured, with the channel frozen.
- **The full-exchange limit reproduces GRLP.** A throwaway prototype of Sect. 5 (explicit, normal flow, gravel,
  width at its threshold value, $\Xi = 1$; `analysis-two-store-prototype/`): after a doubling of supply the mean
  elevation stays within 0.18 m of the single-store (GRLP-form) run while the bed rises 205 to 393 m at the head
  over 60,000 yr, and the bank height equals the flow depth throughout ($H/h = 1.000$). Measured.
- **The width law of Sect. 6 runs in the solver** (2026-11-27; `analysis-stage1-width-state/`): the width is a fourth
  unknown per cell; it relaxes at $T_w$; it holds below both thresholds; bed material is conserved while it changes;
  and at $\Xi = 1$ with fast widening the valley floor is within 0.944 m of the base model's over 89.3 m of bed
  change. The order of building is now that of `PLAN-dynamic-width-build.md`, which replaces Sect. 11.
- Not shown: partial and zero exchange (the same prototype is unstable there, Sect. 10, hole 7); the width law of
  Sect. 6 in a run; a backwater with the exchange; a channel forming anew.

## 10. Holes, and what is done about each

**Filled.**

1. *Which discharge sets the threshold width?* None is needed. Widening is driven by the bank stress that the
   hydraulics give (Sect. 6), not by a comparison with a threshold width for a chosen discharge.
2. *Where does the sediment go when the width changes?* Into or out of the channel's store, $(1-\lambda_p) H \dot b$
   (Sect. 6). Without this term the scheme would not conserve bed material.
3. *The rate at which the bank height adjusts.* No coefficient of its own: it follows from the exchange (Sect. 5),
   at the rate of migration.
4. *The equilibrium depth in a backwater* (very large, and it pulled the floodplain up). Removed: the exchange aims
   at the water surface, not at an equilibrium depth.
5. *Planing down "instantaneously".* It is limited by the flux, through the balances.
6. *The downstream boundary.* The thalweg at base level is given, and a water level or normal depth; for the
   floodplain at base level, the bank height of the last cell is carried (proposed).

**Open.**

7. **Time stepping.** The explicit prototype fails for $\Xi < 1$: with weak exchange the channel is a narrow store
   and responds $B/b$ times faster, and a filling channel loses capacity as it fills, which speeds the filling.
   The implicit solve and its step control exist; the bound $H \ge 0$ makes the BDF2 overshoot
   (`ISSUE-bdf2-overshoot.md`) more exposed. Proposed: backward Euler for case 2 until that issue is settled.
8. **A channel on a filled surface that is still receiving sediment** (AW's answer, 2026-11-26; to be tested).
   With $H = 0$ the flow is valley-wide and shallow, and for gravel it is below the threshold of motion. The deposit
   is then spread uniformly over the cell (the valley-averaged form of a fan built from the channel mouth), there is
   no defined channel, and the surface steepens. For the two test rivers the slope at which such a sheet carries
   the load is 3.27 (gravel) and 2.45 (sand) times the channel's slope. AW: this steepening is real. "The slope will
   become steep enough that sediment will start to be able to move, and that will create a low point. Water will
   converge on that low point, and that will be an incipient new channel, such that we get a steep sheet flow
   surface, and then we have incision and lateral migration to a lower channelized surface. So it has to steepen to
   get to the threshold of initiation of motion, and then it can channelize." AW points to the alluvial-fan
   experiments of Paola and others at St. Anthony Falls Laboratory as analogs (being looked up).
   *In the model:* once the sheet moves sediment, the exchange of Sect. 5 is no longer zero; it takes sediment from
   a strip and builds the surface beside it, the strip deepens, and it draws more of the flow, since conveyance rises
   faster than depth. So the design may channelize by itself at the onset of motion, with the new channel beginning
   in its 2:1 form (Sect. 7), now for the onset of motion as well as for net erosion. Whether an incipient channel
   grows or refills has to be run. The steep sheet is then a phase at the delta front, not the state of the whole
   filled reach. The earlier candidate (a channel wherever a threshold channel is viable) is set aside.
   *What the experiments show* (an agent's reading, 2026-11-26; `analysis-fan-literature/REPORT.md`, with sources
   and what was read in full against abstract only; not checked again). Laboratory fans and fan deltas under steady
   supply do cycle between unchannelized sheet flow, which stores sediment and steepens the surface, and channelized
   flow, which incises and lowers it until backfilling from downstream ends it; this is reported from St. Anthony
   Falls (Kim et al., 2006; Wickert et al., 2013) and from other laboratories. Two qualifications to AW's wording.
   (1) The critical state is mostly described as the sheet's transport capacity reaching the supply, not the
   threshold of motion: the sheet already moves sediment but cannot carry the full load (Hamilton et al., 2013;
   van Dijk et al., 2009, from their abstracts); only Reitz and Jerolmack (2012) frame it as an entrainment slope.
   That is the slope computed above for the model (2.45 and 3.27 times the channel's). (2) A contrast of that size
   is matched only by local extremes on a 1-m delta (2.4 to 2.8, from the fits of Powell et al., 2012); slopes
   averaged over a fan fluctuate by 1 to 10 %, and less on longer systems (Kim et al., 2006: roughly as flow depth
   over reach length). So on a long reach the steep sheet is local. Parker et al. (1998) give sheet and channelized
   flow as two closures of one transport law, and note that far above the threshold the two slopes coincide: the
   contrast comes from transport near the threshold or from an exponent above 3/2, which is where the gravel and
   sand closures sit.
   *Kim and Jerolmack (2008), read in full 2026-11-27* (`analysis-fan-literature/KIM-JEROLMACK-2008.md`; the
   online appendix with the model's equations not read). Their one-dimensional model **imposes** the flow width as
   a sine wave in time; it does not predict channelization, and says so. What it adds here: (1) *where* a channel
   starts: at the slope maximum, the convex-to-concave inflection of the profile, where their mapped scour holes
   sit, and from there it migrates upstream as a knickpoint; (2) *how the channelized phase ends*: backfilling from
   a flow divergence downstream once the surface is regraded, **which this design has not addressed or run**; (3)
   the size of the swing: surface slopes of 0.0470 and 0.0497 in XES 05, a 6 % range, although the equilibrium
   sheet and channel slopes differ far more, because the cycle (8–12 h) is much shorter than the response time
   (about 390 h); (4) a test that nothing here is fitted to: period, slope range, wet fraction (0.2 to 0.75) and
   shoreline step (91 mm) of XES 05.

   *The trigger, settled with AW (2026-11-26).* Three conditions, nested. (a) A channel must be possible at all: if
   even a channel of the 2:1 form carrying the whole discharge could not move the sediment at the friction slope,
   none can exist; that is the lake, and it is a test with no parameter. (b) Something must start it: nothing moves
   on a flat surface below the sheet's threshold, and once the sheet moves sediment it is strongly unstable, because
   concentrating the flow raises the transport steeply (near the threshold, $\mathrm d\ln q_s/\mathrm d\ln q$ is 9.9
   at a Shields stress of 1.1 times critical and 90.9 at 1.01 times). (c) The channel must outgrow the deposition
   that fills it. AW: "As soon as channelization begins, it will rapidly expand and continue. Flow will funnel into
   the channel, and this channel will then grow, increasing sediment transport capacity and incising the surface."
   For the gravel test river the sheet over the 500-m valley reaches the threshold of motion at a slope of 0.01485;
   a 2:1 channel carrying all, a tenth, or a hundredth of the discharge reaches it at 0.00096, 0.00277 and 0.00803.
   The slope does not limit a channel; getting water into it does. "Capacity reaching supply", as the experimental
   papers put it, is the far bound at which a sheet would stop steepening with no channel at all.

9. **One coefficient or two.** The migration relation and OTTAR's bed-load narrowing have the same form, but their
   measured coefficients are far apart: $\Xi$ of 0.06 to 1 in the laboratory against $k_n$ of 3e-4 to 5e-3 for
   gravel in OTTAR's calibrations, which would make narrowing a thousand times slower than migration. They come
   from different systems (noncohesive laboratory sand; field rivers), and may not be the same process. Keep them
   separate until that is understood.
   *Revised 2026-11-27 with field values of $\Xi$:* `NOTE-narrowing-and-exchange.md` gives the relation
   $\Xi = (k_n/4c)\,(\Delta q_s/q_s)\,(h/H)$ as a hypothesis; one coefficient is tenable for single-thread sand,
   and field gravel rivers ask for $k_n$ of 0.14 to 0.5, far above OTTAR's calibrated gravel values.
   *Decided by AW, 2026-11-27:* combine them; $k_n$ stays as an optional input and defaults to a function of
   $\Xi$ when not given. The function proposed is $k_n = 8\,\Xi$.
10. **OTTAR's equilibrium is not Parker's.** With $N > 0$ the balance of Sect. 6 sits slightly narrower than the
    threshold channel (bank stress about 5 % above threshold in OTTAR's examples), so case 2 reaches GRLP only as
    $N\,T_w \to 0$. The size of the difference for realistic values has not been computed.
11. **Confluences.** Each store needs its own junction area; the channel fluxes of the tributaries enter the
    trunk's channel, and the floodplain fluxes its floodplain. Not written out.
12. **Fine sediment.** Excluded. A lake fills only from its upstream front, so the model understates how fast a
    backwater fills and regrades (`ENHANCEMENT-lakes-and-fine-sediment.md`).
13. **Which noncohesive widening rate** (OTTAR's code and manuscript differ by a factor of 0.157; note of
    2026-11-26 in the OTTAR paper folder).

## 11. Plan

1. **Core scheme, exchange only.** $z_t$ and $z_f$ as unknowns beside $h$ in the Newton system; the two fluxes;
   the exchange; $H \ge 0$; the width held at its threshold value. Backward Euler. Tests: conservation of bed
   material to rounding; the full-exchange limit against case 1 on a transient (the prototype's result, in the real
   solver); $\Xi = 0$ on aggradation (channel first, then floodplain) and on incision.
2. **Backwater with the exchange.** A raised water level: the channel fills from the head of the backwater, the
   floodplain receives nothing, the bank height neither grows nor does the thalweg go adverse.
3. **Width dynamics** (Sect. 6), with the sediment of a changing width. Tests: the fast limits recover step 1; a
   step change of discharge gives the widening time $T_w$.
4. **A channel that forms anew** (2:1), and hole 8, on a reach that regrades behind a backwater.
5. **Confluences**, then the research network.
6. Then the items already queued: the non-erodible bed; BDF2 at a bound.

Each step with its tests, each test shown to fail without the code it tests, and a report to AW at the end of each.
