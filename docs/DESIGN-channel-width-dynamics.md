# DESIGN (draft): channel width that widens and narrows at its own rates, after OTTAR

> **The plan of record is `DESIGN-evolving-channel.md`.** This note is the record of the discussion that led to
> it, in order, and is kept for its reasoning, measurements and AW's own words.

Status: **draft, 2026-11-26; nothing built.** The mathematics that the evolving-channel case of FluvTree would use,
with OTTAR as its source. Companion to `DESIGN-thalweg-and-floodplain.md` (Sect. 2d and 2e) and to the reading of
OTTAR in `analysis-ottar-reading/FINAL.md`.

Each expression is marked with where it comes from:

- **[OTTAR]** as written in the OTTAR manuscript (Wickert et al., "Alluvial river-channel width: transient
  adjustment and dynamic equilibrium", EGUsphere preprint, https://doi.org/10.5194/egusphere-2026-1018; line numbers
  are those of `transient_width.tex`);
- **[linearized]** derived here from the OTTAR expression, with the step shown;
- **[FluvTree]** a choice made for FluvTree, which OTTAR does not supply.

Symbols: $b$ channel width; $h$ flow depth; $H$ bank height (OTTAR's $h_\beta$); $S$ slope (the friction slope in
FluvTree); $\tau_b = \rho g h S$ bed stress; $\tau_\beta = \tau_b/(1+\varepsilon)$ bank stress; $\tau_c$ the
threshold stress of the banks; $\lambda_p$ porosity; $I$ intermittency; $\Delta t$ the time step.

## 1. OTTAR's laws

**Width changes by widening and narrowing together** [OTTAR, Eq. 2–4]:

$$\dot b = \dot b_w + \dot b_n, \qquad \dot b_w = 2\,\dot\varepsilon_y \ge 0, \qquad \dot b_n = -2\,\dot\delta_y \le 0 .$$

**Widening** is linear in the excess bank stress, and is the slower of a cohesive and a noncohesive law [OTTAR,
L599–608 and L669–680]. For flow within the banks ($h < H$):

$$\dot\varepsilon_{y,c} = k_d\,\frac{h}{H}\,(\tau_\beta - \tau_{c,c}), \qquad
\dot\varepsilon_{y,n} = 3.6\,k_E\,\frac{h}{H}\,(\tau^*_\beta - \tau^*_c)\,\frac{D}{\Delta t_m},$$

and zero at or below the threshold; for $h \ge H$ the factor $h/H$ is dropped.

**Narrowing by bed load** is the difference between the bed-material discharge per unit width in mid-channel and
at the bank, delivered to the bank and built up over the bank height [OTTAR, L1143]:

$$\dot\delta_{b,y} = \frac{k_n}{1-\lambda_p}\,\frac{1}{H}\,\big[q_{y}(\tau^*_b) - q_{y}(\tau^*_\beta)\big],
\qquad q_y = \tfrac18\,q_s ,$$

where $q_s$ is the downstream bed-material discharge per unit width and the eighth is one quarter (lateral against
downstream grain velocity) times one half (the grains moving bankward) [OTTAR, L1126]. It is zero when the bed is
below the threshold of motion.

**Narrowing by suspended load** is lateral eddy diffusion of sediment to the banks [OTTAR, L914–1036]:

$$\dot\delta_{s,y} = \frac{f_\varsigma}{1-\lambda_p}\,\frac{h \wedge H}{H}\,K_{E,y}\,\frac{\Delta c}{\Delta y},
\qquad K_{E,y} = 0.13\,u_* h, \qquad c \propto u_*^{3.5} .$$

It has no threshold: it falls smoothly with the shear velocity.

**Equilibrium** in OTTAR is the balance $\dot b_w = -\dot b_n$, which holds the bank stress a little above its
threshold.

## 2. Reduced forms

**Widening as a relaxation** [linearized]. At a fixed discharge the depth falls as the channel widens,
$h \propto b^{-m}$ ($m = 3/5$ for a wide channel with Manning resistance). Let $b_\mathrm{thr}$ be the threshold
width, at which $\tau_\beta = \tau_c$. Near it,

$$\tau_\beta - \tau_c \;\approx\; \frac{\mathrm d\tau_\beta}{\mathrm db}\,(b - b_\mathrm{thr})
\;=\; \frac{m\,\tau_c}{b_\mathrm{thr}}\,(b_\mathrm{thr} - b),$$

so that, for $b < b_\mathrm{thr}$,

$$\boxed{\;\dot b_w = \frac{b_\mathrm{thr} - b}{T_w}, \qquad
T_w = \frac{b_\mathrm{thr}\,H}{2\,m\,h\,U_w}\;}
\qquad
U_w = \begin{cases} k_d\,\tau_{c,c} & \text{cohesive banks}\\[2pt]
3.6\,k_E\,\tau^*_c\,D/\Delta t_m & \text{noncohesive banks,}\end{cases}$$

and $\dot b_w = 0$ for $b \ge b_\mathrm{thr}$. $U_w$ is a velocity: the rate at which a bank retreats under an
excess stress equal to its own threshold. The widening time depends on the bank height and on the banks' strength
and erodibility, and not on the sediment supply.

**Narrowing as a rate** [OTTAR, rearranged]. With two banks and the factor of one eighth,

$$\boxed{\;\dot b_n = -N, \qquad
N = N_b + N_s, \qquad
N_b = \frac{k_n\,\big[q_s(\tau_b) - q_s(\tau_\beta)\big]}{4\,(1-\lambda_p)\,H}\;}$$

and $N_s = 2\,\dot\delta_{s,y}$ from the suspended-load law above. $N$ does not depend on how far the channel is from
equilibrium. $N_b$ vanishes when the bed falls below the threshold of motion; $N_s$ does not.

**The two together** [linearized]:

$$\dot b = \frac{(b_\mathrm{thr} - b)^+}{T_w} - N .$$

- For $b < b_\mathrm{thr}$ this is a relaxation, with time $T_w$, towards
  $b_\mathrm{eq} = b_\mathrm{thr} - N\,T_w$: OTTAR's equilibrium, where widening balances narrowing, slightly narrower
  than the threshold channel.
- For $b > b_\mathrm{thr}$ the channel narrows at the rate $N$, reaches $b_\mathrm{thr}$ in the finite time
  $(b - b_\mathrm{thr})/N$, and then relaxes to $b_\mathrm{eq}$.
- A narrowing time, for comparison with the step: $T_n = b / N$. For bed load alone,
  $T_n = 4\,(1-\lambda_p)\,b\,H / (k_n\,\Delta q_s)$.

## 3. Their use in FluvTree

**Where.** In the evolving-channel case only (`DESIGN-thalweg-and-floodplain.md`), in every cell, inside the
channel-and-floodplain hydraulics. The equilibrium case (no backwater; GRLP and SRLP) is unchanged: there the width
is $b_\mathrm{thr}$ at every instant.

**The threshold width** [FluvTree]: $b_\mathrm{thr} = $ the closure's self-formed width for the cell's discharge
and *friction* slope, `closure.channel_width(Q, S_f)`. In a backwater the friction slope falls, so $b_\mathrm{thr}$
falls: the channel becomes wider than its threshold width, widening stops, and the cell is on the narrowing branch.

**The fluxes** [FluvTree]: $q_s$ is the closure's own transport rate per unit width, at the bed stress and at the
bank stress $\tau_b / (1+\varepsilon)$. OTTAR uses the bed-load relation of Lajeunesse et al. (2010) here; FluvTree
would use the closure's law (Wong and Parker for gravel, Engelund and Hansen for sand), so that the narrowing and
the long-profile transport rest on one law. A value of $k_n$ calibrated in OTTAR does not carry over unchanged.

**One formative discharge** [OTTAR's code, and FluvTree]: the rates act for the fraction $I$ of the time, so
$T_w \to T_w / I$ and $N \to I\,N$.

**The update over a time step** [FluvTree]. With $r = I\,\Delta t / T_w$, and all quantities at the new time level
(the width enters the Newton solve as a function of the cell's own depth):

$$b^{n+1} = \begin{cases}
\dfrac{b^n + r\,b_\mathrm{eq}}{1 + r} & b^n \le b_\mathrm{thr}\\[10pt]
\max\!\big(b^n - I\,N\,\Delta t,\; b_\mathrm{thr}\big) & b^n > b_\mathrm{thr} .
\end{cases}$$

**Limits.**

- $\Delta t \gg T_w$ and $N\,T_w \ll b_\mathrm{thr}$: $b \to b_\mathrm{thr}$. This is the threshold channel of
  Parker (1978) and of GRLP, recovered by the same formula with nothing switched.
- Backwater: $b > b_\mathrm{thr}$, the bed is below the threshold of motion, $N_b = 0$. The channel keeps its
  width, and its bed fills. With suspended load included, $N_s$ narrows it slowly.
- A channel too small for its flow ($b < b_\mathrm{thr}$): it widens over $T_w$, which is short for noncohesive
  gravel banks and can be decades for cohesive banks.

**The departure from bankfull** [FluvTree]: a cell on the widening branch is short of its equilibrium width by the
fraction $1/(1+r)$ of the gap, which can be reported for each cell.

**Bank height and thalweg** [FluvTree; OTTAR holds the bed fixed and has no rule]. The thalweg moves by
conservation of bed material on the whole cross-section, and the bank height is the valley floor less the thalweg
(`DESIGN-thalweg-and-floodplain.md`).

**The bank height must be free to change, or GRLP is not recovered** (AW's point, 2026-11-26, checked the same day).
In GRLP the hydraulic geometry evolves through the width and, implicitly, through the depth, `h = C / S`. A channel
whose bed is tied rigidly to its floodplain (a fixed bank height) cannot follow that depth. Measured with the frozen
channel of `CompoundChannelFlow` on the sand test river (Q = 12,000 m3/s, initial slope 1.5e-4, channel 2,429.7 m
wide and 4.895 m deep), run to steady state after a change of supply:

| supply | GRLP/SRLP steady slope | self-formed solver | frozen channel | self-formed channel at the GRLP slope |
|---|---|---|---|---|
| x 2 | 3.4461e-04 (2.297 S0) | 3.4461e-04 | 2.2831e-04 (1.522 S0) | 6,411.9 m wide, 2.131 m deep |
| x 0.5 | 6.5291e-05 (0.435 S0) | 6.5291e-05 | 1.0571e-04 (0.705 S0) | 920.7 m wide, 11.247 m deep |

The frozen channel carries its supply at the wrong slope, in bank at 0.882 of its bank height in the first case and
over bank at 1.066 in the second. So in the limit of fast adjustment both the width and the bank height must reach
their self-formed values. The thalweg then moves relative to the valley floor, by meters in these cases, and it does
so at little cost in sediment, because the channel's cross-section `b H` changes only as `S**(1/6)`: a channel that
deepens also narrows. What remains to be chosen is the rate at which the bank height follows, which OTTAR does not
give.

## 3a. Bank height during incision (AW's rule, 2026-11-26)

**The postulate.** The river is able to move across and visit its entire floodplain at a rate that is fast compared
with its rate of aggradation and incision. The channel cannot scrape sediment off the top of its floodplain, but by
moving laterally across it quickly it carries the floodplain down with it. This is how terraces are kept out of the
model for now: an abandoned surface does not survive.

**Below bankfull there is no overbank deposition.** When the flow in the channel is below the bank height, there can
be only erosion and deposition in the channel.

**An incising channel whose equilibrium depth is decreasing** (it must become shallower): it incises, and its lateral
motion erodes the floodplain and reduces its relief above the channel, near instantaneously.

**An incising channel whose equilibrium depth is increasing** (it must become deeper): nothing happens on the
floodplain. The channel incises alone until its depth has reached equilibrium, and from then on the floodplain
follows. In the meantime the flow is deeper than the channel, so some of it is over bank. AW considered letting that
overbank area fill freely with untracked fine sediment, and set it aside in favor of the choice that preserves the
mass balance: no sediment fills the overbank area, there are no dynamics there, and the river incises through,
gradually faster as it becomes deeper.

**In one line** [a restatement for FluvTree]: during incision the floodplain is planed down to one equilibrium depth
above the thalweg, and is never raised,

$$z_f \;\leftarrow\; \min\!\big(z_f,\; z_t + h_\mathrm{eq}\big), \qquad H = z_f - z_t \le h_\mathrm{eq},$$

with $h_\mathrm{eq}$ the self-formed depth at the friction slope.

**What follows from it.**

- The bank height needs no rate coefficient: it can decrease at once (the floodplain is planed down), and it can
  increase only by real incision of the thalweg.
- The width of the store changes with the state. While the channel is shallower than its equilibrium depth, only
  the channel exchanges sediment, over its width $b$; once it has reached that depth, the whole valley floor does,
  over $B$. The partition between channel and floodplain is then set by the geometry, with no partition coefficient.
- A channel that is deepening therefore incises faster than GRLP would have it, by up to $B / b$, until its depth
  is in equilibrium. The steady state is GRLP's. The transient differs while the bank height lags, by a volume of
  order $(B - b)\,\Delta h_\mathrm{eq}$: the bank-height volume of `NOTE-grlp-geometry-response.md`, which matters
  for features shorter than the backwater length and little beyond it.
- The acceleration that AW describes is already in the channel-and-floodplain hydraulics: as the channel deepens,
  less of the flow is over bank, so the channel carries more of it.

## 3b. Bank height during aggradation (AW's rule, 2026-11-26), and the four cases together

**Aggradation, as AW gives it.** The channel first fills in its bed as needed to attain its equilibrium hydraulic
geometry. Once that is done, it deposits new gravel or sand uniformly across the floodplain, on the assumption that
its lateral motion is much faster than its rate of aggradation: the floodplain rises as the channel sweeps across
it, and the whole system moves upwards together. Overbank deposition, and deposition of fine material, are not
considered. This is the simple end member of the fuller scheme with overbank deposition.

**The four cases** [a restatement for FluvTree]. Let $H$ be the bank height and $h_\mathrm{eq}$ the self-formed
depth at the friction slope. A cell's net gain or loss of bed material goes to the surface that moves the bank
height towards equilibrium:

| | channel too deep, $H > h_\mathrm{eq}$ | channel too shallow, $H < h_\mathrm{eq}$ | at equilibrium |
|---|---|---|---|
| net deposition | the channel bed fills (AW, aggradation) | the floodplain rises (not stated by AW; the symmetric case) | bed and floodplain rise together |
| net erosion | the floodplain is planed down (AW, incision) | the channel bed incises alone (AW, incision) | bed and floodplain fall together |

In each off-equilibrium case one surface moves and the other waits, until $H = h_\mathrm{eq}$; then the whole
cross-section moves, over the valley width, as in GRLP.

**Two points for AW.**

1. *Deposition while the channel is too shallow* is not in AW's account. The symmetric rule sends it to the
   floodplain, which needs bed material to reach the floodplain by the channel's lateral motion, not by overbank
   flow. The flow is over bank in this case, so it is also where overbank deposition of fines would act if it were
   included.
2. *"Near instantaneously"* for the planing-down of the floodplain cannot be literal if bed material is conserved:
   sediment planed off the floodplain has to leave the cell as load. In the table it is therefore the cell's net
   erosion that is taken from the floodplain while the channel is too deep, so the floodplain comes down as fast as
   the river exports it. Putting it all on the channel bed instead would raise the thalweg by $(B - b)/b$ times the
   lowering of the floodplain.

**Storage widths.** The surface that moves sets the width over which a volume of sediment is spread: $b$ when the
channel bed moves alone, $B - b$ when the floodplain moves alone, $B$ at equilibrium. A channel filling or cutting
its own bed therefore changes elevation fastest.

**Agreed by AW (2026-11-26).** The floodplain is planed down at the rate given by the volumetric sediment flux: its
divergence over the area of the surface that moves. Deposition while the channel is too shallow goes to the
floodplain.

## 3c. Entering a backwater: where the four cases fail, and what repairs them

**AW's reading, which is correct.** In a backwater the stress and the capacity go towards zero. Widening stops. The
self-formed depth at the friction slope, $h_\mathrm{eq} = C / S_f$, becomes very large, so the channel is "too
shallow" and the table sends every deposit to the floodplain. The model would then hold an ineffective channel under
deep water while its floodplain builds up as fast as sediment arrives, in order to make a channel deep enough to carry
the flow in the backwater. That is unrealistic: a channel in a backwater fills in. It is also the narrow, deep channel
again, reached by another route.

**Why.** The four cases rest on the postulate that the river visits its whole floodplain quickly compared with its
rate of aggradation or incision. A river that is moving no bed material is not migrating, so in a backwater the
postulate fails, and the equilibrium depth stops being something the channel is moving towards. This is the same
point as for the width (Sect. 2): the equilibrium geometry is an attractor only where the channel does work.

**The repair is already in GRLP** (`valley-realism` branch, `grlp.py`, `_partition_by_aggradation`, after Wickert et
al., 2013, closed with a crossing time). The width that receives channel deposit is

$$B_c = b + (B - b)\left[1 - \exp\!\left(-\frac{\dot\zeta\,h}{(B - b)\,\dot\eta}\right)\right],$$

with $\dot\zeta$ the lateral migration rate and $\dot\eta$ the rate of aggradation: the ratio in the exponent is the
postulate made quantitative, lateral reworking against vertical change. GRLP can drive $\dot\zeta$ from the sediment
discharge (`set_lateral_migration_coefficient`).

- Migration fast against aggradation: $B_c \to B$. The whole valley floor takes part, and the four cases hold as
  written.
- Migration stopped, as in a backwater: $B_c \to b$. Bed material stays in the channel, whatever the equilibrium
  depth would ask for. The channel fills.

So the floodplain's share in the table is to be weighted by the reworked fraction $(B_c - b)/(B - b)$, which falls
smoothly from 1 to 0 into a backwater.

**The channel in a backwater, with this repair.** Widening has stopped; narrowing by bed load has stopped; the
deposit goes to the channel bed; the bank height falls towards zero. The channel is not moving towards a shape that
would contain the bankfull flow, and in the end it is not there: the flow is valley-wide over a filled reach. This
is AW's expectation.

**Migration as a property of width adjustment (AW, 2026-11-26).** Channel migration is width adjustment in which
the channel does not change its width in place but sweeps across its floodplain: one bank retreats while the other
builds. A channel at OTTAR's equilibrium is doing exactly this in balance, widening at the rate $N$ and narrowing at
the rate $N$. So the migration rate need not be a separate input: it is of the order of that turnover,
$\dot\zeta \sim N$, and it goes to zero with the transport that feeds the narrowing, and with the excess bank stress
that drives the widening.

The two relations have the same form. From Sect. 2, $N_b = k_n\,\Delta q_s / [4\,(1-\lambda_p)\,H]$. GRLP's relation
is $\dot\zeta = \Xi\,Q_s / [(1-\lambda_p)\,h\,\ell]$, with $\ell$ a reference length (a unit length in the code, the
mean channel width in the relation it cites). With $\ell = b$ it is $\dot\zeta = \Xi\,q_s / [(1-\lambda_p)\,h]$, and

$$\frac{\dot\zeta}{N_b} = \frac{4\,\Xi}{k_n}\,\frac{q_s}{\Delta q_s}\,\frac{H}{h} :$$

a constant times two ratios that are near one for a gravel channel at bankfull. One coefficient could then serve
for both (algebra only; not yet checked against either code's numbers).

**The coefficient $\Xi$ is that of Wickert et al. (2013)** ("River channel lateral mobility: metrics, time scales,
and controls", read 2026-11-26 from the PDF in `~/Dropbox/references/`). Their Eq. 29:

$$P_\mathrm{mig} = \Xi\,\frac{1}{1-\lambda_p}\,q_s = \Xi\,\frac{1}{1-\lambda_p}\,\frac{Q_s}{\bar b\,\bar h},$$

the lateral migration rate as a dimensionless constant times the downstream sediment flux, with $\bar b$ the mean
width of the channel system and $\bar h$ the mean flow depth. The paper describes $\Xi$ as the "ratio of channel
mobility to sediment flux", lowered by bank stabilization (vegetation, consolidated banks) and raised by channel
curvature. GRLP's `valley-realism` code uses the same relation with $\bar b$ replaced by a reference length
(1 m by default), which changes the size of $\Xi$ by the channel width; the forms in this note use the paper's.

Values, from the paper's Table 2 as extracted from the PDF (the column was identified by the text's statements that
$\Xi$ is unity in experiment BV-1 and falls by a factor of 2.6 with vegetation; to be confirmed against the printed
table): 0.06 to 1.02 over nine experiments, with 1.02 for the unvegetated braided experiment and 0.39 for its
vegetated counterpart, and the experimental deltas at the low end. These are laboratory systems in noncohesive
sand. So $\Xi$ of order 0.1 to 1 is measured, not merely a numerical device; values for field rivers with cohesive
or vegetated banks would be expected to be lower, and the paper gives none.

With $\Xi = 1$ and continuous bankfull flow the two test rivers migrate at 6,735 and 2,352 m/yr and hand a deposit
to the floodplain in 0.012 and 0.908 yr (computed 2026-11-26); both scale as $1/\Xi$, and the times lengthen by the
inverse of the intermittency.

**The two end members, in AW's words (2026-11-26).** The coefficient says whether all of the sediment moving
through the river exchanges with the banks, or none of it, or some fraction.

- *All of it* ($\Xi$ of order one): the GRLP limit, in which the floodplain and the channel are tightly coupled.
- *None of it* ($\Xi = 0$): a channel that lives inside its floodplain. It can incise without limit, leaving the
  floodplain behind. If it aggrades, it fills its own bed until it is level with the floodplain; the bank height
  cannot go below zero, so from then on the deposit spreads over the whole surface, through the floodplain's own
  sediment discharge. This is AW's "channel first, then floodplain" (Sect. 3d): the no-exchange end member, with
  the constraint $H \ge 0$. If incision returns, the channel may form again.

**A channel that forms anew starts at an aspect ratio of 2:1** (AW, 2026-11-26): "Upon initial incision, let's
have a channel's aspect ratio be 2:1. This should maximize bank drag and its ability to erode and widen into a new
steady form." Reading for FluvTree: where a cell with no channel ($H = 0$) undergoes net erosion, the eroded volume
is taken from a channel with $b = 2H$, so the first increment of erosion sets the channel's size
($b H = 2H^2$ per unit length) and no seed dimension has to be chosen. The widening law (Sect. 2) then carries it
towards its threshold width. $b = 2h$ is the rectangular section with the largest hydraulic radius for its area,
half of whose wetted perimeter is bank, and it is the narrowest self-formed channel that the hydraulic-radius
correction allows (`ENHANCEMENT-hydraulic-radius.md`): the new channel begins at the floor of the theory and widens
from there.

**Not settled:** whether, in a run, a channel re-forms on a reach that has filled, once the deposit has built out and the slope has
returned. With no bank height the channel's share of the flow is only $b / B$; whether migration and incision then
restart by themselves in this scheme has to be tried.

## 3d. One formulation for normal flow and backwater: two stores, two fluxes, one exchange (a proposal)

**AW's starting point (2026-11-26).** Material should land in the channel first. Deposition is the downstream
gradient of the transport, which follows the shear stress. On the floodplain the stress is near or below the
threshold for moving gravel or sand, so its transport and the gradient of it are close to zero; in the channel, even
one that can no longer carry its load, sediment arriving from upstream fills it in. AW asked for a way to treat this
filling that is consistent in the normal-flow reaches and in the backwater reaches.

**Proposal** [FluvTree; Claude, for AW to weigh]. Give the channel and the floodplain each its own Exner balance, with
its own bed-material discharge from the channel-and-floodplain hydraulics, and couple them by the sediment that
lateral migration moves between them:

$$(1-\lambda_p)\,b\,\frac{\partial z_t}{\partial t} = -\frac{\partial Q_{s,c}}{\partial x} - X, \qquad
(1-\lambda_p)\,(B-b)\,\frac{\partial z_f}{\partial t} = -\frac{\partial Q_{s,f}}{\partial x} + X,$$

- $z_t$ the thalweg and $z_f$ the floodplain; $H = z_f - z_t$ the bank height;
- $Q_{s,c}$ the closure's rate in the channel, at the channel's width, hydraulic radius and the friction slope;
- $Q_{s,f}$ the closure's rate on the floodplain, at the depth of water over it: the floodplain sediment discharge
  that AW proposed as a second field, zero for gravel below its threshold and small for sand;
- their sum is the conservation of bed material over the whole valley.

**The exchange.** A channel that migrates at the rate $\dot\zeta$ cuts into a floodplain that stands $H$ above its
bed and leaves behind a surface built up to the water surface of the formative flow, $h$ above its bed. The volume
it moves from channel to floodplain, per unit length of valley and per unit time, is

$$X = (1-\lambda_p)\,\dot\zeta\,(h - H), \qquad \dot\zeta \propto N \ \text{(Sect. 3c: the turnover of the banks).}$$

It builds the floodplain where the flow is over bank ($H < h$) and planes it down where the flow is within its banks
($H > h$), and it vanishes when the channel is exactly bankfull. Nothing here refers to an equilibrium depth: the
target is the water surface that the hydraulics give.

**What it does.**

- *Normal flow, migration fast.* $H \to h$: the channel is bankfull as a result, not as an assumption. Whatever the
  channel gains or loses is shared with the floodplain at once, so bed and floodplain move together over the valley
  width. With the width at its threshold value this is GRLP.
- *The four cases of Sect. 3b* follow without being listed: the divergence of the flux acts on the channel, and the
  exchange moves the result towards $H = h$ at the rate of migration. One difference from AW's account: a channel
  that is too shallow and incising also has its floodplain built up towards the water surface, where AW has nothing
  happen on the floodplain.
- *Backwater.* $Q_{s,c}$ falls, so $\dot\zeta$ falls and $X \to 0$ (for gravel exactly, at the threshold of motion;
  for sand as the friction slope to a positive power, since $h$ stays finite). The convergence of $Q_{s,c}$ then
  goes into the channel alone: the material lands in the channel first, the bank height falls, and the channel
  fills. The floodplain receives nothing, because $Q_{s,f}$ and its gradient are near zero. Once $H = 0$ the reach
  is one surface.
- *After filling.* If the slope returns and the strip that was the channel carries sediment again,
  $\dot\zeta > 0$ and $X = (1-\lambda_p)\,\dot\zeta\,h > 0$ moves sediment out of the strip: a bank height grows from
  nothing. Whether this re-forms a channel in practice has to be run.

**What it adds.** One more unknown per cell (the floodplain elevation, beside the thalweg and the depth), with
couplings only between a cell and its neighbors, so the Newton system stays sparse; and one coefficient, the one
that sets $N$, if $\dot\zeta$ is tied to it.

**To check before building.** (1) That the fast-migration limit reproduces GRLP's long profile in a run. (2) How
this exchange relates to the reworked-width closure of GRLP's `valley-realism` branch (Sect. 3c): both rest on the
time for the channel to cross its floodplain; they are not the same expression. (3) The bookkeeping when the width
$b$ changes, which moves area between the two stores.

## 4. What is not settled

1. Values. $k_n$ is constrained by data in OTTAR only for the Green River (0.121, medium sand); gravel values are
   3e-4 to 5e-3 and weakly constrained. $U_w$ needs $k_d$ and $\tau_{c,c}$, or $k_E$, per river.
2. The noncohesive widening rate differs between OTTAR's code and its manuscript (the code's is 0.157 of the
   manuscript's at equal $k_E$; note of 2026-11-26 in the OTTAR paper folder). The calibrated $k_E$ belong to the
   code's form. FluvTree must say which form it uses.
3. Suspended-load narrowing needs a concentration and a grain size for the fines; it waits for them.
4. The linearization of the widening law holds near the threshold. Far below the threshold width OTTAR's full law
   widens faster than the relaxation does.
5. The exponent $m$ is 3/5 for a wide channel; with the hydraulic radius it is larger.
