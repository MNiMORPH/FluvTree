# Numerical models of braided rivers: stability and aggradation

STATUS: COMPLETE (2026-12-06)

Literature search for FluvTree (schematic 1-D channel + floodplain). Read-only.
Each entry gives what the source says (with location) and, separately marked, interpretation.
Marks: READ (full text opened), ABSTRACT ONLY, NOT READ.

## Findings

### M1. Cellular braided-stream model: braiding needs a transport law nonlinear in flow strength (exponent m > 1) and local redeposition; lateral (bank) transport is not needed to braid but is needed to keep the pattern dynamic; a threshold changes nothing (Murray and Paola 1997) [READ]

Source: Murray, A. B., and Paola, C. (1997), Properties of a cellular braided-stream model, Earth
Surf. Process. Landforms 22, 1001-1025. Local: ~/Dropbox/references/Murray, Paola - 1997 - Properties of a cellular braided-stream model.pdf.

What it says:
- Water rule (Q rule 1a, p. 1003): water in a cell goes to the three downstream neighbors in
  proportion to slope to the power n, Q_i = S_i^n Q_0 / sum_j S_j^n (n = 0.5 from Manning, eq. 6).
- Sediment rules (p. 1005): Q_si = K [Q_i S_i]^m (rule 2), with variants adding a constant C_s to
  the slope (rule 3) or an "inertia" term from upstream stream power (rule 4), and threshold
  versions (rules 5, 6). Standard m = 2.5 from Ashmore's (1985) flume stream-power fits; m = 5/3
  from Engelund-Hansen (eq. 9).
- Lateral rule (eq. 10 and Ql rule, p. 1006-1007): Q_sl = K_l S_l Q_s0, from Parker (1984)
  q_sl = [(1 + mu r) tau_c / (mu tau)]^(1/2) S_l q_s; K_l is set so Q_sl is "a few per cent" of Q_s0.
  Sediment moves from higher lateral neighbors "regardless of whether these neighbour cells contain
  discharge, so that any channel bank can erode."
- Abstract: "The most crucial parameter choice is the use of a non-linear exponent (>1) to describe
  the relation between sediment flux and local stream power." "Introduction of a threshold transport
  condition causes no noticeable change in the model's behaviour." "Inclusion of lateral sediment
  transport ... is not crucial to produce braiding, but is needed to provide reasonable lateral
  channel shifting, and to maintain a continuing dynamic behaviour."
- Mechanism (p. 1007-1010): with m > 1, sediment flux out of a flow convergence exceeds the flux in,
  so lows deepen; where flow diverges, flux converges, bars grow and split the flow.
- Slope dependence is diffusive and can overcome the instability (p. 1011): rule 2 braids only if
  (1) n >= 1, (2) the lateral rule is off, and (3) initial perturbations are several times the
  row-to-row elevation drop. So the instability (flux nonlinear in discharge) competes with
  smoothing (flux rising with slope, lateral transport).
- Removing redeposition (simulating cohesive, irreversible entrainment) switches the model from
  braided to dendritic (abstract; p. 1024): "Without redeposition, once the flow gathers it can never
  split."
- Numerical stability (p. 1006): K too large gives cell-scale holes and hills that run away; below
  that, K only sets the speed.
- Thread count (p. 1024-1025): the number of channels in the developed pattern is smaller than the
  initial number of thalwegs; doubling the width gives "fewer than twice as many channels".
- Width threshold: adding a threshold "does not appear to change the channel widths in fully
  developed patterns", which the authors read as flow convergence and divergence preventing the
  threshold-width adjustment of straight-channel theory (p. 1024).
- Supply signal (p. 1025): stepped feed signals were "destroyed as the sediment moved downstream" in
  the cellular braided model, unlike in a 1-D model that diffused but transmitted them.

Interpretation (mine): the two ingredients FluvTree lacks for splitting are (1) cross-stream
variation of flow strength (a 1-D section has none, so the m > 1 instability cannot act) and
(2) local redeposition. A schematic model cannot produce braiding; it has to be told the belt is
braided. The thread-number result (fewer than proportional to width) argues against n linear in
b / h.

### M2. Vegetation in the cellular model: fast-growing, bank-strengthening plants give a single thread; slow growth or rapid reworking keeps braiding; the vegetation threshold on transport did not matter, reduced lateral (bank) transport did (Murray and Paola 2003, as summarized by Murray, Knaapen, Tal and Kirwan 2008) [Murray and Paola 2003 NOT READ; summary READ]

Source: Murray, A. B., Knaapen, M. A. F., Tal, M., and Kirwan, M. L. (2008), Biomorphodynamics:
Physical-biological feedbacks that shape landscapes, Water Resour. Res. 44, W11301,
doi:10.1029/2007WR006410, paragraphs [10]-[16], Figure 2. Local PDF in ~/Dropbox/references.
Original (NOT READ): Murray, A. B., and Paola, C. (2003), Modelling the effect of vegetation on
channel pattern in bedload rivers, Earth Surf. Process. Landforms 28, 131-143.

What it says (secondary): vegetation density grows linearly in time where erosion and deposition
rates are both below thresholds, and is reset to zero above them [12]. Plants raise the transport
threshold linearly with density and reduce gravity-driven (bank) transport [13]. "The effect on
sediment transport thresholds turns out not to affect the channel patterns in the model
significantly, although the reduction of gravity-driven transport can change the model outcome
qualitatively" [14]. Bifurcation in the model needs the diverted flows to "shift laterally";
vegetated banks limit lateral divergence and inhibit the bifurcation feedback [14]. Braiding
survives if plant growth is slow compared with channel rearrangement, or where high discharge or
steep slope gives high sediment flux [15]-[16]. Fig. 2: a dominantly single-channel run with
migration and avulsions; a multichannel state appears only transiently after an avulsion.

Interpretation (mine): the control is a ratio of two rates, bank-strengthening (healing) against
reworking (which scales with sediment flux, cf. Wickert et al. 2013 in THREADS.md B1). That is the
same ratio as the "bank strength" note in AW's memory (sand vs gravel). Under oversupply the
reworking rate rises, so the model predicts a shift towards braiding: consistent with
EXPERIMENTS.md E12 (Tal and Paola 2010).

### M3. CAESAR / reduced-complexity review: lateral erosion is the hard part of cellular models; in the braided Waitaki, fast vegetation growth plus reduced lateral erosion "corralled" flow into one incising thread and RAISED the sediment yield (Coulthard, Hicks and Van De Wiel 2007) [READ]

Source: Coulthard, T. J., Hicks, D. M., and Van De Wiel, M. J. (2007), Cellular modelling of river
catchments and reaches: Advantages, limitations and prospects, Geomorphology 90, 192-207. Local PDF.

What it says:
- Section 4 (p. 199): "Murray and Paola (1994) found that a lateral erosion term was essential to
  create a dynamic braiding pattern"; their rule "cannot be applied where flow is not in the main
  direction of the valley floor". CAESAR's lateral erosion uses a curvature from counts of wet and
  dry cells around edge cells, with bank erosion inversely related to radius of curvature; the
  authors say this uses "a symptom of lateral erosion to drive it, instead of modelling the cause",
  and that edges are lost once the floodplain is inundated.
- Section 5 (p. 201-203), Waitaki River (braided gravel, 20 km x 4 km, 50 m cells, Wilcock-Crowe,
  nine fractions, 20 years of daily flows): vegetation that grows where not inundated raises
  erosion resistance; lateral erosion rates lowered to mimic root strength. Faster growth alone
  lowered yield, but combined with lower lateral erosion "instead of further reducing erosion rates
  it dramatically increases them. This is due to the vegetation narrowing the channel, reducing the
  level of braiding, effectively 'corralling' flow into a main channel" (Fig. 7: "reduced the channel
  to a single thread"), with "a dampening of instabilities (channel changes, avulsions)" and flow
  "concentrated in one enlarged and incising central channel".
- Section 6 (p. 204): Doeschl-Wilson and Ashmore (2005) compared the Murray-Paola model with a
  16 m x 2 m flume: "the numerical model did not replicate many of the features found within the
  laboratory model". (Doeschl-Wilson and Ashmore 2005 itself NOT READ.)
- Thomas and Nicholas (2002) CRS model: 470 m x 230 m Ashburton reach (text says "Aroca River"), 1 m
  cells, compared with a 2-D CFD model (p. 195; secondhand).

Interpretation (mine): the Waitaki runs are the cellular-model version of the single-thread
"incise, not aggrade" outcome: one thread with strong banks carries more load per unit width and
cuts down, where a braided belt stores sediment. For FluvTree under oversupply the converse
matters: a single thread cannot carry more without steepening or widening, and banks that do not
yield push the model toward incision only when supply is short.

### M4. CAESAR-Lisflood: without a lateral-transport rule channels narrow to one cell; a bank-slope coefficient L sets width-to-depth ratio (Coulthard et al. 2013) [READ]

Source: Coulthard, T. J., Neal, J. C., Bates, P. D., Ramirez, J., de Almeida, G. A. M., and Hancock,
G. R. (2013), Integrating the LISFLOOD-FP 2D hydrodynamic model with the CAESAR model: implications
for modelling landscape evolution, Earth Surf. Process. Landforms 38, 1897-1906, doi:10.1002/esp.3478.
Local PDF.

What it says (p. 1900, "Integration of sediment transport"): "the combination of the different flow
model and D4 flow routing led to channels that evolved ever narrower until they reached a single
pixel wide. This positive feedback is generated by more flow being directed to lower cells, causing
more erosion in these cells and in turn more flow being directed to these cells". The fix is an
"in channel" lateral erosion function, eq. (4): Delta z_(i-1,j) = Delta z_(i,j) L (z_(i-1,j) -
z_(i,j)) / Delta x (layout garbled in the PDF; form: a fraction of a cell's bed change, scaled by
the cross-slope and a coefficient L, is taken from its neighbor). "Reducing L leads to narrower
thinner channels with small width depth (W/D) ratios, and increasing it results in wider flatter
channels with larger W/D ratios." Time step: the smaller of the CFL step and a step limiting
elevation change per cell, to prevent "chequer-board" instabilities. D4 routing "will not allow
single thread channels to develop diagonally".

Interpretation (mine): this is the cellular counterpart of what FluvTree measures: a channel whose
only lateral link is flow concentration self-narrows. In every model family read so far, the
width is held open by a lateral-transport coefficient (K_l in Murray-Paola, L here, the bed-slope
factor in Delft3D; see below) that is a tuning parameter, and it sets W/D.

### M5. 1-D fan model with a lumped "effective" channel: active width B_ac set by a constant-Shields closure, deposit spread over the whole fan width B_f by avulsion; channelization lowers slope below sheet flow (Parker, Paola, Whipple and Mohrig 1998) [READ]

Source: Parker, G., Paola, C., Whipple, K. X., and Mohrig, D. (1998), Alluvial fans formed by
channelized fluvial and sheet flow. I: Theory, J. Hydraul. Eng. 124(10), 985-995. Local PDF
("Parker et al. - 1998 - Alluvial Fans Formed by Channelized Fluvial and Sheet Flow. I Theory.pdf").

What it says:
- Lumping (p. 987, eq. 3; p. 988, eq. 10): "The present description does not distinguish between
  single-channel and braided configurations; B_ac simply denotes the total width of all the active
  channels". Q_s = B_ac q_s. Channels "aggrade and thus shift or avulse to regions of locally low
  elevation on the fan, so building up the fan across its entire width B_f". The formulation is
  averaged over a time "long compared to the time necessary to rework the entire fan surface at
  least once".
- Exner (eq. 4a-d, adapted from Paola et al. 1992): (1 - lambda_p) B_f (d eta/d t* + nu_s / I)
  = - d Q_s / d r, with t* = I t (I = flow intermittency, nu_s = subsidence). Deposit is spread
  over B_f, the transport is carried in B_ac.
- Transport (eq. 13-14c): q_s* = alpha_s (tau* - tau*_c)^n with alpha_s = alpha_s0 alpha_sa, where
  alpha_sa is "an order-one coefficient quantifying the bulk effect of variations in meandering or
  braided channels (Paola 1996; Paola et al. 1998)" and "can be expected to be greater than unity"
  because local stress varies about its mean and transport is nonlinear.
- Width closures for B_ac (p. 989): (17a) pure sheet flow, B_ac = B_f; (17b) fractional sheet
  flow, B_ac = chi B_f with 0 < chi < 1 (spreading angle a fixed fraction of the fan angle);
  (18) channelized flow: the effective channel keeps a constant Shields stress, (H / D) S =
  alpha_b, alpha_b = R tau*_a, which closes B_ac through continuity. For gravel, Parker (1978)
  gives tau*_a about 1.2 tau*_c, "field data indicate a value closer to 1.4". For sand (Fig. 4,
  Church and Rood data): tau* ~ 1.8 at formative flow, single-channel 1.72, multiple-channel 1.84,
  no trend with slope.
- Slope (p. 990): "for the same discharge more sediment can be carried by a relatively narrow,
  deep channel than a relatively wide, shallow one ... channelization acts to lower the slope at
  each point on the fan below the value that would prevail for unchannelized sheet flow." Limiting
  case (eq. 30-31): Chezy resistance, MPM n = 3/2 and tau* >> tau*_c give S = R alpha_r Q_s /
  (alpha_s Q_w) for both cases; "the coefficient for width closure alpha_b drops out" and
  channelization would then not lower the slope.

Interpretation (mine): this is GRLP's structure (threshold width, deposit spread over a valley
width) with the braided/single distinction absorbed in one coefficient (alpha_sa) and one
active-width rule. Two things FluvTree could take directly: (1) the separation of the width that
carries the load (B_ac) from the width that receives the deposit (B_f), justified by averaging over
the reworking time; (2) the multiplier alpha_sa >= 1 on transport for a braided belt, which Ashmore
(1988; EXPERIMENTS.md E4) contradicts in sign for flume braids at fixed Q and S. That sign conflict
is unresolved here.

### M6. 1-D basin-filling diffusion: a "braided" river is one held at tau = (1 + epsilon) tau_c, which eliminates width; its diffusivity is (epsilon / (1 + epsilon))^(3/2) of the single-thread value, about 0.15 for epsilon = 0.4 (Paola, Heller and Angevine 1992) [READ, OCR of local scan, pp. 73-76]

Source: Paola, C., Heller, P. L., and Angevine, C. L. (1992), The large-scale dynamics of grain-size
variation in alluvial basins, 1: Theory, Basin Research 4, 73-90. Local scan, OCR'd in this session
(pages 1-10) to scratchpad txt/paola1992_ocr.txt; equation layout partly garbled by OCR.

What it says:
- Section 2.2: water q = B h u per unit basin width with B "the normalized total channel width",
  momentum tau = g h (-d eta/dx), MPM transport q_s proportional to (tau - tau_c)^(3/2), Exner
  r = -(1 / C_0) d(B q_s)/dx.
- Width closure, eq. (8): "there is no general relationship available for stream width.
  Fortunately, the need for such a relationship can also be met by postulating a relationship
  between the actual shear stress tau and the critical shear stress tau_c. For gravel-bed rivers
  with non cohesive banks, a situation that in nature is usually associated with braiding, Parker
  (1978) has shown that the stress at the channel centre cannot exceed the critical value by more
  than a fixed, small fraction without causing bank erosion. Thus tau = (1 + epsilon) tau_c".
  epsilon theoretical ~0.2, measured ~0.4. Eq. (9), "meandering": tau >> tau_c for cohesive or
  vegetated banks.
- Result, eq. (10), (16a,b): with time averaging over intermittent channel-forming events (fraction
  I), d<eta>/dt + sigma = nu d^2<eta>/dx^2 with nu proportional to <q> A / (C_0 (s - 1)) times a
  drag-coefficient factor (OCR garbled), A = 1 for the meandering case and A = (epsilon /
  (1 + epsilon))^(3/2) for the braided case. "For a reasonable epsilon of 0.4 the braided-stream
  value of nu is lower than the meandering value by a factor of about 0.15." "deep single-thread
  streams transport sediment more effectively than shallow braided streams."
- Averaging caveat (eq. 13): <B q_s> = <B><q_s> + <B' q_s'>; the intermittent-identical-events
  assumption sets the covariance to zero; if width correlates with discharge it is positive.
- "The simplest next step would be to introduce a model for the braided-to-meandering transition
  ... We have not done this here".

Interpretation (mine): this is the origin of GRLP-type models (Wickert and Schildgen 2019 in
PHYSICS.md F19). The "braided" case is defined by the threshold-width closure alone: thread
number is never needed, because at fixed tau / tau_c the total width B absorbs the load. The
factor 0.15 is a prediction FluvTree can test: a braided (threshold-width) reach needs a slope
about 1 / 0.15 = 6.6 times steeper than a deep single thread to carry the same load at the same
discharge (diffusion at fixed flux scales slope inversely with nu). This agrees in sign with
Ashmore 1988 (EXPERIMENTS.md E4) and Parker et al. 1998 (M5), and contradicts alpha_sa > 1 only
if alpha_sa is read as a pattern effect at fixed mean stress.

### M7. Cellular avulsion model: the channel's top (levee) and bottom rise TOGETHER at fixed depth h by 1-D diffusion; the floodplain rises at 1/4 to 1/2 of that; avulsion when the levee top is one depth above the neighboring floodplain (Jerolmack and Paola 2007) [READ; adds to PHYSICS.md F25]

Source: Jerolmack, D. J., and Paola, C. (2007), Complexity in a cellular model of river avulsion,
Geomorphology 91, 259-270. Local PDF. PHYSICS.md F25 covers the abstract; the rules below are from
sections 2.1-2.2 and Fig. 2.

What it says:
- A cell is larger than the channel; the occupied cells are "a channel belt"; "Within the channel
  belt, the channel pattern is not resolved; we assume the dynamics of braiding or meandering are
  played out on a substantially shorter time scale than the avulsion processes" (p. 261).
- "In active and abandoned channel cells, the high and low elevations are always separated by one
  channel depth: ... a uniform-depth channel is imposed by setting the low cell elevation to the
  high elevation minus the channel depth" (p. 262). Increments by linear diffusion along the path,
  eq. (1), with nu = (8 c_f)^(1/2) Q_w,in / R, eq. (2) (c_f = 0.01, R = 1.65; nu = 9.7 m^3/s),
  justified by a constant dimensionless shear stress for a characteristic flood (Parker et al. 1998).
- Floodplain aggrades at v_fp, 1/4 to 1/2 of the subsidence rate (Table 1); "The primary
  sensitivity in this model is to the handling of floodplain deposition"; grid, cell size, time
  step and transport parameters did not strongly affect outcomes (p. 261).
- Avulsion: "The river aggrades in place until a location along the channel has achieved a
  channel-top elevation equal to one channel depth above the floodplain" (Mohrig et al. 2000;
  Jerolmack and Mohrig 2007); a new path is found by steepest descent on the LOW elevations, so
  abandoned channels are often reoccupied; the new channel is cut to depth h instantly.
- Abstract: emergent active channel set, short avulsed segments returning to the old path, and
  "pulsed sediment output even for constant input"; "Larger 'nodal' avulsions are rarer because
  pre-existing floodplain topography acts to steer flow back".

Interpretation (mine): this is the opposite rule to FluvTree's present one. Here the channel is
forbidden to fill: its banks are carried up with the bed (depth held), the misfit goes into
superelevation above a slower floodplain, and the system resolves it by a discrete avulsion. In
FluvTree terms that is Xi -> large inside the belt (banks track the bed), plus a second, slower
surface (the floodplain away from the belt) and a switch when their difference reaches h. It is
the "two belts at two levels" idea in DESIGN-threads-and-exchange.md, with an explicit trigger.

### M8. DeltaRCM: lateral (bank) erosion enters only through a topographic diffuser proportional to local bed-load flux, q_s,diff = alpha |grad eta| q_s,loc, alpha = 0.1 (Liang, Voller and Paola 2015) [READ, sections 3.2.4-3.2.5, Table 1]

Source: Liang, M., Voller, V. R., and Paola, C. (2015), A reduced-complexity model for river delta
formation - Part 1: Modeling deltas with channel dynamics, Earth Surf. Dynam. 3, 67-86,
doi:10.5194/esurf-3-67-2015. Local PDF.

What it says: sand and mud parcels random-walk with routing weights skewed to deeper cells by the
depth exponent theta (2 for sand, 1 for water and mud: "sediment flux tends to concentrate in the
lower portion of the water column and therefore it is more likely to follow topographically low
areas"). Sand capacity q_s,cap = q_s0 (U_loc / U_0)^3, eq. (16) (MPM-like). Eq. (24):
q_s,diff = alpha |grad eta| q_s,loc, alpha = 0.1, "This topographic diffusion also introduces
lateral erosion by allowing sediment on the bank to be removed and added to the channels. This
lateral erosion gives channels the mobility to migrate or even to meander." Table 1: alpha
"controls the cross-slope sediment flux as well as bank erosion. The magnitude of 10^-1 comes from
the portion of bedload that is steered by bed slope." Cohesion enters through mud: mud erosion and
deposition thresholds (U_dep = 0.3 U_0; sand U_ero = 1.05 U_0).

Interpretation (mine): third independent model (with M1, M4) in which bank erosion is a
flux-proportional cross-slope term with an order 0.01-0.1 coefficient, the same structure as
Xi Q_c (h - H) / (b h) in FluvTree (exchange proportional to the channel's load and to a
bed-to-bank relief). The proportionality to q_s (not to excess stress or water discharge) matches
Wickert et al. (2013) mobility scaling (EXPERIMENTS.md E1).

### M9. Murray and Paola (2003), original abstract: "Net aggradation resulting from a high sediment supply ... causes frequent avulsions that destroy vegetation locally, leading to the development of a multiple-channel pattern"; two stability diagrams (bank strength against growth time scale; amplitude and period of a fluctuating load) [ABSTRACT ONLY, via OpenAlex]

Source: Murray, A. B., and Paola, C. (2003), Modelling the effect of vegetation on channel pattern in
bedload rivers, Earth Surf. Process. Landforms 28, 131-143, doi:10.1002/esp.428. Abstract from the
OpenAlex API (full text closed).

What it says: "vegetation enhances bank resistance to erosion, causing the development of a single
channel instead of a rapidly changing, multiple channel (braided) pattern. Net aggradation resulting
from a high sediment supply, however, causes frequent avulsions that destroy vegetation locally,
leading to the development of a multiple-channel pattern. A stability diagram representing
multiple model runs predicts whether a river will exhibit single or multiple channels, based on
plant-enhanced bank strength, and on the time scale of plant development relative to a time scale
for change in unvegetated channels. A second stability diagram predicts the way in which the
amplitude and period of a fluctuating imposed sediment load influence whether a single or
multiple-channel pattern develops."

Interpretation (mine): the most direct model statement on the question asked: in the cellular
model a strong-banked single thread under oversupply does not stay single; it avulses and
becomes multi-thread. The control is a ratio of time scales (bank healing against channel change),
which in a 1-D model maps onto Xi (reworking) against a bank-strengthening rate. The diagrams
themselves were not seen.

### M10. Testing the Murray-Paola model against a flume braided river: "little resemblance" to the real evolution; the model "adopt[s] its own intrinsic scale" tied to the grid and to local bed slopes (Doeschl-Wilson and Ashmore 2005) [ABSTRACT ONLY, via OpenAlex]

Source: Doeschl-Wilson, A. B., and Ashmore, P. E. (2005), Assessing a numerical cellular
braided-stream model with a physical model, Earth Surf. Process. Landforms 30, doi:10.1002/esp.1146.

What it says (abstract): the model "confirms the general inferences of Murray and Paola (1997)
about model performance. However, the modelled evolution shows little resemblance to the real
evolution of the small-scale laboratory river, although this depends to some extent on the
coarseness of the grid used in the model relative to the scale of the topography. The model does
not reproduce the bar-scale topography and dynamics ... Strong dependence of the modelled processes
on local bed slopes and the tendency for the model to adopt its own intrinsic scale, rather than
adapt to the scale of the pre-existing topography, appear to be the main causes". Improvement by
representing the water surface; "hierarchical modelling promises greater success".

Interpretation (mine): a named numerical artifact: braiding scale set by the grid in cellular
models. It argues for treating thread number in FluvTree as a closure, not as an emergent count.

### M11. Nicholas (2013) ESPL abstract: one morphodynamic model gives meandering, braided and anabranching channels by co-evolving river and floodplain [ABSTRACT ONLY; the ESPL paper could not be opened; Nicholas 2013 Geology is N1 below]

Source: Nicholas, A. P. (2013), Modelling the continuum of river channel patterns, Earth Surf.
Process. Landforms 38, 1187-1196, doi:10.1002/esp.3431. Abstract (OpenAlex): "a new morphodynamic
model developed with the goal of simulating river and floodplain co-evolution within a general
framework suitable for investigating diverse fluvial styles. Simulations illustrate the potential
for representing meandering, braided and anabranching channels".

### M12. Sun, Paola, Parker and Meakin (2002) fan-delta model: channels are sub-grid (width, depth, slope not resolved), at most one channel per cell, avulsion by a superelevation limit and a threshold flux to propagate a new channel [SECONDARY: CSDMS model page; paper NOT READ]

Source: Sun, T., Paola, C., Parker, G., and Meakin, P. (2002), Fluvial fan deltas: Linking channel
processes with large-scale morphodynamics, Water Resour. Res. 38(8), 1151, doi:10.1029/2001WR000284.
NOT READ (AGU closed; no open copy found). CSDMS page https://csdms.colorado.edu/wiki/Model:Sun_fan-delta_model
(READ): "Alluvial channel morphology is not explicitly modeled"; "channel width, depth, slope, and
discharges of water and sediment are represented as sub-grid characteristics"; "Each cell contains
at most one channel"; parameters include "the allowed channel superelevation above the surrounding
topography before avulsion" and "the threshold sediment flux to propagate a new channel"; equations
"fully described in Limaye et al. (2023)" (GRL 50, e2022GL102367; NOT READ). How the channelized
fraction of the fan width is set in Sun et al. (2002) is NOT CONFIRMED.

### M13. Statistical (Reynolds-averaged) braided-river transport: a gamma distribution of local Shields stress plus a constant mean-stress closure <theta> = 1.8 (sand) gives the transport coefficient; fluctuations raise total flux 2-4 times above mean-value prediction (Paola, Parker, Mohrig and Whipple 1999) [READ, OCR of local scan]

Source: Paola, C., Parker, G., Mohrig, D. C., and Whipple, K. X. (1999), The influence of transport
fluctuations on spatially averaged topography on a sandy, braided fluvial fan, in Harbaugh et al.
(eds.), Numerical Experiments in Stratigraphy, SEPM Spec. Publ. 62, 211-218 (volume from the
running heads, p. 212-216). Local scan, OCR'd in this session to scratchpad txt/paola1999_ocr.txt.

What it says:
- Problem (p. 212): in freely braiding rivers "The width is not only not known, it is not even
  clear how it should be defined"; the problem needs mean-field equations and "some constraint that
  allows specification of the total flow width".
- Closure (p. 214-215): local Engelund-Hansen flux; local Shields stress tau* follows a gamma
  distribution with shape parameter alpha ("a nondimensional measure of the inverse width of the
  stress distribution", after Paola 1996 and Paola and Seal 1995), averaged over the joint PDF with
  local grain size; total width set by "a constant-stress closure, <theta> = constant ... 1.8"
  (from Parker et al. 1998, M5). Water: Q_w = W <q_w> = W(<u><h> + <u'h'>) with <u'h'> = gamma
  <u><h>, a "Reynolds stress" analog; normal-flow momentum recovered for the mean.
- Result (abstract): "for a highly active braided system ... the effect of the fluctuations in
  sediment flux can increase total sediment flux by a factor of two to four relative to what would
  be predicted from mean values alone." The model "predicts the fan topography well".
- Active width (p. 215-216, Fig. 6): "there is no cutoff that defines a 'dominant' channel ... The
  total water (and by implication sediment) transport per unit width declines smoothly from the most
  active areas to zones of standing water." Statistics computed over the points carrying a fraction
  P of discharge; P = 0.90 is "about 60% of the total wetted width", P = 0.99 "about 84%".
- Ohau River (Mosley data): alpha = 1.14, gamma = 0.3 (p. 216). Stress variance fell downstream on
  the fan, possibly because "the stress variance is controlled in part by the total sediment flux.
  Local increases in sediment flux are known to lead to periods of more active bar formation and
  channel migration (Ashmore, 1991); this should lead to a higher rate of formation of confluences,
  which are the main source of positive local stress fluctuations."

Interpretation (mine): this is the formal origin of alpha_sa in M5: for fixed MEAN stress,
spreading the stress raises the mean flux because transport is convex in stress. It does not
conflict with M6 (braided rivers less efficient): M6 compares a wide threshold belt with a deep
channel at the same discharge, while M13 compares a braided belt with a flat bed at the same mean
stress. For FluvTree, a belt of n threads at 1.2 tau_c each is M6; a belt whose threads have a
spread of stress about a mean is M13; both multiply the transport coefficient by a factor set by
braiding statistics. The suggestion that stress variance rises with sediment flux would make a
belt more efficient under oversupply: a stabilizing feedback on aggradation (hypothesis).

### M14. A 1-D diffusive model for a braided flume under supply change: cross-section-averaged Exner with q_s = F(Q, S, W), braided-equilibrium law q_s proportional to (q S)^1.6; braided transport depends smoothly on stream power so linearization works; aggradation built a flat central bar; degradation first incised one thread, which then widened and re-braided (Redolfi 2014, PhD thesis ch. 5) [READ]

Source: Redolfi, M. (2014), Sediment transport and morphology of braided rivers: steady and unsteady
regime, PhD thesis, University of Trento, doi:10.15168/11572_314279.1, open PDF
https://iris.unitn.it/bitstream/11572/369068/1/Thesis_LR.pdf, chapter 5 "A diffusive 1D model for
the morphological response to varying sediment supply", pp. 149-161.

What it says:
- p. 150: "a braided river has a supplementary way to adjust the sediment transport through the
  variation of the network morphology. Indeed the bedload of a braided river is, for given hydraulic
  conditions, highly dependent on the complexity of the network (Paola, 1996; Ferguson, 2003;
  Bertoldi et al., 2009a); for this reason different transport rates are possible with the same
  gradient ... Our hypothesis, based on experimental observations, is that this effect is only
  temporary and the river eventually reaches the equilibrium conditions."
- p. 150: "if the flow in a single-thread channel is close to the critical Shields stress condition
  the bedload depends relatively strongly on slope variation. In the case of a braided river the
  wide distribution of the Shields stress, as well as the variations of the active width cause a
  more smooth dependence of the sediment transport with the stream power, which leads to a
  significant transport even at low-flow conditions".
- Equations (p. 151-152): q_s = sqrt(g Delta d_s^3) F(Q, S, W) (5.2); Exner d eta/dt - d q_s/dx = 0
  (5.3, sign as printed); diffusion d eta/dt - k d^2 eta/dx^2 = 0 (5.4) with k = F_0 F_S
  sqrt(g Delta d_s^3) / (S_0 (1 - p)), F_S = (S_0 / F_0) dF/dS (5.5); time scale T = L^2 / k (5.7).
  Regression on 27 Trento equilibrium braided runs (Q 1.5-2.5 L/s, W 0.15-1.5 m): q_s proportional
  to (q S)^gamma, gamma = 1.6, q = Q / W (5.9). Validity of the diffusive approximation
  (Ribberink and van der Sande): (D / (S L)) (1 - Fr^2) << 1 (5.1).
- Experiments (tables 5.1, 5.2; p. 157-160): equilibrium active width 39-41 cm of 92 cm wetted width.
  Exp 1 (supply 2.5 -> 1.0 g/s): degradation "begin[s] with the incision of an approximately 30 cm
  wide channel near the left bank; this single channel deepens and propagates downstream, leaving the
  other channels completely dry ... After this initial phase a significant bank erosion causes a
  widening of the channel, the development of new bifurcations and ultimately a fully braided
  morphology"; time scale predicted T = 535 h for L = 23 m (5.23); profiles compared with the linear
  solution in Fig. 5.5. Exp 2 (1.6 -> 2.5 g/s, S 0.85% -> about 1%): "deposition starting from the
  upstream part of the flume which propagates downstream ... the deposition produces the formation of
  a central bar with a relatively flat surface", a morphological non-equilibrium, not statistically
  significant over the short affected area.

Interpretation (mine): the most direct transferable closure for a braided belt in a 1-D model: treat
the belt as one cross-section with a reach-scale law q_s = f(qS) (exponent 1.6 here, between
Engelund-Hansen and a threshold law) and let the long profile diffuse. Note the asymmetry in the
transient: under supply cut the belt first collapses to ONE incising thread (single-thread behavior
near threshold), then widens and re-braids; under oversupply the aggradation is a front of flat
central-bar deposition. The smoother dependence of braided transport on slope is the opposite of
FluvTree's stiff near-threshold single channel, and it is the property that would let an aggrading
belt carry an increased load with modest steepening (hypothesis).

### M15. Single-thread bankfull-width predictors estimate the ACTIVE width of braided gravel rivers; active width stops growing at about W_bf however much room there is; braiding needs a corridor of about 2.5-3 W_bf (Bertoldi, Ashmore and Barlow 2026) [READ]

Source: Bertoldi, W., Ashmore, P., and Barlow, V. (2026), Predicting the (active) width of gravel-bed
braided rivers, Earth Surf. Process. Landforms 51(7), doi:10.1002/esp.70364. Open author copy
https://iris.unitn.it/retrieve/37082551-57ff-4c48-ab5d-4c4972a42c90/Bertoldi2026_ESPL_Predicting-active-width.pdf
(text extracted in this session).

What it says:
- Eq. (1), Parker et al. (2007) regime width: W_bf = 4.63 Q^0.4667 / (g^0.2333 d_50^0.1667);
  "does not depend on channel slope and ... is only weakly dependent on grain size".
- Sec. 3.1 (Garcia Lugo et al. 2015 flume runs, S = 0.01, d = 1 mm, flume width varied): "the
  instantaneous bedload active width increased only up to a value approximately corresponding to
  the single-thread bankfull width, and did not widen further, even when additional space was
  available (Figure 1d-f)"; normalized active width "remained in the range 0.7-1 for most runs".
  Wetted width departs from flume width only for normalized flume width above about 3. Fig. 3:
  wetted/active width "larger than 1.5, with most points larger than 2, up to about 8 for very low
  values of the dimensionless stream power" omega = Q S / (W_w sqrt(g Delta d_50^3)) (eq. 2).
  "a minimum normalized flume width of approximately 2.5 is needed to allow for the formation of a
  braided river."
- Sec. 3.2 (Canterbury, NZ, >1000 widths): median width / W_bf "approximately 0.8-1.4 for single
  thread, 2.7-3.8 for wandering and 5.6-7.6 for braiding"; reaches that changed braided to wandering
  narrowed from 6.4 to 2.7 W_bf, wandering to single thread from 3.5 to 0.8.
- Conclusions: "the active width does not increase when more lateral space is available ... the
  corridor space able to sustain a braided morphology has to be at least three times the
  single-thread bankfull width".

Interpretation (mine): a closure that keeps FluvTree's own width law: the width law sets the ACTIVE
width b (one threshold-like channel's worth); a separate belt width B is a state; the pattern follows
from B / b: about 1 single thread, 2-4 wandering, 3 or more (median 6) braided. This matches
Garcia Lugo et al. 2015 (EXPERIMENTS.md E6) and Ashmore, Bertoldi and Gardner 2011 (E5; T8). It also
implies that a belt wider than b does not carry more bed load than one active channel: the extra
width is storage (bars), which is where an exchange term acts.

### M16. Delft3D gravel river (Arc River scale) from different initial widths: supply at or above capacity keeps every run in "aggradation/widening" and braided; supply below capacity gives narrower, incised single threads; active width converges whatever the braid-belt width (Paudel, Singh, Crosato and Franca 2022) [READ]

Source: Paudel, S., Singh, U., Crosato, A., and Franca, M. J. (2022), Effects of initial and
boundary conditions on gravel-bed river morphology, Adv. Water Resour. 166, 104256,
doi:10.1016/j.advwatres.2022.104256. Green open access copy, TU Delft repository
(https://repository.tudelft.nl/record/uuid:c4fa24c1-8fbf-448a-9bc1-d83186d2517c), text extracted.

What it says:
- Model (Sec. 2.2): Delft3D, cells 5 m x 2.5 m (finer across "to better represent bank erosion"),
  Wong-Parker transport q_s = 4.93 sqrt(Delta g D_50^3) (theta - theta_cr)^1.6, theta_cr = 0.047
  (eq. 1); transverse bed-slope effect after Ikeda (1982): q_n = |q_s| A_bn sqrt(theta_cr / theta)
  dz_b/dn, A_bn "a calibration coefficient" (eq. 2); spiral flow by Struiksma et al. (1985); bank
  erosion by the dry-cell/wet-cell rule: a fraction (0.8 here) of bed erosion computed in a wet
  margin cell is assigned to the adjacent dry cell, wet/dry threshold depth 10 cm; Morfac 5.
- Abstract: "The active width of braided systems and the width of single-thread channels do not
  depend on the starting condition. They depend on sediment input rather than on discharge
  variability. Different initial widths result in different final bed levels."
- Table 3, Sec. 4.2: runs without supply, or with finer supply below capacity, end "single-thread";
  runs with supply at or above the initial capacity end braided. "If the sediment input is larger than
  the average transport capacity of the flow (Fig. 9a and 9b), the channels remain always in the
  aggradation/widening phase, with narrower channels experiencing more relative width and bed level
  changes. The narrowest initial channel ... presents the highest aggradation. The amount of relative
  aggradation and widening increases with sediment input". Active width (Fig. 8): "the active widths
  tend to stabilize and converge to a similar value". The narrowest start (10 m) aggraded until
  "overbank flow and channel excavation through the alluvial corridor ... producing the widest braid
  belt"; one such case went to sheet flow and then "concentrated into a single channel (Pitlick et
  al., 2013)".
- Sec. 5.1: narrow starts had high capacity and bank erosion, "rapid widening and channel aggradation
  due to the sediment input from bank erosion"; "Migrating alternate bars appeared after reaching the
  critical width-to-depth ratio for bar formation ... Further channel widening led to multiple bar
  formation resulting in a braided system".

Interpretation (mine): the 2-D physics-based version of what GRLP assumes and FluvTree is trying to
get: oversupply gives monotonic aggradation AND widening, never narrowing, once banks are erodible
(here by a fixed fraction of near-bank bed erosion, a bank rule of the same kind as the lateral
coefficients in M1, M4, M8). The narrowing-to-death in FluvTree has no counterpart in these runs.
Note the two widths: active width converges (set by flow and supply), belt width depends on history.

### M17. Floodplain as storage reservoirs exchanged by migration: equilibrium when overbank deposition balances removal by migration (Lauer and Parker 2008) [ABSTRACT ONLY, via OpenAlex]

Source: Lauer, J. W., and Parker, G. (2008), Modeling framework for sediment deposition, storage,
and evacuation in the floodplain of a meandering river: Theory, Water Resour. Res. 44, W04425,
doi:10.1029/2006WR005528. Abstract: "The floodplain is represented as a series of sediment storage
reservoirs ... Independent models for floodplain sediment deposition and for subsequent removal of
sediment by lateral channel migration allow the volume of sediment stored in the floodplain (and the
associated average floodplain elevation) to change over time and down the valley ... The channel bed
elevation of the system is assumed to be fixed ... the channel evolves toward a state of geomorphic
equilibrium where the volume of sediment added to the floodplain by overbank deposition just balances
the volume removed by channel migration." See MODELS.md item 7 (MAST-1D) for its successor with a
mobile bed and an avulsion rule.

## Synthesis (interpretation, built on M1-M17, N1-N15, B1-B13 and the earlier notes cited)

**1. Kinds of model and what each needs to braid.**
- Cellular / reduced-complexity (Murray-Paola, CAESAR, CAESAR-Lisflood, DeltaRCM; M1-M4, M8-M10):
  braiding needs a transport law more than linear in local flow strength (m > 1) and local
  redeposition (M1). A lateral (cross-slope, bank) transport term is not needed to start braiding but
  is needed to keep it dynamic and to keep channels from narrowing to one cell (M1, M4). Every such
  model carries that term as a tuned coefficient proportional to the local load times a cross slope
  (K_l, L, alpha; M1, M4, M8). Grid scale sets the braid scale (M10).
- Physics-based 2-D (Delft3D, HSTAR, Nays2D; N1, N3-N8, N11-N13, M16): braiding is the default for an
  erodible, unvegetated bed and banks in a wide enough corridor; it needs a bank-erosion rule (without
  one, channels over-deepen and stay straight, N7) and its intensity depends on the transverse
  bed-slope coefficient (N3, N4, N8).
- 1-D and reach-averaged (Paola et al. 1992, Parker et al. 1998, Paola et al. 1999, Redolfi 2014,
  Jerolmack and Paola 2007, Sun et al. 2002; M5-M7, M12-M14): they do not braid; they ASSUME a belt and
  close it with a constant-Shields (threshold) width for the active channels, a deposit spread over a
  wider fan or belt width by averaging over the reworking time, and sometimes a transport multiplier
  for the spread of stress.

**2. Stability.**
- Single thread against braided: in every model family a single thread needs a floodplain-building or
  bank-strengthening process that keeps pace with bank erosion: cohesion or no redeposition (M1),
  vegetation (M2, M3, M9, N6, N15), bar-to-floodplain conversion (N13), lower bank erodibility (N1).
  Without it, erodible non-cohesive banks braid. The control is a ratio of rates (healing against
  reworking; M2, M9). Bar theory gives the threshold width-to-depth ratio, about 50 for braiding
  (THREADS.md A1, N2), but overpredicts thread number above W/h of about 100, and in the cellular
  model doubling the width gives fewer than twice the channels (M1). Flume and field: active width
  stays near a single-thread bankfull width W_bf; braiding needs about 2.5-3 W_bf of room (M15).
- Bifurcations: a gravel split near threshold (1.2 tau_c) is beyond the symmetric-stability limit at
  any realistic W/h (B1, B8, B9); it goes asymmetric, the minor branch survives starved if the nodal
  relation has a transverse-slope term and closes (and 1-D codes crash) if it does not (B4); erodible
  banks make it more unstable (B11). Under net deposition the asymmetric state does not freeze but
  cycles (avulsion), and coupled bifurcations go chaotic (B6, B7).
- Numerical artifacts: channels narrowing to one cell without lateral transport (M4), grid-set braid
  scale (M10), cell-scale runaway if the transport coefficient or step is too large (M1, M4), over-
  incision and over-braiding at physically correct bed-slope coefficients, depth growing as cells shrink,
  channels following the grid (N3), braiding index changed by 23-35% and depth by >10 m within the
  literature range of the bed-slope parameter (N4, N8), 2-D runs going static without upstream forcing
  (N4), and the closure singularity of 1-D bifurcation rules (B4).

**3. Aggradation.** In models, supply above capacity gives aggradation, widening and braiding, never a
narrowing single thread, once banks are erodible: Delft3D gravel runs stay in "aggradation/widening",
slope 0.6% to about 0.7%, belt widening at a slowing rate, active width converging to the same value
whatever the start (M16/N11); in the cellular model, oversupply turns a vegetated single thread multi-
thread through avulsion (M9); in flume-scale 1-D treatment, oversupply builds a front of flat central-bar
deposition (M14). Larger floods widen belts mainly by overbank chute channels (N12), and confinement
turns width response into vertical change (N10, N5). In 1-D fan and basin models the deposit is spread
over the full belt width by assumption, justified by averaging over the reworking time (M5, M6, M7). The
modest steepening in models and experiments (M16; EXPERIMENTS.md E16, E22) fits a braided transport law
that is smoother in slope than a near-threshold single channel (M14). Bifurcations under deposition keep
switching (B6). Negative: no model read here reproduces a single channel whose banks rise with its bed
under oversupply except by rule (M7).

**4. Closures most transferable to FluvTree, ranked (my assessment).**
1. Two widths: the existing width law gives the ACTIVE width b (one threshold channel's worth); a belt
   width B is a separate state that receives the deposit and holds the bars; pattern follows from B / b
   (about 1 single, 2-4 wandering, 3 or more braided). Reason: keeps FluvTree's width law; it is what the
   flume compilation (M15), the 2-D runs (M16/N11, N4) and the 1-D fan theory (M5: B_ac and B_f) all
   show or assume. Exner: (1 - lambda_p) B (d eta / d t) = - d Q_s / d x with Q_s = b q_s (M5 eq. 4).
   Needs a law for dB/dt (grow under oversupply, M16; capped by the valley).
2. Banks track the bed inside the belt, with a slower outer floodplain and a superelevation trigger
   (levee top one depth above the floodplain) for avulsion (M7; PHYSICS.md F1, F2). Reason: removes the
   fill-and-die path by rule and turns filling into an event; matches "two belts at two levels".
3. Exchange proportional to load times relief, Xi Q_c (h - H) / (b h) as now: every model family uses a
   lateral term of this form with a tuned coefficient of 0.01-0.1 (M1, M4, M8; N4, N7, M16 bank
   fractions 0.5-1). Reason: supports the present form; warns that the coefficient sets W/h and is not
   constrained by these models.
4. A braided reach transport law: q_s proportional to (q S)^1.6 at reach scale (M14), or a stress-spread
   multiplier alpha_sa >= 1 at fixed mean stress (M5, M13; factor 2-4), or the threshold-width
   diffusivity factor (epsilon / (1 + epsilon))^(3/2) relative to a deep single thread (M6). Reason:
   gives the smooth slope dependence that lets a belt carry more with modest steepening; the sign of
   the braided effect depends on what is held fixed (M5, M6, M13 interpretations).
5. Thread number from bar mode, m^2 = 0.17 g (b - 3) B^3 i / (sqrt(Delta D_50) C Q) (N2, A1), as a
   diagnostic only. Reason: closed form in FluvTree's variables, but linear, overpredicts above W/h of
   about 100 (A1), and models give fewer threads than proportional to width (M1).
6. Explicit thread network with two-cell nodal relations (B3, B4; alpha 1-6, r 0.3-1). Reason: the
   physics of splitting and avulsion, but at 1.2 tau_c every split is unbalanced and under deposition
   the network cycles or goes chaotic (B1, B6); heavy, calibration-sensitive (B4, B8), and only worth it
   if thread identity matters.

## Physics-based 2-D morphodynamic models (N1-N15; gathered by a sub-agent of this search, its notes merged here)

These are the sub-agent's readings, not re-checked by me against the sources. Overlaps: N2 = THREADS.md A1 (Crosato and Mosselman 2009); N11 = M16 (Paudel et al. 2022; N11 adds the slope change 0.6% to about 0.7%, Sec. 5.2); N14 = M15 (Bertoldi et al. 2026).


### N1. In a 2-D sand-bed model, braiding vs meandering is set by bed-material suspension (Vs/V*), bank erodibility, and floodplain (vegetation) build-up rate; more mobile bed sand gives FEWER branches (Nicholas 2013, Geology) [READ]
Source: Nicholas, A. P. (2013), Morphodynamic diversity of the world's largest rivers, Geology 41(4), 475-478, doi:10.1130/G34016.1. Local PDF ~/Dropbox/references/"Nicholas - 2013 - Morphodynamic diversity of the world's largest rivers.pdf" (pdftotext).
What it says:
- Model HSTAR: depth-averaged shallow-water equations on a grid covering channel and floodplain; two fractions (silt, sand); secondary circulation and gravitational (bed-slope) deflection included. Floodplain is a rule: "Active channel cells are converted to vegetated floodplain cells when the depth of inundation experienced over a specified time period (Tveg) does not exceed a threshold depth (Hcr). Bank erosion converts floodplain cells to active channel." (p. 475, Numerical Modeling). 45 runs; initial straight channel 2.4 km wide x 50 km, planar bed with +-0.1 m white noise; Q 10,000 m3/s base, peaks 15,000-30,000 m3/s; 270-350 yr runs to "statistical equilibrium, indicated by a lack of temporal trend in river width, depth, and number of channel branches" (p. 476).
- Controls: "rate of floodplain development, bank erodibility, and the relative mobility of bed sediment" (p. 476). Rapid floodplain development limits bar migration and gives larger stable islands; slow floodplain development gives dynamic braiding (Figs. 3C, 3G, 3H), but floodplain rate has no statistically significant effect on W/D or branch number. "lower bank erodibility promotes lower channel width and fewer channel branches" (p. 476-477), but bank erodibility has no significant effect on W/D (E = 3 strong vs E = 10 weak banks).
- Mechanism: bedload sand is deflected downslope by gravity, suspended sand is not. Bedload fraction from van Rijn (1984, eq. 45), set by Vs/V*, ranging <5% to ~60% for Vs/V* 0.2-1.2. Coarser sand / lower slope -> more bedload -> transport away from bar tops, less vertical bar aggradation, slower floodplain conversion, wider channels and more branches. Finer sand / steeper slope -> more suspension -> vertical bar growth, floodplain conversion, "stronger topographic steering of flow, which in turn drives the formation of narrower, sinuous channels, and larger bifurcation angles, which are inherently less stable" -> fewer branches or transition to meandering (p. 477).
- Fig. 4: W/D and number of branches both increase with Vs/V* in model (r2 0.49-0.75) and data (r2 0.35-0.41).
- Discussion: "High bank sediment mobility, associated with high stream power and/or erodible bank material, favors channel widening and the development of multi-thread rivers... high bed sediment mobility favors enhanced suspension of sand and reduced gravitational deflection... favors... predominantly meandering channel forms" -- so stream power acts both ways, explaining failure of stream-power pattern thresholds for large rivers (p. 477). Jamuna exception: braided at Vs/V* 0.3-0.51; reproduced only with very slow vegetation establishment (Fig. 3H, Tveg = 50 yr, Hcr = 0.01 m).
- Nothing on aggradation (all runs are at statistical equilibrium with fixed slope S as a parameter).
Interpretation: For a 1-D model the ingredients that make this 2-D model braid are (1) bank erodibility (sets width and branch count), (2) the floodplain-building rule (sets island stability), and (3) the bedload fraction of bed material (sets downslope deflection). For a gravel bed at 1.2 tau*_c, essentially all bed material is bedload (Vs/V* >> 1), which in Nicholas' framing is the end that favors wide, multi-branch channels unless banks are strong. The bank-erodibility result ("fewer branches, narrower" with stronger banks, W/D unchanged) is a direct 2-D analog to treating bank strength as the single-thread vs braided control.

### N2. Bar-mode closure from the linear steady-bar model: m^2 = 0.17 g (b-3) B^3 i / (sqrt(Delta D50) C Q); m <= 1.5 meandering, m >= 2.5 braided; good to W/D ~100, overpredicts bars above (Crosato and Mosselman 2009) [READ]
Source: Crosato, A., and Mosselman, E. (2009), Simple physics-based predictor for the number of river bars and the transition between meandering and braiding, Water Resour. Res. 45, W03424, doi:10.1029/2008WR007242. Local PDF in ~/Dropbox/references (pdftotext). Linear theory (Struiksma et al. 1985 model), not a 2-D numerical run, but it is the bar-mode closure the Delft 2-D school (Kleinhans, Schuurman, Crosato and Saleh) uses to interpret its runs.
What it says:
- Eq. 17: characteristic width-to-depth ratio for mode m, beta_m = m pi sqrt(1 / ((b-3) f(theta0) Cf)); Eq. 18 inverts to m = (beta/pi) sqrt((b-3) f(theta0) Cf), where b = degree of nonlinearity of transport in velocity (qs ~ u^b), Cf = g/C^2, f(theta0) = 1.7 sqrt(theta0) (with E = 0.5 in their eq. 7, Struiksma and Crosato 1989).
- Eq. 19 (uniform flow, Chezy): m^2 = 0.17 g (b - 3) B^3 i / ( sqrt(Delta D50) C Q_W ), with B width, i slope, C Chezy, Q_W discharge, Delta relative submerged density. Assumes "meandering is characterized by at most one bar per cross section (bar mode m <= 1.5) and braiding by at least two bars (bar mode m >= 2.5)"; transition 1.5 < m < 2.5 (para 8).
- "Application to real rivers showed that braiding starts at width-to-depth ratios of approximately 50" (para 9). Good for W/D up to 100; "The performance of the method deteriorated at width-to-depth ratios larger than 100, for which the computed number of bars significantly exceeded the observed one. This can be ascribed to the linearity of the model. Nonlinear terms would have the effect of reducing the number of bars, as multiple bars tend to merge [Fujita, 1989]. Width-to-depth ratios on the order of thousand pertain to anabranched rather than braided rivers." (para 10).
- The model is for steady (non-migrating) bars, argued more relevant than free migrating bars for real rivers with irregular banks (para 7).
Interpretation: Eq. 19 is a closed algebraic predictor in exactly FluvTree's variables (B, i, Q, D50, C, and the transport exponent b; for MPM-type transport near threshold b is large, which raises m). Because m scales as B^(3/2), a 1-D model that sets B by a width law can evaluate m each step as a diagnostic of whether its single-thread assumption is self-consistent (m < 1.5) or whether the reach "should" be braided (m > 2.5). It is linear theory: it says when bars form, not what width a braided belt takes.

### N3. 2-D models over-incise and over-braid with physically correct bed-slope effect; the fix (bed-slope parameter 10-100x too high) makes morphology plausible but transport wrong; incision is grid-size dependent (Baar et al. 2019) [READ]
Source: Baar, A. W., Boechat Albernaz, M., van Dijk, W. M., and Kleinhans, M. G. (2019), Critical dependence of morphodynamic models of fluvial and tidal systems on empirical downslope sediment transport, Nature Communications 10, 4903, doi:10.1038/s41467-019-12753-x. Full PDF downloaded from nature.com (open access).
What it says:
- Abstract: "many existing morphodynamic models predict unrealistically high channel incision, which is often dampened by increased gravity-driven sediment transport on side-slopes by up to two orders of magnitude too high... it is impossible to calibrate a model on both sediment transport magnitude and morphology."
- Intro: experiments show "a physically realistic value for the slope parameter is in the order of one and a realistic calibration range is within a factor of two"; models use up to 100x. Rivers and estuaries (erosion-deposition in balance) "have the tendency to overpredict channel depth and number of channels and required very high slope effects up to a factor of 100"; depositional deltas used the default. Literature inventory: only 13 of 68 model studies (19%) discussed the need to raise the slope effect (Fig. 1).
- Two parameterizations: Ikeda (alpha_I, adds a transverse flux, so also raises total flux) and Koch and Flokstra (alpha_K, rotates the vector; alpha_K roughly inverse of alpha_I); defaults order 1 (Fig. 2).
- Results: "All five models... generally showed deep incision and steep morphology with physically correct slope effects, leading to deep and narrow channels, a higher number of channels, and shorter bars than typically observed in nature. Increasing the bed slope effect resulted in wider and shallower channels, longer bars, a smaller braiding index, and fewer bifurcations" (Results, first paragraph). Braided river model = Brahmaputra-sized sand-bed, 3.2 km x 80 km braidplain, same as Schuurman et al. (2013). EH with alpha_K = 0.7 looks like EH with alpha_I = 1 but has 7x larger transverse flux; VR needs ~100x larger slope effect to match EH bed slopes (Fig. 4).
- Mechanism (Results, Imbalance section): width-to-depth ratio decides whether flat-bed perturbations grow; nonlinearity of transport in shear stress makes deeper channels capture disproportionate capacity; "This positive feedback is strongest near the critical flow velocity for sediment motion, where the non-linearity of sediment transport is largest"; the main negative feedback is gravitational deflection. "Wider and shallower channels tend to incise more, so that larger bed slope effects are needed".
- Grid dependence (Fig. 5): "equilibrium channel depth increases with decreasing grid size in models with a low transverse slope effect"; with large enough slope effect no trend with grid size; braided EH model transitions near alpha_I = 3. Discussion: "The flow seems to prefer flowing through as few grid cells as possible... results in an unrealistically deep channel at equilibrium... deep channels are effectively unable to migrate sideways." Angular bends "observed in many models... are also explained by grid size-dependent incision... The channels follow the grid configuration." Adding coarse fractions "does not solve the problem of severe incision but can mask it by resulting in a non-erodible bed layer".
- Braiding index decreases with slope effect for both transport laws; EH runs below Crosato and Mosselman (2009) predictor, KF runs close to it (Fig. 7b).
- Depositional (delta) models give natural-looking bars at default slope effect "since deposition does not depend on the non-linearity of sediment transport that carves out channels"; raising slope effect there "would quickly lead to a diffuse morphology" (Discussion).
- Starting from measured bathymetry does not help: "morphological models cannot produce more than one equilibrium morphology based on the initial conditions" (Discussion, Western Scheldt).
- Limits: alpha_I > 5 or alpha_K < 0.5 are outside experimental range.
Interpretation: (1) In 2-D, the braiding index and channel depth are not predictions independent of a tuning knob; a 1-D closure fitted to 2-D model braiding indices inherits that knob. (2) The finding that aggrading (depositional) settings need no extra slope effect, while balanced/erosional ones do, is relevant to FluvTree's aggradation question: under net deposition the channel-carving instability is weaker in the model. (3) Their point that nonlinearity is greatest near threshold is directly relevant to a gravel channel at 1.2 tau*_c: such a channel sits where incision-into-threads feedback is strongest.

### N4. Delft3D braided sand-bed river: braids readily in a wide straight braidplain, but goes static in the long run; bed-slope alpha in the literature range changes channel depth by >10 m and active braiding index 2.4 to 3.5; active width settles at 20-30% (Schuurman, Kleinhans and Marra 2013) [READ, as thesis Chapter 2]
Source: Schuurman, F., Kleinhans, M. G., and Marra, W. A. (2013), Physics-based modeling of large braided sand-bed rivers: Bar pattern formation, dynamics, and sensitivity, J. Geophys. Res. Earth Surf. 118(4), 2509-2527, doi:10.1002/2013JF002896. READ as Chapter 2 ("Based on" the JGR paper) of Schuurman, F. (2015), Bar and channel evolution in meandering and braiding rivers using physics-based modeling, PhD thesis, Utrecht University, hdl:1874/311110; PDF fetched via the DSpace REST API https://dspace.library.uu.nl/server/api/core/bitstreams/c75c40cc-301d-44dd-b353-77b3b87c28de/content (the HTML landing page is a JS app and WebFetch got 403). Thesis page numbers below.
What it says:
- Model (Sec. 2.2): Delft3D 2DH, spiral-flow parameterization, EH total load default (eq. 2.4, q ~ U^5), MPM and Van Rijn in sensitivity. Bed-slope effect eqs. 2.14-2.16: q_y = q sin(phi_tau) - f(theta) dz_b/dy, f(theta) = 1/(alpha theta^beta), alpha default 0.7 (range tested 0.35-1.5), beta = 0.5. "In one extreme case (not shown), we used alpha = 0, an infinitely large bed slope effect, and found that no bars developed and the longitudinal bed slope declined" (p. 24). Bank erosion: "a dry grid cell erodes when incision occurs in a neighboring wet grid cell... 50% of the incision in the wet cell was shared with the dry cells" (p. 24).
- Set-up (Tables 2.1-2.2): Q 20,000 or 40,000 m3/s constant; braidplain 3200 or 6400 m, 80 km long, S = 9.3e-5, D50 = 0.2 mm, grid 200 x 80 m, MorFac 25, initial Shields 1.6-2.4. Perturbation: 1 cm bed noise and 0.5% inflow redistribution. Requirements for braiding cited (p. 17): "the key requirements for development of a braided river are a movable bed and a sufficiently wide braidplain"; discharge variation not needed (flume evidence).
- Results (Sec. 2.4.2, p. 34-37): "A higher width-depth ratio resulted in a higher braiding intensity." ABI in first months equals Crosato and Mosselman (2009) predictor (8, 6, 16), then "after about 5 months the ABI had decreased by about a factor of two" by incision of main channels, bifurcation instability, filling of minor channels and bar merging. Run 3: TBI 3, ABI 2 after 20 months. Bar height, bar length and active width depend only on specific discharge. Deep channels 20-30 m deep with scour holes 40-50 m (initial depth 8.6 m). "The active channel width in Run 3, based on sediment transport, was initially about half of the entire channel width and after about 8 months started decreasing to a more or less constant 20 to 30% after about 20 months." Active width defined (eq. 2.19) as % of braidplain width with transport above cross-section mean.
- Sensitivity (Sec. 2.4.4, p. 40-42): marginal to MorFac (1-100), initial noise, inflow noise. Transport law: "MPM and Van Rijn resulted in active channel widths of about 30%, whereas for EH this was only 20%", attributed to EH's n = 5. Bed slope: "After 25 months, the difference in channel depth between alpha = 0.35 and alpha = 1.5 exceeded 10 m, and the difference in active channel width exceeded 10%... ABI was 3.5 for alpha = 1.5, and 2.4 for alpha = 0.35." Strong slope effect gives wide, smooth bars, wide shallow channels, suppresses cross-bar channels.
- Numerical artifacts: Fig. 2.14 caption: "Straight laterally-directed channels with only one grid cell width were formed, initiated as cross-bar channels" after 70 months. Discussion (p. 43-46) claims grid independence for larger bars ("results not shown"). Stage 3: "bars ceased migrating and hardly changed, regardless of the presence of an erodible floodplain... The slow deepening of channels and growing of bars in stage 3 never ceased entirely" (run-away). Blamed on simplistic bank erosion and lack of upstream boundary dynamics; hydrograph runs reactivated bars only temporarily ("bars simply increase height up to the flood water surface after which the entire pattern becomes static again").
- Sec. 2.5.2: roughness, bed-slope and transport law "have similar effects on channel depth and width and bar height and width, so that unraveling their individual effects from data will be difficult." "most, if not all, morphological model results published until now are subject to much greater uncertainty or bias than hitherto supposed."
- No aggradation experiments (constant Q, sediment inflow equals local capacity, "This prevents erosion or deposition at the upstream boundary", p. 22).
Interpretation: (1) An active width fraction of ~20-30% of the braidplain (and ~1/2 of the bed-level-defined channels being inactive) is a number a 1-D braided-belt closure could use, but it is transport-law and alpha dependent (20% EH vs 30% MPM). (2) Note that Schuurman et al. (2013) report grid independence (not shown) while Baar et al. (2019, N3) on the same braided set-up show grid-dependent depth at low slope effect; these disagree and Baar is the later, explicit test. (3) The 2-D model has no inherent tendency to stay dynamic; persistence of braiding needs bank erosion and upstream forcing, i.e., braiding "intensity" in such models is partly a boundary-condition product.

### N5. Fixed (non-erodible) walls vs erodible floodplain change braided statistics only modestly but give ~6 m extra incision along the walls; hydrograph vs constant Q gives the same statistics (ABI ~2.5, active width 20-30%) (Schuurman, Kleinhans and Middelkoop 2016) [READ, as thesis Chapter 5]
Source: Schuurman, F., Kleinhans, M. G., and Middelkoop, H. (2016), Network response to disturbances in large sand-bed braided rivers, Earth Surf. Dynam. 4, 25-45, doi:10.5194/esurf-4-25-2016 (citation verified from the downloaded ESurf PDF header; final abstract matches the thesis chapter). Body READ as Chapter 5 of the Schuurman (2015) thesis (titled there 'Network response to internal and external perturbations...'); the quoted numbers are from the thesis chapter, not checked against the final paper's text.
What it says:
- Delft3D 3-D (sigma grid, 7 layers), 3200 m x 80 km, Q = 40,000 m3/s, S = 9.3e-5, D50 0.2 mm, grid 50 x 20 m, EH (Table 5.1).
- Sec. 5.3.2: "With a constant discharge of 40,000 m3/s, the time to reach a dynamic equilibrium reduced to around 13 months. From that moment, the network statistics were similar to the year-average equilibrium statistics reached after three years in the runs with variable discharge: an ABI of around 2.5, an active channel width of around 20-30% and a bar height of around 30 m."
- Sec. 5.3.3: "the reach-averaged bed level along the non-erodible channel walls of Run 1 was clearly lower than in Run 2... On average, the incision along the non-erodible walls was around 6 m deeper than with erodible floodplains." With erodible floodplains "the ABI was higher... and the active channel width and bar height were lower"; floodplain erosion ~300 m in 16 months (~7% per yr braidplain widening). "Overall, the lateral confinement of the river by non-erodible walls had a relatively small effect on the bar pattern statistics."
- Abstract: perturbations propagate downstream by bifurcation instability and amplify downstream, but "the large-scale bar statistics were hardly affected."
Interpretation: For FluvTree's valley-wall cap: in this 2-D model a wall-confined braided river responds by local scour along the walls, while ABI and active-width fraction hardly change. Active width ~20-30% of the braidplain recurs across Schuurman's runs (N4, N5) but under one transport law (EH) and alpha; it is a model-specific number.

### N6. 2-D Delft3D gravel river (Allier-like): bare floodplain always braids, even at constant sub-bankfull Q; floodplain vegetation roughness alone turns it toward a single meandering thread; overbank flow raises braiding degree (Saleh and Crosato 2008, conference precursor of Crosato and Saleh 2011) [READ precursor; 2011 ESPL paper NOT READ]
Source: Samir Saleh, M., and Crosato, A. (2008), Effects of riparian and floodplain vegetation on river patterns and flow dynamics, 4th ECRR Conference on River Restoration, Venice, 16-21 June 2008, 8 pp. PDF: https://repository.tudelft.nl/file/File_759a342f-9551-40ed-84f6-98e64d81d026 . The journal version, Crosato, A., and Saleh, M. S. (2011), Numerical study on the effects of floodplain vegetation on river planform style, ESPL 36(6), 711-720, doi:10.1002/esp.2088, was NOT READ (closed; only a search-engine summary seen, which matches the conference paper's findings).
What it says (2008 paper):
- Model: Delft3D 2-D with bed-slope and spiral-flow corrections (Struiksma et al. 1985). "Bank erosion is treated in a simplified way: the model assigns a part of the erosion occurring inside the wet cells that are located at the margin of the water flow to their adjacent dry cells... weighted by a coefficient having the same value in the entire model domain." Vegetation via Baptist roughness (cylinders), colonization of cells dry at 200 m3/s. Vegetation does NOT change soil erodibility in the model.
- Setting (Table 1): Allier at Moulins, gravel D50 = 5 mm, bankfull width 65 m, corridor 1000 m, slope 8.33e-4, depth 2 m, C = 50. Domain 1 km x 6.5 km, 10 m cells in center, start from straight uniform channel; ~10 yr runs, short versus the estimated 150 yr morphological time scale ("could reproduce only incipient large-scale river morphological changes").
- Results (Sec. 4): no vegetation -> "clearly braided with the formation of several bars"; low-density pioneer vegetation (4.5 stems/m2) -> transition, "clear meanders are detectable but at certain locations the flow splits"; grass (100 stems/m2) -> "incipient meandering character". Mechanism: "The higher roughness caused by the presence of plants increased the flow concentration and the bed shear stresses in the main channel, which resulted in lower width-to-depth ratios and reduced number of bars." Constant Q = 200 m3/s (below bankfull) also braided, "but in this case the braiding degree was lower than when overbank flows occurred".
Interpretation: In this 2-D gravel set-up the default with erodible, unvegetated banks is braiding; single-thread behavior had to be produced by a floodplain process (here vegetation roughness, with bank erodibility held fixed). This parallels Nicholas (2013, N1). For FluvTree the analog is that a gravel river with erodible non-cohesive banks and no floodplain-building process "wants" to braid; single-thread stability needs a bank- or floodplain-strength term. Ten-year runs on a 150-yr time scale are incipient-pattern results, not equilibria.

### N7. Gravel braided river (Rees, NZ) event-scale Delft3D test: without any bank-erosion routine channels over-deepen and stay straight; bed-slope effect off gives ~20% more change and deeper elongated scour; MorFac >= 10 damps change in unsteady runs; braiding intensity 6.4 predicted vs 6.8 observed (Williams et al. 2016) [READ]
Source: Williams, R. D., Measures, R., Hicks, D. M., and Brasington, J. (2016), Assessment of a numerical model to reproduce event-scale erosion and deposition distributions in a braided river, Water Resour. Res. 52(8), 6621-6642, doi:10.1002/2015WR018491. Full text read as Europe PMC XML (PMC5042110).
What it says:
- Reach: Rees River, 2.5 km braided gravel reach, longitudinal bed slope 0.005; single 227 m3/s event; Delft3D 2DH with graded sediment (Hirano active layer), Gaeuman et al. bedload, helical flow, curvilinear grid, Delta x = 3 m. Upstream sediment input = local capacity ("assumes transport-limited conditions").
- Bank erosion (Sec. 3.1.5, 4.1.2): "The simulation with no bank erosion was characterized by much deeper scour relative to the other simulations... Moreover, channels did not erode laterally, resulting in relatively straight channels." Both the ThetSD (share wet-cell erosion with dry neighbors) and repose (critical slope 0.1-0.3) routines "were effective at preventing the channel over-deepening which prevailed without any bank erosion routine." Predictions more sensitive to repose angle than to ThetSD fraction; steeper critical slope lowered sinuosity of evolving channels. "A fundamental improvement to numerical bank erosion schemes would be to make them independent of grid resolution and orientation... bank height is similar or less than grid cell resolution, meaning that bank slope is not well represented by the model grid."
- Bed slope (exp. 4b): "The simulation with no bed slope effects resulted in greater morphological change and deeper, more longitudinally elongated scour"; Table 2: no slope effect +20% erosion and deposition vs baseline; Talmon et al. vs Bagnold-Ikeda within ~2%.
- MorFac (exp. 6, Table 2): MorFac 10 and 20 reduced volumes of change by ~20% and ~50% because compressing the hydrograph steepens limbs; "more sensitive to MorFac than has been reported elsewhere".
- Calibrated model (Table 4): braiding intensity observed 6.8, predicted 6.4; confluence node density 91 vs 83 km^-2.
- Discussion: sediment budget "likely strongly influenced by sediment supply at the upstream boundary"; "Longer term simulation may, however, need to use an upstream boundary condition where bed level is not fixed and sediment input is not equal to the flow's local sediment transport capacity." (i.e., aggradation/supply experiments not done.)
Interpretation: For gravel braiding in 2-D the bank-erosion closure is not optional: without it the model makes deep, straight, immobile single channels (the Baar et al. 2019 artifact in another guise). Event-scale only; no aggradation result.

### N8. Gravel-bed braided Delft3D (Waimakariri-like, fixed banks, S = 0.005): wider grain-size distribution raises braiding index and shortens/lowers bars; uniform sediment under partial mobility gives bars too long and too high; bed-slope coefficient change of +-0.1 in the exponent shifts braiding index by 23-35%; constant formative Q (BI 12) beats the real hydrograph (BI 8) against observed BI 10.7 (Singh et al. 2017) [READ, accepted manuscript]
Source: Singh, U., Crosato, A., Giri, S., and Hicks, M. (2017), Sediment heterogeneity and mobility in the morphodynamic modelling of gravel-bed braided rivers, Advances in Water Resources 104, 127-144, doi:10.1016/j.advwatres.2017.02.005. Accepted manuscript from TU Delft repository https://repository.tudelft.nl/file/File_6b4d17ad-ae7f-4974-b7c0-665de8b751af (page numbers are manuscript pages).
What it says:
- Set-up (Sec. 2.1 model set-up): 15 km x 900 m straight channel, FIXED banks, S = 0.005, grid 10 m x 20 m, Delft3D 2DH with spiral-flow parameterization, wet-dry margin erosion; graded MPM with Parker hiding (eq. 1-2), Hirano active layer (eq. 3-4); bed-slope f_i = A_sh theta_i^B_sh (D50,i/h)^C_sh (D50/D50,i)^D_sh (eq. 7) with A_sh = 9, B_sh = 0.5, C_sh = 0.3, D_sh = 0. Q = 700 m3/s constant ("formative", chosen by best fit to river morphology); equilibrium sediment feed at inlet. Waimakariri observed BI ~10 (5-18), bar amplitude 1.8 m reach average (1.54 m quoted for sub-reach), D50 25.4 mm, poorly sorted.
- Equilibrium defined as constant braiding index; runs 10 yr (full mobility) or longer (partial).
- Bed slope (Sec. 7, sensitivity): "higher values of Csh, producing relatively larger bed slope effects, developed larger and deeper channels, lower braiding index, and higher bars... Increasing the Csh value from 0.3 to 0.4 decreased the braiding index up to 23% and increased the bar amplitude up to 23%... Reducing the value of Csh from 0.3 to 0.2 increased the braiding index up to 35% and decreased the bar amplitude up to 19%." They note the bar-height trend is opposite to Schuurman et al. (2013).
- Discharge: variable hydrograph BI = 8 and bar amplitude 4 m vs constant 700 m3/s BI = 12 and 1.9 m; measured BI 10.7, 1.54 m. Attributed to MPM used outside its Shields range (theta reaching 0.5 at peaks).
- Conclusions: "Larger sediment heterogeneity resulted in increased braiding indices... as well as reduced bar size"; "uniform sediment cannot be an acceptable assumption to study the long-term response of natural gravel-bed braided rivers, because these rivers are generally characterized by partial sediment mobility. In this case, uniform sediment is found to produce an unrealistic bed topography, characterized by bars that are too long and too high".
- No aggradation scenario (equilibrium feed, fixed banks).
Interpretation: For a gravel river near threshold (FluvTree's 1.2 tau*_c) this is the closest 2-D analog: partial mobility, and the authors find that the braided geometry depends on sorting and the slope-effect exponent at the tens-of-percent level. Their "formative constant discharge" outperforming a full hydrograph is a 2-D argument for FluvTree's single representative flow, conditional on the transport law.

### N9. Javernick, Redolfi and Bertoldi: Delft3D against a braided flume (1 mm sand, 1% slope, 24 m x 1.6 m); 75% inundation accuracy, 71% incipient-motion accuracy (EGU 2017 abstract; journal paper Javernick et al. 2018 AWR 115, 207-218 NOT READ) [ABSTRACT ONLY]
Source: Javernick, L., Redolfi, M., and Bertoldi, W. (2017), Numerical model calibration with the use of an observed sediment mobility mapping technique, Geophys. Res. Abstr. 19, EGU2017-7435 (PDF https://meetingorganizer.copernicus.org/EGU2017/EGU2017-7435.pdf). Journal version (Adv. Water Resour. 115, 207-218, 2018) NOT READ; Trento IRIS page (https://iris.unitn.it/handle/11572/207526) gave no bitstream link.
What it says: fixed-bed hydraulic test of Delft3D on SfM topography of a flume braided river; "75% inundation accuracy with a 71% incipient motion accuracy"; errors ascribed to ~1 cm depths and 2 mm elevation errors.
Interpretation: A hydraulics/mobility test, not morphodynamics; no bearing on stability or aggradation. Javernick et al. (2016, RRA) Rees calibration NOT READ.

### N10. Multi-century 2-D braided-river runs perturbed by more sediment supply, climate (discharge), dams: width adjustment is "a dominant mode of river response"; where width is constrained, vertical change is amplified (Vahidi, Nicholas et al. 2023, EGU abstract) [ABSTRACT ONLY, via WebFetch summary]
Source: Vahidi, E., Nicholas, A., Bennett, G., Ashworth, P. J., et al. (2023), Morphodynamics of braided rivers under environmental change: controls on the evolution of channel flood conveyance capacity, EGU General Assembly 2023, EGU23-7339, https://meetingorganizer.copernicus.org/EGU23/EGU23-7339.html . Read through WebFetch, which summarized and quoted short phrases only (did not return the verbatim abstract); treat details as second-hand.
What it says (as relayed): 2-D physically based morphodynamic model (not named) run to equilibrium, then perturbed (climate change, increased hillslope sediment delivery, dam construction), varying valley confinement, flood regime, vegetation. Width adjustment is "a dominant mode of river response to environmental change"; rivers accommodate higher discharge mainly by widening total flow width; where width adjustment is constrained, floodwater concentrates in a narrower belt, which amplifies vertical change and can create laterally stable channel nodes; flood duration matters, not only magnitude and frequency.
Interpretation: This is the only 2-D source found so far that explicitly runs supply-increase (aggradation-type) perturbations on braided rivers. The confinement result (narrower belt -> more vertical change) is the 2-D counterpart of FluvTree's valley-wall cap. Look for the journal paper.

### N11. KEY AGGRADATION RESULT. Gravel 2-D Delft3D (Arc River-like, erodible corridor): feed >= capacity -> aggradation + widening + braiding, braid belt keeps widening at a slowing rate and slope steepens 0.6% -> ~0.7%; feed < capacity (or none) -> incised single thread of similar width regardless of start width; active width of the braided case converges regardless of initial width, braid-belt extent does not (Paudel et al. 2022) [READ]
Source: Paudel, S., Singh, U., Crosato, A., and Franca, M. J. (2022), Effects of initial and boundary conditions on gravel-bed river morphology, Advances in Water Resources 166, 104256, doi:10.1016/j.advwatres.2022.104256. Final published version via TU Delft green OA: https://repository.tudelft.nl/file/File_40f00d49-aba8-4137-a658-85540d9a573b (record uuid:c4fa24c1-8fbf-448a-9bc1-d83186d2517c). Cites Wickert et al. (2013) among supply-controls-planform works.
What it says:
- Model (Sec. 2.2): Delft3D 2DH; corridor 1500 m long (+1000 m buffers each end), 300-400 m wide, initial slope 0.6%, uniform cobbles D50 = 8 cm (or graded, Hirano + Parker hiding); grid 5 m x 2.5 m; trapezoidal 6 m deep initial channel, bottom width 10, 30, 60 or 100 m; Wong-Parker (2006) bedload, q_s = 4.93 sqrt(Delta g D50^3) (theta - 0.047)^1.6 (eq. 1); Bagnold longitudinal and Ikeda transverse slope effect q_n = |q_s| A_bn sqrt(theta_cr/theta) dz_b/dn (eq. 2); spiral flow Struiksma et al. (1985); bank erosion by wet-dry cell redistribution with coefficient 0.8, threshold depth 10 cm; Manning n = 0.045 (C 20-30); MorFac 5; runs 70-100 "computational days" (not mapped to real time).
- Feed scenarios (Table 3, final width): no feed, uniform: final wet width 55.5, 54.0, 48.4, 49.6 m from starts 10, 30, 60, 100 m, all single thread (Arc River actual width 50 m). Feed 265 kg/s of finer 2 cm sediment (below capacity): 65.3, 68.4, 61.8 m, single thread. Feed 265 kg/s same 8 cm size (above capacity): braid belt 241.6 (start 10 m, with overbank flow and avulsions), 159.4, 172.8, 204.3 m, braided. Equilibrium feed: 133.9, 155.6, 196.9 m, braided.
- Sec. 4.2: feed above downstream capacity -> "the channels widened significantly, with high bed aggradation leading to a braided planform"; finer feed below capacity -> "much narrower single-thread incised channels". "If the sediment input is larger than the average transport capacity of the flow, the channels remain always in the aggradation/widening phase, with narrower channels experiencing more relative width and bed level changes... The amount of relative aggradation and widening increases with sediment input."
- Sec. 5.1: "if the sediment input was larger than the carrying capacity of the flow, the system remained braided and continued widening, but at an increasingly slower rate. Ideally, in the long run sediment mobility would reach the threshold value and channel widening would stop (Kleinhans et al., 2015b; Limaye, 2020)." "sediment supply seems to be dominant factor for the final river planform." Starting narrow (below bar-forming W/D): rapid bank erosion, widening and aggradation from bank-derived sediment, then alternate bars at critical W/D, then multiple bars and braiding.
- Sec. 5.2: braid-belt extent depends on initial width and feed (larger feed -> wider belt, more so for narrow starts); "the active width converged to a similar value for all the scenarios with the same boundary conditions, irrespective of initial conditions"; "the longitudinal slope of all our virtual channels increased from initial value of 0.6% to final values of around 0.7%"; they link active width to stream power (Bertoldi et al. 2009). Narrow starts end with higher mean bed level (bank-derived sediment).
- Sec. 5.4: for feed below capacity, "the equilibrium channel width solely depends on boundary conditions. This is also true for the active width of the braided channels... but not for their braid-belt extension, which depends on intermediate morphological evolutions."
Interpretation: This is the closest 2-D analog to FluvTree's aggradation question. In this model, supply above capacity produces (1) aggradation, (2) slope increase, (3) braiding, (4) a braid belt that keeps widening with no stated end in the run, and (5) an active width that is set by boundary conditions (Q, slope/stream power) and not by history. For a 1-D closure that suggests: active (transporting) width = f(Q, S, D) as a state function; total belt width = a history variable that grows under aggradation. The single-thread case (feed < capacity) reaching ~the same width from all starts supports an equilibrium width law for the single-thread branch. Caveat: run length is short and not mapped to real time; one grain size; one bank-erosion coefficient.

### N12. Upper Yellow River Delft3D: higher peak Q raises braiding index (2.6, 3.5, 4.5 for peaks 2000, 3000, 4000 m3/s) and widens the braidplain mainly by floodplain chute channels, not bank erosion; 0.5-1.0 m deposited on floodplains; best-fit bed-slope alpha = 0.2, several times below usual values (Schuurman et al. 2018) [READ]
Source: Schuurman, F., Ta, W., Post, S., Sokolewicz, M., Busnelli, M., and Kleinhans, M. G. (2018), Response of braiding channel morphodynamics to peak discharge changes in the Upper Yellow River, ESPL 43(8), 1648-1662, doi:10.1002/esp.4344. Publisher PDF from Utrecht repository (hdl 1874/412298, bitstream f3ae6f49-230e-49e5-afae-01bd71b54e75).
What it says:
- Field context (Study area): over past decades "the channel width about halved, the BI decreased, and major aggradation occurred in the main channel", simultaneous with declining discharge (irrigation, dams).
- Model: Delft3D, EH-type transport, D50 = 110 um, upstream sediment = local capacity, bank erosion: "The amount of erosion in the neighbouring wet cell was fully transferred to dry grid cell to stimulate bank erosion and lateral channel shift." Even so: "In the simulations started from 1999, the amount of bank erosion and lateral channel shift of the main channel appeared to be relatively small. This outcome is in contrast to the severe bank erosion and lateral channel shift as shown by aerial photographs".
- Bed slope: "The value of alpha had a large effect on the bar pattern, with many small bars in the case of a large alpha and fewer, larger bars in the case of a small alpha"; observed BI 1.5-2 best matched with alpha 0.1-0.2 (alpha = 0.2 chosen), "several times smaller than commonly applied values of alpha, such as 0.7... and 1.7"; justified as compensation for a boosted spiral-flow intensity (Es = 2.0) used "to stimulate bank erosion and lateral channel migration". "the width-depth ratio is determined by a balance between bank erosion and floodplain accretion".
- Scenarios: BI after 20 yr ~2.6, 3.5, 4.5 for peaks 2000, 3000, 4000 m3/s; with 4000 m3/s "about 0.5-1.0 m of sediment was deposited on top of the floodplains during high discharge".
- Conclusions: "the formation of new channel branches in the floodplains as the primary process following the increase of peak discharge... channel widening by bank erosion was found to be a minor process... higher peak discharges increased the braiding intensity"; "ongoing channel dynamics were achieved by boosting both the spiral flow and the bed slope effect... It also demonstrates the need for physics-based methods for bank erosion modelling."
Interpretation: Two points for FluvTree. (1) In 2-D, braidplain widening under larger floods proceeds by overbank chute incision, a process a 1-D bank-erosion law does not represent; Paudel et al. (2022, N11) also found the widest braid belt only where aggradation caused overbank flow and chute excavation. (2) The field record here pairs aggradation with narrowing and fewer threads under falling discharge, i.e., aggradation alone does not imply widening when Q falls.

### N13. What makes a 2-D model hold a single thread: bar-floodplain conversion ("inner bank push"); without it, Delft3D widens and chute-cuts; "braiding occurs without floodplain formation" (Schuurman, Shimizu, Iwasaki and Kleinhans; thesis Chapter 4, 2015) [READ, thesis chapter; journal version NOT READ]
Source: Schuurman (2015) thesis (as N4), Chapter 4, "Dynamic meandering in response to upstream perturbations and floodplain formation", based on Schuurman, F., Shimizu, Y., Iwasaki, T., and Kleinhans, M. G., then "Submitted to Geomorphology" (journal citation NOT verified; I believe it appeared in Geomorphology in 2016, from memory, UNVERIFIED).
What it says:
- Three models: Delft3D (rectangular grid; bank erosion = incision of the wet cell "equally divided over both grid cells"; no explicit bar-floodplain conversion, optional Baptist vegetation roughness for cells < 2 m deep), Nays2D (adaptive moving grid; bank erosion when angle of repose exceeded, cohesive bank thickness sets retreat, failed material protects toe; bar-floodplain conversion when depth < 0.8 m removes cells from domain; minimum width W_min = 100 m imposed "to increase stability"), and a 1-D Ikeda-Parker model with E = k u_b, k = 1e-4 (eq. 4.16), in which floodplain conversion equals opposite-bank erosion by definition (Sec. 4.2.4).
- Abstract: "For high-sinuosity meandering, bar-floodplain conversion is required that prevents chute-cutoffs and enhances flow asymmetry, whilst meandering with chute-cutoffs requires merely weak floodplain formation, and braiding occurs without floodplain formation."
- Sec. 4.4.5: turning off bar-floodplain conversion in Nays2D gave "a low-sinuosity meandering channel... instead of the usual high-sinuosity meanders". Delft3D vegetation roughness alone "did not result in high-sinuosity meandering"; "channel widening followed by chute-cutoffs precludes high-sinuosity meandering" (Sec. 4.5.3).
- Sec. 4.5.3: "bars alone (the bar push) and bank erosion (bank pull) were found to cause insufficient redirection of flow... Addition of something like 'inner bank push', which represents the conversion of inner-bend bars into floodplain, was necessary". Balance of bank erosion and bar-floodplain conversion "is hard-coded in the IP-type models".
Interpretation: In 2-D, a stable single thread is not the default; it needs an explicit closure that converts bar to floodplain at a rate matching bank erosion (the same balance that a 1-D width law asserts implicitly). With bank erosion but no floodplain building, models widen and multiply threads. For FluvTree the corresponding 1-D statement is that the width law encodes the erosion-accretion balance; braiding corresponds to the regime where accretion (floodplain building) cannot keep pace.

### N14. (Outside the 2-D-model slice, but a direct 1-D closure) Single-thread bankfull width W_bf (Parker et al. 2007) predicts the ACTIVE width of braided gravel rivers; braiding needs corridor width >~2.5-3 W_bf; wetted/active width ratio >1.5, mostly >2, up to ~8 (Bertoldi, Ashmore and Barlow 2026) [READ]
Source: Bertoldi, W., Ashmore, P., and Barlow, V. (2026), Predicting the (active) width of gravel-bed braided rivers, ESPL 51, e70364, doi:10.1002/esp.70364. Open-access PDF from Trento IRIS: https://iris.unitn.it/retrieve/37082551-57ff-4c48-ab5d-4c4972a42c90/Bertoldi2026_ESPL_Predicting-active-width.pdf . Flume compilation (Trento, slope 0.01, d 1 mm, variable flume width) plus Canterbury (NZ) historic reach widths; no numerical model.
What it says:
- Eq. 1 (Parker et al. 2007 form as used): W_bf = 4.63 Q^0.4667 / (g^0.2333 d50^0.1667); slope-independent, weak grain-size dependence. Eq. 2: dimensionless stream power omega = Q S / (W_w sqrt(g Delta d50^3)).
- Abstract: "active width does not depend on the available river corridor space and the width estimators align closely with active width measurements... active width is typically 15% to 40% of the wetted width suggesting that a minimum corridor width about three times W_bf is necessary to sustain a braided morphology". Canterbury: braided reaches > 3 W_bf, wandering ~2 W_bf, single thread ~W_bf.
- Results: in flumes, wetted width tracked flume width until flume width exceeded W_bf; active width "increased only up to a value approximately corresponding to the single-thread bankfull" width. "experimental braided rivers invariably have a wetted width/active width ratio larger than 1.5, with most points larger than 2, up to about 8 for very low values of the dimensionless stream power"; "a minimum normalized flume width of approximately 2.5 is needed to allow for the formation of a braided river."
- Canterbury reaches that changed braided -> wandering went from median W/W_bf 6.4 to 2.7; wandering -> single thread 3.5 to 0.8.
Interpretation: This pairs with Paudel et al. (2022, N11: active width set by boundary conditions, belt width history-dependent) and Schuurman et al. (2013/2016, N4/N5: active width 20-30% of braidplain in 2-D). A 1-D braided-belt closure consistent with all three: active (transport) width = single-thread width law W_bf(Q, D); total belt width W_belt >= ~2.5-3 W_bf is a separate state variable bounded by the valley; braiding is permitted when available width exceeds ~2.5-3 W_bf. Note this is a confinement criterion, not a slope or stream-power threshold; it does not say what drives the belt to widen (N11 and N12 say aggradation and overbank chutes do).

### N15. Stecca et al. 2023: calibrated numerical model of exotic-vegetation encroachment; on the regulated Waitaki "vegetal encroachment induced a transition toward a single channel pattern", the unregulated Waimakariri "remained braided"; regulation "helped the growth of exotic weed" but was not the cause (Stecca, Hicks, Measures and Henderson 2023) [EDITOR SUMMARY ONLY, paper NOT READ]
Source: Stecca, G., Hicks, D. M., Measures, R., and Henderson, R. (2023), Numerical modeling prediction of vegetation trajectories under different flow regimes in New Zealand braided rivers, JGR Earth Surface 128, e2023JF007397, doi:10.1029/2023JF007397. Read only the Eos editor highlight (https://eos.org/editor-highlights/modeling-braided-rivers-in-presence-of-exotic-weeds-and-dams) via WebFetch; Wiley PDF blocked (returns HTML). Model dimensionality not stated in the highlight.
Interpretation: Same direction as N1, N6, N13: vegetation on bars/islands pushes a braided model toward a single thread.

#### Synthesis of the 2-D sub-search (Interpretation, for FluvTree; each point traces to the findings above)
1. What a 2-D model needs to braid: a mobile bed, a wide enough corridor (W/D above the bar-mode threshold; braiding from W/D ~50 in Crosato and Mosselman 2009, N2), small perturbations, and bank erosion that is not offset by floodplain building (N1, N4, N6, N13). Braiding is the default for unvegetated, non-cohesive, erodible banks (N6, N13).
2. What holds a single thread in 2-D: an explicit floodplain-building or bank-strengthening closure, i.e., bar-to-floodplain conversion, vegetation, or lower bank erodibility (N1: stronger banks give fewer branches and narrower channels; N6: vegetation roughness alone; N13: bar-floodplain conversion is required for high-sinuosity single threads). Sediment supply below capacity also gives incised single threads of history-independent width (N11).
3. Numerical artifacts that set the answer: the transverse bed-slope coefficient changes braiding index by tens of percent and channel depth by >10 m within its literature range (N4, N8, N12); with physically correct values, rivers over-incise, over-braid and channels lock to the grid, with depth growing as cells shrink (N3); best-fit values vary by an order of magnitude between studies (alpha 0.2 in N12 vs 0.7 in N4). Without a bank-erosion routine channels over-deepen and stay straight (N7). Long runs go static and run away slowly without upstream forcing (N4). Uniform sediment under partial mobility gives bars too long and high (N8). MorFac matters for unsteady gravel runs (N7).
4. Aggradation: only N11 (Paudel et al. 2022) runs supply above capacity to a quasi-steady state in a 2-D gravel model: aggradation plus widening plus braiding, slope rising 0.6% to ~0.7%, braid belt widening at a slowing rate, active width converging to a boundary-condition value. N12 and N10 add that larger floods and supply widen belts mainly by overbank chute channels and that confinement converts width response into vertical response. Baar et al. (N3) note depositional settings do not over-incise at default slope effect.
5. Candidate 1-D closure: active width from a single-thread width law (N14, N11), belt width as a separate history variable >= ~2.5-3 x active width under braiding (N14), growing when supply exceeds capacity (N11) and capped by the valley (N5, N10); bar mode m from Crosato and Mosselman eq. 19 as a diagnostic of whether the single-thread assumption holds (N2).

#### NOT READ (2-D sub-search) (closed or blocked; listed so a restart can skip or try another route)
- Nicholas, A. P. (2013), Modelling the continuum of river channel patterns, ESPL 38, 1187-1196, doi:10.1002/esp.3431: OpenAlex and Semantic Scholar say closed; Exeter ORE returns 403/202 to WebFetch and curl.
- Nicholas, A. P., et al. (2013), Numerical simulation of bar and island morphodynamics in anabranching megarivers, JGR Earth Surf., doi:10.1002/jgrf.20132: listed green OA (Brighton), but eprints.brighton.ac.uk/11749 redirects to research.brighton.ac.uk home; Pure page has no file link; AGU full text 403; ORE handle 10871/13971 403.
- Kleinhans, M. G. (2010), Sorting out river channel patterns, PPG 34, 287-326: Utrecht DSpace item 0978ed02-... has NO file bitstream; closed elsewhere.
- Kleinhans and van den Berg (2011), ESPL 36, 721-738: Utrecht item 6e0c0010-... has NO file; closed. A Scribd copy exists (not used).
- Crosato and Saleh (2011), ESPL 36, 711-720, doi:10.1002/esp.2088: closed; 2008 conference precursor READ instead (N6).
- Jang and Shimizu (2005), J. Hydraul. Eng. 131(7), 565-575: closed (ASCE). Search-engine abstract summary only: bank erosion when bank gradient exceeds submerged angle of repose; reproduces braided features. Not entered as a finding.
- Javernick et al. (2016, RRA; 2018, AWR 115): not found open; EGU 2017 abstract only (N9).
- Yang et al. (2017), Simulating laboratory braided rivers with bed-load sediment transport, Water 9, 686 (gold OA): MDPI returns 403/Access Denied to WebFetch and curl. Yang (2014) Cardiff PhD (orca.cardiff.ac.uk/id/eprint/56986) returns an HTML page, not the PDF.
- Stecca et al. (2023) JGR: Wiley PDF blocked; Eos summary only (N15).
- Siviglia et al. (2013) GIAMT2D and Stecca et al. (2022) initial perturbations in braided systems: not located in open form.
- Schuurman et al. (2013) JGR and Schuurman and Kleinhans (2015) ESPL published versions: not read directly (Wiley blocked); read as thesis chapters (N4, and Chapter 3 not used for findings).

## Bifurcation stability (B1-B13; gathered by a sub-agent of this search, its notes merged here; its local PDFs are in the session scratchpad pdfs/ folder, not kept)

Each entry carries its own READ / SECONDARY / NOT READ tag. These are the sub-agent's readings; I have not re-checked them against the sources (the A22 recomputation in B1 is also the sub-agent's).


### B1. Symmetric bifurcation stability threshold in (Shields, aspect ratio); gravel near threshold and sand both unstable (Bolla Pittaluga, Coco and Kleinhans 2015) [READ]
Source: Bolla Pittaluga, M., Coco, G., Kleinhans, M. G. (2015), A unified framework for stability of channel bifurcations in gravel and sand fluvial systems, GRL 42, 7521-7536, doi:10.1002/2015GL065175. Full text (publisher version) from Utrecht repository https://dspace.library.uu.nl/handle/1874/322498 ; local copy scratchpad/pdfs/bpck2015.pdf.

What it says:
- Setup (Sec. 2, Fig. 1): wide rectangular channel a splits into two equal-width channels b, c (b_b = b_c = b_a/2 in the analysis); constant width and slope in each; constant Q and Qs fed upstream; fixed water-surface elevation at both downstream ends; Chezy normal flow in each branch; single formative discharge.
- Transport law, eq. (1): phi = q_s / sqrt(((rho_s-rho)/rho) g d_s^3) = n(D) (theta - theta_cr)^m. MPM: n=8, m=1.5, theta_cr=0.047. EH: n=0.05 C^2, m=2.5, theta_cr=0.
- Five nodal relations (Sec. 2): (1) Qa = Qb + Qc; (2,3) equal water level at node h_a = h_b = h_c; (4,5) Exner on the two cells of the final reach of channel a, length alpha*b_a (eqs. A4, A5), which give Qsa = Qsb + Qsc (A6) and the transverse sediment flux Qsy (A7).
- Transverse flux (eq. 2 / A9, after Ikeda et al. 1981): q_sy = q_sa [ V/sqrt(U^2+V^2) - (r/sqrt(theta_a)) d eta/dy ], V from water mass balance on the two cells, d eta/dy from the bed-elevation difference between the inlets of b and c over 0.5 b_a (A19). r "uncertain and ranges between 0.3 and 1".
- Stability threshold, eq. (3): 3/2 + 2.5/C_a + 8 alpha r/(beta_a sqrt(theta_a)) = m theta_a/(theta_a - theta_cr) + (D/n) dn/dD. LHS = perturbation of sediment fed from the node ("sediment input"); RHS = perturbation of branch transport capacity. Stable (symmetric) when LHS > RHS; unstable when LHS < RHS. Also equals the condition for appearance of multiple equilibria (App. A).
- MPM form (A22): beta_a sqrt(theta_a) = 8 alpha r [ (3/2) theta_cr/(theta_a - theta_cr) - 2.5/C_a ]^(-1). EH form (A23): beta_a sqrt(theta_a) = 8 alpha r (1 + 2.5/C_a)^(-1).
- Worked numbers (Sec. 4): gravel, theta = 1.4 theta_cr, beta = 30, C = 13, alpha r = 1: capacity side 5.25 > supply side 2.73 -> unstable; to reach marginal stability need beta = 8.8 or theta = 0.12 (2.6 theta_cr). Sand (EH), beta = 30: capacity side 2.88 independent of theta; supply side 2.1 to 1.8 for theta 0.5 to 10 -> unstable.
- Conclusion (Sec. 6): "symmetrical bifurcations in natural rivers are unstable for low Shields stresses close to the threshold for sediment motion as often found in gravel bed rivers and for high Shields stresses in the range typically found in sand bed rivers"; stable only at intermediate Shields. Stable asymmetric solutions exist in the unstable regime (Fig. 3, Newton-Raphson on the full nonlinear system; Delta Q = (Qb-Qc)/Qa). Tendency to asymmetry "stronger for larger aspect ratio".
- Caveat stated: "Our results are valid in the absence of destabilizing factors ... such as gradient advantage of a downstream branch or bars or channel curvature upstream of the bifurcation." Braided rivers were excluded from the natural-river histograms.
- Fig. 3 params: alpha = 3, r = 0.5, C_a = 13. Wang et al. (1995) is cited only for the nonlinearity of transport capacity (eq. 1) and as a pioneering study.

Check run here (python, from A22 with C=13): reproduces the paper's beta = 8.8 at theta = 1.4 theta_cr (alpha r = 1) [got 8.77] and beta ~ 30 at theta = 2.6 theta_cr [got 30.7]. At FluvTree's theta = 1.2 theta_cr: critical beta_a = 4.6 (alpha r = 1), 6.9 (alpha r = 1.5, the Fig. 3 values), 13.8 (alpha r = 3). C = 20 changes these by < 2 %.

Interpretation: a FluvTree gravel channel at 1.2 theta_cr with any realistic width-to-depth ratio (beta >> 5-14) sits deep in the unstable-symmetric regime: a two-thread split should go asymmetric, with stable unequal partition rather than closure, per Fig. 3 (gravel: two stable asymmetric branches both open at low theta; closure appears where the minor branch drops below threshold, the "discontinuities" in Fig. 3a). The definition of beta_a (b/D or b/(2D)) is not stated explicitly in the text I read; Durante et al. 2024 (citing this paper) write beta = W/2D (search snippet only, NOT READ).

### B2. Wang et al. (1995) nodal point relation, as stated by later papers [SECONDARY; original NOT READ]
Source (secondary): Bertoldi, W. (2004), River Bifurcations, PhD thesis, Univ. Trento, Sec. 2.5, eq. (2.16), p. 26. https://iris.unitn.it/retrieve/e8f55e4b-89df-4f1d-93f1-fde0f5f42471/Walter_Bertoldi.pdf (local: scratchpad/pdfs/bertoldi_thesis.pdf). Original: Wang, Z. B., Fokkink, R. J., de Vries, M., Langerak, A. (1995), Stability of river bifurcations in 1D morphodynamic models, J. Hydraul. Res. 33(6), 739-750 (reference verified from Bertoldi 2004 reference list).
What it says (Bertoldi 2004, eq. 2.16): (b_b q_s,b)/(b_c q_s,c) = (Q_b/Q_c)^k (b_b/b_c)^(1-k), i.e. Qs_b/Qs_c = (Q_b/Q_c)^k (b_b/b_c)^(1-k). "The authors found two possible equilibrium configurations: in the first one both branches are open, in the second one of the downstream channels is closed. The stability of the two solution was found to be strongly affected by the empirical parameter k, whose determination is quite difficult, because it is neither related to the hydraulic conditions nor to the bifurcation geometry."
Also: Bolla Pittaluga et al. (2015, B1) cite Wang et al. (1995) for the nonlinear dependence of transport on excess Shields stress (their eq. 1), which with exponent m in q_s ~ (theta-theta_c)^m is what sets the stability.
Interpretation: the widely quoted result (not read here in the original) is that both-open equilibrium is stable only when k > n/3, where n is the exponent in q_s ~ u^n; I could not verify this against the 1995 text and mark it UNVERIFIED.

### B3. Bolla Pittaluga, Repetto and Tubino (2003): quasi-2D two-cell nodal condition; three equilibria at low Shields / high beta [SECONDARY + ABSTRACT; original NOT READ in full]
Source: Bolla Pittaluga, M., Repetto, R., Tubino, M. (2003), Channel bifurcation in braided rivers: equilibrium configurations and stability, WRR 39(3), 1046, doi:10.1029/2001WR001112. Full text not obtained (Wiley 403; Genova IRIS record has no open file). Content here from Bertoldi (2004) thesis Sec. 2.5 (pp. 26-30) and Ch. 7 (p. 111-112), and from Bolla Pittaluga et al. 2015 App. A (B1), which reproduces the model.
What it says:
- Last reach of channel a, length alpha*b_a, split into two cells with widths proportional to b_b, b_c; Q and Qs in each cell proportional to width; lateral exchange of water and sediment between cells.
- Transverse sediment flux (Bertoldi eq. 2.17-2.19): q_y = q_a [ Q_y D_a/(Q_a alpha D_abc) - (r/sqrt(theta)) d eta/dy ], Q_y = (1/2)[Q_b - Q_c - Q_a (b_b-b_c)/(b_b+b_c)], D_abc = (1/2)[(D_b+D_c)/2 + D_a]. "experimental findings by Bolla Pittaluga et al. (2003) suggest that alpha is an order-one parameter."
- Results (Bertoldi Fig. 2.19): symmetric solution always exists; "For relatively high values of the width/depth ratio two further configurations occur, characterised by a strongly unbalanced water distribution. When a multiple solution exists, the symmetrical state is invariably unstable." A unique balanced configuration "when the sediment mobility is high or when the width to depth ratio is quite small." The branch carrying more water has the lower inlet bed elevation.
- Bolla Pittaluga et al. (2015, Sec. 1) restate: threshold Shields about 0.1 in the upstream channel above which only one stable (possibly symmetric) solution.
- With a regime width law (Bertoldi Sec. 2.5, Miori et al. 2004 attempt; Ashmore 2001 / Griffiths 1981 width laws), theta and beta are no longer independent; regime laws put theta near threshold, so "bifurcations in self-formed channels are more likely to display an unbalanced configuration"; for gravel-bed beta "three solutions are possible and the two unbalanced configurations are stable"; width differences between branches less marked than discharge differences.
- Calibration: alpha about 3 best fits the inlet step in Bertoldi's flume runs (Ch. 7, Fig. 7.2); the 1-D model under-predicts the variation of the inlet step with beta; it neglects bars, the bifurcation angle, and secondary currents.
- Mosley (1983), quoted by Bertoldi Ch. 7: in braided rivers the main channel carries 65 % to 85 % of the total discharge.
Interpretation: For FluvTree, the two-cell (alpha*b) nodal condition is the standard closure that a 1-D network uses in place of Wang's empirical k; it needs only quantities FluvTree already carries (Q, b, D, theta, bed elevation at branch inlets) plus alpha (~1-3) and r (0.3-1).

### B4. Wang k > n/3 criterion confirmed; 3-D models give highly asymmetric but rarely fully closed bifurcations; 1-D nodal relations limited (Kleinhans, Jagers, Mosselman and Sloff 2008) [READ]
Source: Kleinhans, M. G., Jagers, H. R. A., Mosselman, E., Sloff, C. J. (2008), Bifurcation dynamics and avulsion duration in meandering rivers by one-dimensional and three-dimensional models, WRR 44, W08454, doi:10.1029/2007WR005912. Full text (31 pp.) from TU Delft repository https://repository.tudelft.nl/file/File_103d554a-edbb-49b1-b1ee-9a93a0227712 (local: scratchpad/pdfs/kjms2008.pdf).
What it says:
- Wang et al. (1995) relation, eq. (1): Qs2/Qs3 = (Q2/Q3)^k (W2/W3)^(1-k). [13]: "Wang et al. [1995] found from a nonlinear stability (phase-plane) analysis that bifurcations are stable for k > n/3 and unstable for k < n/3, where n = effective power on flow velocity u to calculate the sediment transport as qs = m u^n. For Engelund and Hansen [1967] n = 5; for all transport equations n > 3." Reasoning: capacity q_s ~ q^(n/3) (from u = C(hS)^(1/2), q = hu), supply ~ q^k. "k < n/3 inevitably leads to closure of one of the bifurcates." [12]: braided-river, landscape and delta models "often implicitly assume a constant k, usually k = 1" (so they are unstable by this criterion).
- BRT 2003 relation restated (eqs. 2-8): Qy = (1/2)[Q2 - Q3 - Q1 (W2-W3)/(W2+W3)]; v = Qy/(h1 alpha_W W1); q_sy = tan(beta_s) Qs1/W1; tan(beta_s) = sin(beta_t) - (r/sqrt(theta)) dz/dy; Qs2 = W2/(W2+W3) Qs1 + q_sy alpha_W W1; dz/dy = (z_2,1 - z_3,1)/(W1/2). BRT 2003 "experimentally derived that 2 < alpha_W < 3, approximately, and found that the results are not sensitive to alpha_W" ([15]); later [102] "in the work of Bolla Pittaluga et al. [2003] alpha_W = 1" (internal inconsistency in this paper about BRT's alpha).
- New nodal relation (Sec. 2.4, eqs. 20-28): BRT 2003 plus spiral-flow deflection in an upstream bend (Struiksma et al. 1985), with calibration e and alpha_W. Calibrated to the 3-D model: alpha_W = 3, e = 2 ([102]).
- 1-D model (Sec. 3.1): Belanger backwater; iterate Q2, Q3 until water levels equal at the node; first-order Exner; EH transport; nodal relation at the upstream points of the bifurcates. Numerical issue [103]: "For small k, the Wang et al. [1995] relation does not lead to stabilization of the discharge but leads to full closure (just before which the simple one-dimensional model crashes), whereas the Bolla Pittaluga et al. [2003] relation stabilizes the bifurcation (at a highly asymmetrical discharge division) due to the feedback by the transverse slope effect."
- k is not constant ([111]): "k changes during the evolution of the bifurcation from small values indicating unstable bifurcations to large values in the final stage indicating stable bifurcations with highly asymmetrical flow divisions. During floods k is highly variable."
- Outcome ([115], [133]): "very few bifurcations close off entirely"; minor bifurcate carries "less than 5% of the flow and none of the upstream sediment transport." Bifurcates longer than the backwater adaptation length give a more symmetrical division (no equilibrium in 200 yr).
- Controls ([133]-[139]): gradient advantage; upstream bend (one branch more water, other more sediment); "A slope advantage of about 20% is sufficient to cancel out an upstream bend with a radius of R/W1 = 10" ([118]); upstream width-depth ratio via bar regime (overdamped / underdamped / unstable bars), which can switch the dominant branch; avulsion duration (1 < Qi/Qj < 10 phase) 20 to >>200 yr; avulsion time scales linearly with bifurcate length ([117]).
- Contradiction with BRT 2003 noted ([114]): 3-D runs "invariably unbalanced by even the most gentle upstream bend"; BRT's slope effect kept both open; BRT width-depth ratios 10-50 vs 100 here. Backwater deceleration in the closing branch drives closure.
- Bank erosion / levees ([121]-[122]): closing branch stays nearly as wide as the upstream channel because levee/floodplain narrowing lags; wider downstream branch closes more slowly (lower mobility). Rhine: bifurcation stabilized by limiting widening of the opening branch (armoring, bank protection).
- [125]: "bifurcations always evolve to a very asymmetrical state, while persistently symmetrical bifurcations are related to quasiequilibria" (balanced opposing factors) or bank/bed protection.
Interpretation: for a FluvTree thread network, a k=1 split rule (flow-proportional sediment) is unstable for any transport law with n > 3 (EH n=5; MPM near threshold effectively much larger), so threads will go to closure unless a transverse-slope (BRT-type) term is present; with the BRT term the minor thread survives as a low-flow, sediment-starved residual channel. A 1-D code must handle Q -> 0 in a branch (the Kleinhans 1-D model crashed there).

### B5. Delta bifurcations: only asymmetric equilibria stable to perturbation; asymmetric above Shields ~0.12; mechanism = differential water-surface slope (Edmonds and Slingerland 2008) [SECONDARY ONLY; full text NOT READ]
Source: Edmonds, D. A., Slingerland, R. L. (2008), Stability of delta distributary networks and their bifurcations, WRR 44, W09426, doi:10.1029/2008WR006992. Full text not obtained: the Penn State copy (ftp.ems.psu.edu/.../Edmondsetal2008.pdf) serves a TLS certificate that does not match the host, so curl and WebFetch refuse it; I did not bypass certificate checking. Wiley 403.
What secondary sources say:
- Slingerland, R. L., ACS PRF annual report 45382-AC8 (2008), https://acswebcontent.acs.org/prfar/2008/REPORTS/P9550.HTM (read): Delft3D experiments "over a range of channel aspect ratios, friction factors, and Shields numbers, we find three equilibrium functions relating the discharge ratio of the bifurcate arms at equilibrium to the Shields number. One function defines symmetrical configurations ..., while the other two define asymmetrical configurations ... Among the equilibrium bifurcations, only the asymmetrical type is stable to perturbations, such as a partial closing of one throat." Consistent with Mossy delta (Cumberland Marshes) data.
- Bolla Pittaluga et al. 2015 (B1, Sec. 1 and 4): E&S 2008 "attempted to develop equilibrium diagrams for cohesive deltaic bifurcations showing that for Shields values larger than 0.12 it is possible to obtain asymmetrical solutions"; E&S "attributed it to differential local water surface slopes at the bifurcation."
- Kleinhans et al. 2008 (B4, [5]) notes downstream controls (delta progradation, mouth-bar migration, levee progradation [Edmonds and Slingerland 2007]) change bifurcation partition when within the backwater adaptation length.
Interpretation: E&S place the instability in the water-surface-slope (backwater) coupling, which a 1-D network with backwater (FluvTree) represents natively, whereas BRT/BPCK place stability in the transverse bed-slope term, which FluvTree would need as a new nodal closure.

### B6. Network aggradation turns BRT fixed points into avulsion limit cycles; coupled bifurcations go chaotic; bypass freezes (Salter, Voller and Paola 2020) [READ]
Source: Salter, G., Voller, V. R., Paola, C. (2020), Chaos in a simple model of a delta network, PNAS 117(44), 27179-27187, doi:10.1073/pnas.2010416117. Full text + SI from CaltechAUTHORS https://authors.library.caltech.edu/records/kge9g-xd092 (local: scratchpad/pdfs/svp2020.pdf, svp2020si.pdf). Code: https://github.com/salterg/bifurcation_network (not opened). Note: acknowledgments thank "Andy Wickert for helpful discussions."
What it says:
- Model (Materials and Methods, eqs. 3-12): seven 1-D branches, three bifurcations (B2 = 0.7 B1, B4 = 0.5 B1); Exner (3); q_s/(d_s sqrt(R g d_s)) = n(tau* - tau*_cr)^m (4); tau* = q^2/(R g d_s C^2 h^2) (5); normal-flow depth from local bed slope h = (q^(2/3)/(C^(2/3) g^(1/3))) (d eta/dx)^(-1/3) (6) - no backwater; water continuity (7); equal water level at the node through the two upstream cells eta' + h (8), solved iteratively; BRT transverse flux q_s,2i->2i+1 / q_s,i|L = q_2i->2i+1/q_i + (2r/sqrt(tau*_i|L)) (eta'_2i - eta'_2i+1)/(B_2i + B_2i+1) (9) with q_2i->2i+1 = (B_2i+1 q_2i+1 - B_2i q_2i)/(2 alpha B_i); upstream-cell Exner (10, 11); downstream Robin condition with bypass fraction F (12): (1-F) q_s|L = -F A_top/sum(B) dq_s/dx|L. F = 1 -> no net deposition; F = 0 -> all sediment trapped.
- Parameters (Table 1): alpha = 3, r = 0.5, m = 1.5, tau*_cr = 0.047, tau*_1 = 0.08 or 0.06, S1 = 1e-3, B1/h1 = 36-45 (Fig. 2) or 100, F = 0 or 0.7.
- Single-bifurcation background (Model Overview): "the long-term behavior of the BRT model is always a fixed point"; if symmetric is unstable "there exist two reciprocal asymmetric stable fixed points." SPV 2018 added deposition: "Whereas bypass (F = 1) results in a fixed point ... deposition creates the possibility of ongoing avulsion dynamics. ... because more sediment is routed to the dominant branch than the subordinate branch, its slope tends to become lower relative to the subordinate branch over time. Eventually, this slope difference causes a switch in the discharge partitioning." Result: stable limit cycles, soft avulsion or full avulsion.
- Network result: coupling of upstream and downstream bifurcations yields chaos (positive max Lyapunov exponent; period-doubling route; periodic windows); "a single bifurcation, which may produce limit cycles but never chaos." Lyapunov time ~ t* = 1 avulsion time (h1/v_D).
- Coupling mechanisms (Discussion): downstream-to-upstream via bed-profile (morphodynamic) signal after an avulsion; "backwater effects are not included in our model"; adding backwater would give instantaneous hydrodynamic downstream-to-upstream coupling.
- "when we run our simple delta-network model with a bypass fraction of 1, the system inevitably evolves toward a frozen state." Kleinhans et al. (2012, ESPL 37, 1337-1351) 15-bifurcation/confluence network froze into highly asymmetric partitions.
- Fixed network geometry (widths fixed; "all avulsions are reoccupational").
Interpretation: For FluvTree, the aggradation (supply > capacity, base-level rise) result is the key one: under net deposition the BRT-type thread split does not freeze but cycles (soft avulsion), with a time scale ~ channel depth / aggradation rate; under bypass (graded) it freezes asymmetric. FluvTree's backwater would add a coupling path this model lacks.

### B7. Laboratory test: deposition gives frequent switching; bypass gives long but not permanent dominance (Salter, Voller and Paola 2019) [READ, intro + model comparison sections]
Source: Salter, G., Voller, V. R., Paola, C. (2019), How does the downstream boundary affect avulsion dynamics in a laboratory bifurcation?, Earth Surf. Dynam. 7, 911-927, doi:10.5194/esurf-7-911-2019 (open; local scratchpad/pdfs/svp2019.pdf).
What it says:
- Abstract: "deposition qualitatively changes bifurcation dynamics; we observe frequent switching in the discharge partitioning under net depositional conditions, whereas bypass results in long periods of time where one branch captures most of the flow ... while we observe long periods of time where one branch dominates under bypass conditions, these are not permanent, unlike in the model." Attributes extra complexity to bars in the upstream channel, including "a steady bar."
- Intro: "Deposition has a similar qualitative effect regardless of whether it occurs due to progradation or via purely vertical aggradation. Under symmetric forcing conditions, deposition prevents the occurrence of a steady asymmetric state." Redolfi et al. (2019): without internal instability the bifurcation is "completely controlled by the forcing"; with it, "for small forcings, bistability occurs, whereas for large forcing, only a single solution exists." Bertoldi et al. (2009) classified migrating-bar bifurcations as balanced, bar-perturbed, bar-dominated, one branch closed, set by upstream aspect ratio and Shields stress.
- Flume: 0.3 mm sand, W/h 21-72 (Table 1). "angle does not play a role in the quasi-1-D model of Bolla Pittaluga et al. (2003)."
- Full SPV 2018 citation: Salter, G., Paola, C., Voller, V. R. (2018), Control of delta avulsion by downstream sediment sinks, JGR Earth Surf. 123, 142-166 (verified in PNAS 2020 ref. 44); 2018 paper itself NOT READ (no open copy found).

### B8. Free bifurcation is unbalanced if and only if the upstream aspect ratio exceeds the bar-resonance value beta_R; this fixes the BRT alpha (Redolfi, Zolezzi and Tubino 2016) [READ, accepted manuscript]
Source: Redolfi, M., Zolezzi, G., Tubino, M. (2016), Free instability of channel bifurcations and morphodynamic influence, J. Fluid Mech. 799, 476-504, doi:10.1017/jfm.2016.389. Peer-reviewed version from IRIS Unimore https://iris.unimore.it/bitstream/11380/1317316/1/31-2016-JFM-Redolfi_Bifo_MorphoInfluence.pdf (local scratchpad/pdfs/rzt2016.pdf).
What it says:
- Sec. 2.2: 1-D bifurcation models need five nodal relations; water and sediment continuity plus equal free-surface elevation at the node (BRT 2003, Miori et al. 2006, Kleinhans et al. 2011, BPCK 2015); "Setting the fifth relation is more complex ... the nodal condition is nearly the only opportunity of incorporating 2-D information ... within a 1-D approach."
- Main weakness of the two-cell model: "the resulting critical aspect ratio is highly dependent (i.e. directly proportional) on the parameter alpha ... Calibration of alpha often yields rather different values: 1 in Bolla Pittaluga et al. (2003), 2.5 in Siviglia et al. (2013), 3 in Kleinhans et al. (2008) and 6 in Bertoldi & Tubino (2007)."
- Result (Conclusions): linear 2-D steady solution matched across the node; "A non-trivial, asymmetric solution exists if, and only if, the main channel falls under super-resonant condition" (beta_A > beta_R, Blondeaux and Seminara 1985 resonance). Mechanism: a steady alternate bar forms upstream of the node (upstream morphodynamic influence, Zolezzi and Seminara 2001). Sub-resonant: only the balanced solution.
- beta = B*/D*_0 with B* the half-width (eq. 3.3; "half-width-to-depth ratio", line 170).
- Field: all six Ridanna/Sunwapta bifurcations super-resonant (Table 2: beta_a 9.5-14.5 vs beta_R 3.8-10.5 depending on r = 0.3 or 0.6).
- Fig. 7: Bertoldi and Tubino (2007) flume and Siviglia et al. (2013) numerical runs split by resonance "independently of the Shields stress."
- Limits: linear, so cannot give amplitude (discharge ratio, inlet step); bedload only; "Further research is needed to assess to what extent this mechanism is relevant in rivers where suspended load dominates." Symmetric forcing (divergent node) does not change the result; asymmetric forcing (curvature, unequal widths/angles/slopes) can.

### B9. Free vs forced bifurcations; generalized critical beta for any transport/friction law; super-resonant bifurcations multistable with abrupt switching (Redolfi, Zolezzi and Tubino 2019) [READ, author draft]
Source: Redolfi, M., Zolezzi, G., Tubino, M. (2019), Free and forced morphodynamics of river bifurcations, ESPL 44, 973-987 (citation from Salter et al. 2020 ref. 52). Author draft from IRIS Trento https://iris.unitn.it/bitstream/11572/225526/3/2_PDFsam_Redolfi_et_al_ESPL_DRAFT.pdf (local scratchpad/pdfs/rbzt2019.pdf). Line numbers are the draft's.
What it says:
- Eq. (10): beta_0 = W_a/(2 D_0), theta_0 = S_a D_0/(Delta d50), ds0 = d50/D_0.
- Eq. (12), two-cell critical aspect ratio, general form (generalizing BPCK 2015): beta_C = (r alpha/sqrt(theta_0)) * 4/(Phi_D + Phi_T - (3/2 + c_D)), with c_D = (D/c) dc/dD, Phi_D = (D/Phi) dPhi/dD, Phi_T = (theta/Phi) dPhi/dtheta (eq. 13). Appendix B gives these for Parker (1990), EH, MPM (not read).
- Fig. 4 (theta_0 = 0.1, ds0 = 0.02, r = 0.5, Parker 1990): pitchfork at beta_0 near 13.5; instability "does not necessarily lead to a complete closure of one branch, but new, unbalanced and stable equilibrium states are possible ... physically sustained by the formation of an inlet step."
- Resonant beta_R: approx. (Camporeale et al. 2007), eq. (14): beta_R = (pi sqrt(c_0) r)/(2 sqrt(2) theta_0^(1/4)) / sqrt(Phi_D + Phi_T - (3/2 + c_D)). "In gravel bed channels beta_R increases with both the Chezy coefficient and the Shields stress, which explains the tendency of bifurcations to stabilize when increasing theta_0 ... in sand bed channels the resonant threshold tends to decrease with the Shields stress." Attributes gravel/sand contrast to transport-law sensitivity, not to water-surface gradient (disagreeing with E&S 2008 mechanism).
- Test on 71 bifurcations (Table 1, Fig. 6): balanced below resonance, all unbalanced above, gravel and sand. alpha consistent with 2-D theory from beta_C = beta_R (Fig. 7) varies with theta_0 and c_0, "which explains the large variability emerging in the literature."
- Forcings: slope advantage can come "from the different length of the distributaries, from differential downstream degradation/deposition (Salter et al., 2018), or from backwater effects (e.g. Edmonds, 2012)." Conclusions: sub-resonant bifurcations respond smoothly to forcing; super-resonant ones are "dominated by the free mechanism, characterized by multiple, highly unbalanced equilibrium configurations," with "abrupt transitions between opposite, highly unbalanced equilibrium states," "multistable states and hysteresis cycles."
- Code: https://bitbucket.org/Marco_Redolfi/freeforced_bifurcations and https://bitbucket.org/Marco_Redolfi/bars_res-crit (not opened).
Interpretation: Comparing eq. (12) here (factor 4, half-width beta) with BPCK 2015 eq. A22 (factor 8) and identical brackets for MPM (Phi_D = 0, Phi_T = 1.5 theta/(theta - theta_cr), c_D = 2.5/C) suggests BPCK's beta_a is the full width-to-depth ratio W/D. Not stated explicitly in either text; UNVERIFIED. Either way, the B1 numbers for FluvTree at 1.2 theta_cr (critical W/D of order 5-14 full width) are far below natural values, so a FluvTree gravel thread split is super-critical (unbalanced, multistable).

### B10. Gravel Y-flume: symmetric split unstable at low Shields / high aspect ratio, but the minor branch stays open; sediment split more unbalanced than water (Bertoldi and Tubino 2007, via Bertoldi 2004 thesis) [SECONDARY via thesis; 2007 paper NOT READ]
Source: Bertoldi, W., Tubino, M. (2007), River bifurcations: experimental observations on equilibrium configurations, WRR 43, W10437 (citation from memory; NOT verified). Content read in Bertoldi (2004) thesis Ch. 4 (pp. 53-67) and Ch. 7 (pp. 111-112), which report the same experiment program.
What it says (thesis):
- Ch. 4.4.1: "For low values of the Shields stress and for high values of the aspect ratio, the symmetrical configuration has been found to be invariably unstable. One of the two downstream channels became deeper and carried a larger part of the total water and sediment discharge, even if the other one continued to be open and active." Example run F3-21: discharge ratio r_Q fell to 0.56 in about 12 h. Shields stress 0.04-0.09, aspect ratio up to ~12 (Fig. 4.6).
- "sediment discharges appear to be more unbalanced compared with flow distribution, due to the non linearity of the relationship between water and sediment discharges" (Fig. 4.7a); minor branch has milder slope, slope ratio 0.5-0.6 in the most unbalanced runs (Fig. 4.7b).
- Ch. 4.5: r_Q and inlet step collapse on (beta_R - beta)/beta_R; "sub-resonant runs generally correspond to balanced configurations, whereas super-resonant bifurcations are increasingly asymmetric."
- Ch. 7: alpha about 3 best fits the inlet step; the 1-D model under-predicts the variation of the inlet step with beta. Redolfi et al. (2016, B8) report alpha = 6 as the Bertoldi and Tubino (2007) calibration.

### B11. Erodible banks make symmetric gravel bifurcations always unstable (Miori, Repetto and Tubino 2006) [SECONDARY + search-abstract only; NOT READ]
Source: Miori, S., Repetto, R., Tubino, M. (2006), A one-dimensional model of bifurcations in gravel bed channels with erodible banks, WRR 42, W11413, doi:10.1029/2006WR004863 (reference verified in Salter et al. 2020 ref. 46). No open copy found (Genova IRIS record 11567/221395, no file).
What secondary sources say: Kleinhans et al. 2008 [14]: Miori et al. "added erodible banks by allowing a bifurcate to widen by relaxation to a regime-type equation. Symmetrical bifurcations were always unstable as a result of the erodible banks and developed to a highly asymmetrical discharge division." Search-engine summary of the abstract (not opened): stable equilibria "invariably characterized by a strongly unbalanced partition of water and sediment discharges"; bifurcations formed by incision of a new narrow channel can reach different equilibria than those formed by central deposition in a wide channel. Bertoldi 2004 Sec. 2.5 (B3): with a regime width law, branch width ratios are less unbalanced than discharge ratios.
Interpretation: directly relevant to FluvTree's width law: letting each thread's width follow its own discharge adds a positive feedback (more Q -> wider -> more capacity), so a width-law thread split is more unstable than the fixed-width BRT/BPCK result.

### B12. Avulsion initiation as a crevasse-channel stability problem: heal, run away, or steady, set by slope ratio and crevasse bed height (Slingerland and Smith 1998) [READ, local library]
Source: Slingerland, R., Smith, N. D. (1998), Necessary conditions for a meandering-river avulsion, Geology 26, 435-438, doi:10.1130/0091-7613(1998)026<0435:NCFAMR>2.3.CO;2. Local: ~/Dropbox/references/Slingerland, Smith - 1998 - Necessary conditions for a meandering-river avulsion.pdf.
What it says: 1-D unsteady gradually varied flow plus suspended-load (Rouse) transport through main and crevasse channel; "stable crevasse channels exist only for particular combinations of the initial height of the crevasse bed relative to the water depth in the main channel and the ratio of initial crevasse bed slope to main-channel slope" (abstract). Slope ratio varied 0.7-10; implicit scheme of Chen (1979); runs end when the crevasse "takes all the water discharge, heals, or reaches steady state." Kleinhans et al. 2008 [11] call this "in fact also a nodal point relation" for the initial stage, suspended load only (bed load blocked by the entrance lip).

### B13. 1-D networks of many bifurcations and confluences; review [NOT READ]
- Kleinhans, M. G., de Haas, T., Lavooi, E., Makaske, B. (2012), Evaluating competing hypotheses for the origin and dynamics of river anastomosis, ESPL 37, 1337-1351, doi:10.1002/esp.3282. Utrecht DSpace item 1874/281323 lists only a restricted text bitstream (HTTP 401). Secondary (Salter et al. 2020, read): a BRT-based network "consisting of 15 coupled bifurcations and confluences ... evolved toward a frozen state with highly asymmetric flux partitionings at bifurcations." Search snippets (not opened) say the upper Columbia River modeling favored upstream sediment overloading as the anastomosis cause. This is the closest match found to "a 1-D model of a multi-thread belt as an evolving network of bifurcating and merging threads."
- Kleinhans, M. G., Ferguson, R. I., Lane, S. N., Hardy, R. J. (2013), Splitting rivers at their seams: bifurcations and avulsion, ESPL 38, 47-61, doi:10.1002/esp.3268. Utrecht DSpace 1874/310212 has a PDF bitstream but it returns HTTP 401 (restricted); Durham repository 403. NOT READ.
- Schuurman, F., Kleinhans, M. G., Middelkoop, H. (2016), Network response to disturbances in large sand-bed braided rivers, ESurf 4, 25-45 (cited by Salter et al. 2020 for bifurcation interaction in braided networks). NOT READ; open-access journal, worth reading next.

#### Synthesis (bifurcation sub-search): known numerical issues in 1-D bifurcation models (from sources read)
1. Closure singularity: Wang-type k-rule with k < n/3 drives one branch to Q -> 0, and "just before which the simple one-dimensional model crashes" (Kleinhans et al. 2008 [103]). BRT-type transverse-slope term arrests closure at a highly asymmetric state (minor branch < 5 % Q in 3-D runs).
2. Calibration sensitivity: critical beta is directly proportional to alpha (BPCK 2015 eq. 3; Redolfi et al. 2019 eq. 12); literature alpha = 1, 2.5, 3, 6 (Redolfi et al. 2016). Redolfi et al. 2019 give alpha from beta_C = beta_R. Results also sensitive to r (0.3-1).
3. Node water level: all 1-D models impose equal water-surface elevation at the node and solve Q partition iteratively (Kleinhans et al. 2008 iterates backwater; Salter et al. 2020 iterates normal-flow depths).
4. Multistability / hysteresis: near-balanced (forcing-canceled) bifurcations are sensitive to grid size, transport law, roughness law (Kleinhans et al. 2008 [118]); super-resonant bifurcations switch abruptly between opposite states (Redolfi et al. 2019).
5. Coupled networks are chaotic under net deposition (Salter et al. 2020): sensitive dependence on initial conditions is a property of the physics, not a numerical defect, so run-to-run divergence of thread partition is expected.

#### Synthesis (bifurcation sub-search): aggradation and bifurcation stability (from sources read)
- Bypass (graded; F = 1): BRT/BPCK single bifurcation goes to a fixed point (symmetric or asymmetric); networks freeze (Salter et al. 2020; Kleinhans et al. 2012 via Salter).
- Net deposition (supply > export, prograding or vertically aggrading, F < 1): ongoing avulsion cycles (soft or full) because the dominant branch aggrades faster and loses slope advantage (Salter et al. 2018 via Salter et al. 2019, 2020). Flume confirms frequent switching under deposition; bypass dominance long but not permanent (Salter et al. 2019).
- Downstream slope advantage from differential deposition, branch length, or backwater acts as forcing (Redolfi et al. 2019; Kleinhans et al. 2008: ~20 % slope advantage cancels an R/W = 10 bend).
- Base-level rise: not treated directly in the sources read beyond "sea level (optional)" input in the CSDMS Bifurcation model description (https://csdms.colorado.edu/wiki/Model:Bifurcation, read) and Kleinhans et al. 2008 listing base-level rise as an external factor on avulsion duration.

## Sources checked (log, including dead ends)

- READ (local): Murray and Paola 1997; Murray et al. 2008.
- NOT READ: Murray and Paola 1994 (Nature 371, 54-57; not in local library); Murray and Paola 2003 (not local).
- Local library: Paola, Heller and Angevine 1992 and Paola et al. 1999 are image-only scans (pdftotext gives nothing).
- READ (local): Coulthard, Hicks and Van De Wiel 2007; Coulthard et al. 2013. Coulthard, Macklin and Kirkby 2002 opened: catchment and fan model, 3 m cells, frequent fan avulsions, no link of fan response to climate (abstract); nothing further used.
- READ (local): Parker, Paola, Whipple and Mohrig 1998 (Part I). Part II (companion, tailings basin) NOT READ.
- READ (local, OCR in this session, pp. 1-10 of 18): Paola, Heller and Angevine 1992.
- READ (local): Jerolmack and Paola 2007 (sections 2.1-2.2).
- READ (local): Liang, Voller and Paola 2015 (Part 1). Liang 2013 thesis and Liang et al. 2015 Part 2 present locally, not read.
- ABSTRACT ONLY (OpenAlex API): Murray and Paola 2003; Doeschl-Wilson and Ashmore 2005; Nicholas 2013 ESPL. OpenAlex has no abstract and no open copy for Thomas and Nicholas 2002 (doi:10.1016/S0169-555X(01)00128-3), Thomas, Nicholas and Quine 2007 (doi:10.1016/j.geomorph.2006.10.025), Nicholas 2000 (doi:10.1016/S0169-555X(00)00050-7), Murray and Paola 1994 (doi:10.1038/371054a0): NOT READ. Paola 1996 'Incoherent structure' (book chapter): NOT READ.
- Sun et al. 2002: web search found no open full text; CSDMS model page READ. Langston and Tucker 2018 (ESurf 6, 1-27) found: bedrock lateral erosion, judged off-topic, not read.
- READ (local, OCR in this session): Paola, Parker, Mohrig and Whipple 1999.
- READ (web, open PDF): Redolfi 2014 PhD thesis, ch. 5 (pp. 149-161); other chapters not read. Downloads blocked (Wiley pdfdirect returned an HTML page): Redolfi, Tubino, Bertoldi and Brasington 2016 WRR (ABSTRACT ONLY via OpenAlex: reach-scale elevation distribution gives a 'synthetic channel' and estimates of the shear stress distribution and bed-load flux; U-shaped for single-thread, Y-shaped for multithread); Bertoldi, Ashmore and Barlow 2026 ESPL (ABSTRACT ONLY, see M15). Durham repository copy of Ferguson 2003 returned HTML.
- READ (web, open author copy at iris.unitn.it): Bertoldi, Ashmore and Barlow 2026 ESPL (Wiley full text 403).
- READ (web, TU Delft green OA): Paudel, Singh, Crosato and Franca 2022. ABSTRACT ONLY (OpenAlex): Lauer and Parker 2008 (Theory).
- Bifurcation sub-search log (merged):
  - Local ~/Dropbox/references grep (bolla|pittaluga|kleinhans|edmonds|salter|redolfi|bertoldi|miori|wang|tubino|slingerland|mosselman|zolezzi): only Slingerland and Smith 1998 relevant (used, B12). No BRT 2003, BPCK 2015, Kleinhans, Redolfi, Salter PDFs locally.
  - BPCK 2015: Utrecht DSpace 1874/322498 -> bitstream 70a7dfbc... download OK (B1).
  - BRT 2003: Wiley PDF 403; iris.unige.it 11567/215028 connection failed; unige.iris.cineca.it record has no file. Used Bertoldi 2004 thesis (iris.unitn.it retrieve e8f55e4b...) OK.
  - Kleinhans et al. 2008: TU Delft repository File_103d554a... OK (B4).
  - Edmonds and Slingerland 2008: ftp.ems.psu.edu copy blocked by TLS hostname mismatch (cert is for ems-ftpweb.ems.psu.edu; same path there returns 404); did not bypass cert check. Wiley 403. ACS PRF report P9550.HTM read (B5).
  - Salter et al. 2020 PNAS: CaltechAUTHORS kge9g-xd092 OK (B6). Salter et al. 2019 ESurf: open, OK (B7). Salter et al. 2018 JGR: no open copy found (CSDMS reference page only).
  - Redolfi et al. 2016: IRIS Unimore accepted manuscript OK (B8). Redolfi et al. 2019: IRIS Trento draft OK (B9).
  - Miori et al. 2006: no open copy (Genova IRIS record only).
  - Bertoldi and Tubino 2007: paper not sought separately; thesis used.
  - Kleinhans et al. 2013 review: Utrecht 1874/310212 bitstream 401; 1874/281336 no bitstreams; Durham worktribe 403.
  - Kleinhans et al. 2012 anastomosis: Utrecht 1874/281323 text bitstream 401; utrecht-main-test.atmire.com no response.
  - Wang et al. 1995: not sought in original (JHR, paywalled); content via Kleinhans 2008 and Bertoldi 2004.
- 2-D sub-search log (merged):
  - LOCAL ~/Dropbox/references: Nicholas 2013 Geology (READ, N1); Crosato and Mosselman 2009 WRR (READ, N2). No local copies of Schuurman, Kleinhans, Baar, Crosato and Saleh, Williams, Javernick, Jang and Shimizu. Local but outside this slice (lab/cellular): Murray and Paola 1997, Bertoldi et al. 2009 Planform dynamics, Ashmore et al. 2011 Active width, Gran and Paola 2001, Tal et al. 2004.
  - nature.com Baar 2019: WebFetch 303 to login; curl of .pdf worked (READ, N3).
  - dspace.library.uu.nl: landing pages are a JS app (WebFetch 403); the DSpace 7 REST API works with curl: /server/api/pid/find?id=hdl:..., /server/api/core/items/{uuid}/bundles?embed=bitstreams, /server/api/discover/search/objects?query=... . Got Schuurman 2015 thesis (133 MB; first curl truncated, resumed with -C -) and Schuurman et al. 2018.
  - agupubs/onlinelibrary.wiley.com pdfdirect via curl: returns HTML (blocked) for 2013JF002896, esp.3722, jgrf.20132, 2023JF007397.
  - esurf.copernicus.org: Schuurman et al. 2016 PDF (header checked); Kasprak et al. 2019 ESurf 7, 247 (hybrid CFD + rule-based transport; first page only, not used).
  - Europe PMC REST fullTextXML PMC5042110: Williams et al. 2016 (READ, N7).
  - repository.tudelft.nl/file/...: Saleh and Crosato 2008 (READ, N6); Singh et al. 2017 AWR manuscript (READ, N8); Paudel et al. 2022 AWR (READ, N11); Ligthart 2017 MSc thesis (Ayeyarwady braided, not read); File_98f85a7e and File_1b3887a2 "campus only/embargo".
  - iris.unitn.it: Bertoldi et al. 2026 ESPL (READ, N14); handle 11572/207526 (Javernick 2018) no bitstream link found.
  - edepot.wur.nl/506616 = Candel PhD invitation (not relevant). vliz.be 315183 = Leuven et al. 2018 tidal bars (not relevant).
  - Candel, Kleinhans, Makaske and Wallinga (2021), Predicting river channel pattern based on stream power, bed material and bank strength, PPG 45, 253-278: open in Utrecht DSpace (bitstream c352d9c7-3173-4f71-86f1-05c7000942a7), NOT READ (empirical, outside 2-D slice; flag for the empirical-predictor agent).
  - Kleinhans et al. (2018) Living landscapes, ESPL, doi:10.1002/esp.4437 (PMC6282967): flume, not read.
  - EGU23-7339 (Vahidi, Nicholas et al.): WebFetch summary (N10); curl gave only page chrome.
  - hal.inrae.fr/hal-02599953: bot-check page.
  
  STATUS: COMPLETE
