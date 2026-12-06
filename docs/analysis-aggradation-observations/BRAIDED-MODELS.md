# Numerical models of braided rivers: stability and aggradation

STATUS: IN PROGRESS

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

### M11. Nicholas (2013) ESPL abstract: one morphodynamic model gives meandering, braided and anabranching channels by co-evolving river and floodplain [ABSTRACT ONLY here; full reading delegated, see M20+]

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
