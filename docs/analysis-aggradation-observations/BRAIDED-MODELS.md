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

## Sources checked (log, including dead ends)

- READ (local): Murray and Paola 1997; Murray et al. 2008.
- NOT READ: Murray and Paola 1994 (Nature 371, 54-57; not in local library); Murray and Paola 2003 (not local).
- Local library: Paola, Heller and Angevine 1992 and Paola et al. 1999 are image-only scans (pdftotext gives nothing).
- READ (local): Coulthard, Hicks and Van De Wiel 2007; Coulthard et al. 2013. Coulthard, Macklin and Kirkby 2002 opened: catchment and fan model, 3 m cells, frequent fan avulsions, no link of fan response to climate (abstract); nothing further used.
- READ (local): Parker, Paola, Whipple and Mohrig 1998 (Part I). Part II (companion, tailings basin) NOT READ.
