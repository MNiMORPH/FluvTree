# Thread count, exchange with banks, and gravel over the banks: literature for a braided exchange term

STATUS: COMPLETE (2026-12-06)

Question: FluvTree's exchange term is Xi * Q_s / b * (h - H) / h per unit downstream
length. Field Xi for single threads is 0.004-0.15. Working idea: a belt of n threads
exchanges n times as often, Xi_eff = 1 - (1 - Xi)^n, with n = (belt W/h) / (limiting W/h
of one thread). (A) What sets thread count and the limiting aspect ratio? (B) Does exchange
or mobility rise with thread count? (C) Is bank height over grain size, H/D, a control on
gravel leaving the channel?

Rule: every finding cites a source opened in this session (local path or URL, section,
equation, figure or page). NOT READ = not opened; ABSTRACT ONLY = abstract only.
"Interpretation:" marks my reading. Already covered in EXPERIMENTS.md (E1, E5, E9, E17,
E23, E27), FIELD.md (F17) and ../analysis-channel-filling-literature/PHYSICS.md (F12-F14);
those are cited by number, not redone.

Local library: ~/Dropbox/references (abbreviated REF/ below).

## Findings

### A1. Bar mode from linear steady-bar theory: m grows linearly with W/h; braiding from W/h ~ 50; good to W/h = 100, overpredicts beyond (Crosato and Mosselman 2009)

Source: Crosato, A., and Mosselman, E. (2009), Simple physics-based predictor for the number
of river bars and the transition between meandering and braiding, Water Resour. Res. 45,
W03424, doi:10.1029/2008WR007242. Local PDF read in full text: REF/Crosato, Mosselman -
2009 - Simple physics-based predictor ... .pdf (abstract; Eqs. 4-19, 24-25; Tables 1-3;
Secs. 5.2-5.4).

Source says:
- Characteristic width-to-depth ratio for incipient steady bars of mode m (Eq. 17):
  beta_m = m pi / sqrt( (b - 3) f(theta_0) C_f ), with beta = B/h_0 (bankfull width over
  reach-averaged depth), b = (u_0/q_s0) dq_s0/du_0 the degree of nonlinearity of the transport
  law (power-law exponent of q_s on u; b = 5 for Engelund-Hansen, recommended b = 4 sand,
  b = 10 gravel), f(theta_0) = (0.85/E) sqrt(theta_0) = 1.7 sqrt(theta_0) with E = 0.5
  (Eq. 7, Talmon et al. 1995), C_f = g/C^2 (C = Chezy coefficient, m^1/2/s), theta_0 the
  reach-averaged Shields number. Inverting (Eq. 18): m = (beta/pi) sqrt((b - 3) f(theta_0) C_f).
  In dimensional form (Eq. 19): m^2 = 0.17 g (b - 3) B^3 i / ( sqrt(Delta D_50) C Q_W ), with
  i = slope, Delta = (rho_s - rho)/rho, D_50 in m, Q_W bankfull discharge in m^3/s.
- "The characteristic width-to-depth ratio of the second-mode incipient bars (central bars) is
  twice the characteristic width-to-depth ratio of incipient alternate bars if Cf and theta_0
  are constant" ([17]): beta_m = m beta_1.
- Mode to channel count (Table 1, [23]): "the number of channels or bars increases by 0.5 if m
  increases by 1"; m = 1 is one channel, m = 3 two, m = 5 three, m = 2k - 1 gives k channels.
  Planform: meandering m <= 1.5, transition 1.5-2.5, braided m >= 2.5 ([8]).
- "braiding starts at width-to-depth ratios of approximately 50, which lies between Fredsoe's
  [1978] value of 60 and Rosgen's [1994] value of 40" ([9]).
- "The number of bars per cross section was estimated well for width-to-depth ratios up to
  100 ... The performance of the method deteriorated at width-to-depth ratios larger than 100,
  for which the computed number of bars significantly exceeded the observed one. This can be
  ascribed to the linearity of the model. Nonlinear terms would have the effect of reducing
  the number of bars, as multiple bars tend to merge [Fujita, 1989]. Width-to-depth ratios on
  the order of thousand pertain to anabranched rather than braided rivers." ([10])
- Validation data (Table 2): Allier, Geul, six Colorado River reaches (D50 25-69 mm, B/h
  26-58), four Sutlej reaches (D50 0.166 mm, B/h 13-95, observed mode 1-4), Upper Indus
  (D50 0.19 mm) as whole belt (B/h 1301-2827, observed mode "about 17") and main channel only
  (B/h 228-589, mode 3-4). Computed m for the Indus belt: 53-170 (Table 3).
- Eq. 18 "cannot be applied to anabranched rivers ... Application to individual anabranches
  ... did not produce good results either" (Sec. 5.3). "it requires the river width to be
  known in advance" (Sec. 5.4).
- Parker (1976) criterion as quoted here (Eq. 25): epsilon* = (1/pi) (i/F) (B/h_0), F =
  u_0/sqrt(g h_0); meandering for i/F << h_0/B, braiding for i/F >> h_0/B, epsilon* = O(1)
  the division; "rivers have the tendency to remain straight if h_0/B > 10^-1". C&M found
  Parker's criterion predicted the Colorado and Sutlej reaches as meandering where they are
  transitional or braided (Table 3).

Interpretation:
- This is the closest published form of "n follows from W/h over a limiting ratio": with m
  linear in beta and channels = (m + 1)/2, n = (beta/beta_1 + 1)/2, with beta_1 the
  alternate-bar W/h. But only to beta ~ 100 (n up to about 3-4). For the Upper Indus belt,
  observed m ~ 17 (about 9 channels) at beta = 1300-2800, i.e., one channel per ~150-300 of
  belt W/h, far fewer threads than linear scaling from beta ~ 50 would give (25-55 threads).
  For a W/h = 500 cobble belt, linear scaling from a single-thread limit of 50 would give
  n ~ 10; the Indus ratio would give n ~ 2-3 (an extrapolation across a factor of 100 in grain
  size: unsupported).
- Gravel (b = 10) raises m at a given beta by sqrt(7/2) = 1.9 relative to sand (b = 4), so the
  limiting single-thread beta is lower in gravel, all else fixed.

### A2. Gravel braided threads in the field have the same regime and aspect ratio as meandering threads; raw thread W/H median ~50 (Métivier et al. 2016)

Source: Métivier, F., Devauchelle, O., Chauvet, H., Lajeunesse, E., Meunier, P., Blanckaert,
K., Zhang, Z., Fan, Y., Liu, Y., Dong, Z., and Ye, B. (2016), Geometry of meandering and
braided gravel-bed threads from the Bayanbulak Grassland, Tianshan, P. R. China, Earth Surf.
Dynam. 4, 273-283, doi:10.5194/esurf-4-273-2016. Local PDF read: abstract; Sec. 1; Sec. 3
data; Tables 1-4 (pp. 277-280, rendered as images); Fig. 9 text; Conclusion. (Already
summarized from the abstract in PHYSICS.md F12; the numbers here are new.)

Source says:
- "The braided rivers we surveyed have a total braiding index ranging from 3.3 to almost
  11.2"; 92 measurements, 53 braided threads, 39 meandering threads (Sec. 3). Gravel, d50
  7-20 mm (Table 2).
- Width regression log10(W/d50) = beta_w log10 Q* + alpha_w with Q* = Q / sqrt(g d50^5):
  braided beta_w = 0.32, meandering 0.35 (Table 3); depth exponent 0.44 for both.
- "the aspect ratio of braided and meandering threads cannot be distinguished at the 95%
  level of confidence" (Sec. 6, Fig. 9). Table 4 gives log10 of a detrended aspect ratio:
  meandering 0.8 +/- 0.3, braided 0.9 +/- 0.4, GBR (British gravel rivers) 0.5 +/- 0.2.
- "fully developed braided rivers are essentially a collection of threads interacting with
  each other, rather than a single wide channel segmented by sediment bars" (Conclusion).
- "a heavier sediment load tends to increase the aspect ratio of a thread ... This
  proposition remains speculative" (Sec. 7).

My computation from Tables 1-2 (raw W/H, W = wetted width, H = mean depth, parsed from the
PDF text; 57 braided rows parsed against 53 stated, so a few rows may be duplicated):
braided threads median W/H = 52.5 (IQR 26.9-97.0, range 9-1070); meandering threads median
40.9 (IQR 25.9-64.5). Median H/d50: braided threads 6.2, meandering 17.1.

Interpretation: a single gravel thread, braided or not, has W/H of order 25-100 (median
~50), with no sharp upper bound in these field data. This is the field number for "limiting
W/H of one thread" if one takes the median thread as the unit. Braided threads in this data
set are only ~6 grain diameters deep at the time of measurement (not bankfull).

### A3. A loaded laboratory channel splits at about 1.7 times the threshold width; braided threads average 1.87 times threshold width (Métivier, Lajeunesse and Devauchelle 2017)

Source: Métivier, F., Lajeunesse, E., and Devauchelle, O. (2017), Laboratory rivers: Lacey's
law, threshold theory, and channel stability, Earth Surf. Dynam. 5, 187-198,
doi:10.5194/esurf-5-187-2017. Open PDF downloaded and read in full this session
(https://esurf.copernicus.org/articles/5/187/2017/esurf-5-187-2017.pdf): Sec. 2, Eq. 1-2;
Sec. 3, Figs. 4-6; Appendix A (Eq. A1); Appendix B (Eq. B1, Fig. B1). Abstract-level
content is already in EXPERIMENTS.md E27; the numbers here are new.

Source says:
- Threshold (Glover-Florey) width, Eq. 1: W/d_s proportional to Q*^(1/2), Q* = Q/sqrt(g d_s^5),
  with prefactor C_W depending on theta_t, (rho_s - rho)/rho, mu (friction angle ~0.7), C_f
  (~0.1) and K[1/2] ~ 1.85; depth (Eq. A1) also scales as Q*^(1/2). Detrended width (Eq. 2):
  W* = W / (C_W d_s sqrt(Q*)); W* = 1 for a threshold channel.
- Stebbings (1963) steady channels: <W*> = 1.07 +/- 0.16. Width "at the onset of braiding,
  just upstream of the first bar ... We refer to this value as the 'limit-channel width',
  implying it corresponds to the largest possible width of a stable channel ... The
  proportionality factor is about <W*,l> = 1.7 +/- 0.2 ... In short, the channel destabilizes
  into a braid when it gets about 1.7 times as large as the threshold channel." (Sec. 3)
- Ikeda et al. (1988) active single threads: <W*,s> = 1.16 +/- 0.16. Ashmore (2013, 1980s
  flume) braided threads: <W*,b> = 1.87 +/- 0.68, "close to the upper bound of the stability
  domain" (Fig. 6).
- Conjecture: "the threads of a braided river, constantly destabilized by an excessive
  sediment discharge, split into smaller channels. These channels, when numerous enough, are
  likely to meet one another and recombine their sediment load." The thread population
  "would include stable channels ... and splitting channels, which we expect to be wider than
  the limit channel." "The threshold we propose to represent the braiding transition remains
  empirical ... we cannot base this empirical criterion on physical reasoning."
- Appendix B, Parker (1976), Eq. B1: transition when W/H ~ Fr/S (Fr = U/sqrt(gH)); both
  criteria fit the data; limit channels "gather more tightly around the threshold proposed
  here". Fig. B1b axis: threshold channels plot at W/H of about 5-10 against S/Fr 0.03-0.09
  (read from the figure; approximate).
- Table 1 (lab braided rivers): e.g., Ashmore (2013) flume 10 m x 2 m, d50 1.67 mm, thread
  W/H column ~220 (column read from text extraction; header not confirmed); Reitz et al. 2014:
  15; Leduc 2013: 24-45; Warburton 1996: 30-40.

Interpretation:
- For threshold-like threads, width and depth both scale as Q^(1/2), so a thread's aspect
  ratio is independent of its discharge. A belt of n self-similar threads, each carrying Q/n,
  has total width n W_t and mean depth h_t, so belt W/h = n (W/h)_thread, exactly. In that
  case the working idea's form, n = (belt W/h) / (W/h of one thread), is an identity rather
  than an assumption, and the limiting ratio of one thread is ~1.7-1.9 times the threshold
  aspect ratio if threads widen at constant depth (unverified: the paper does not report the
  limit-channel depth).
- In width (not aspect-ratio) terms the same scaling gives n = (W_belt / (1.87 W_t(Q)))^2,
  quadratic in belt width, because splitting the discharge shrinks each thread.
- Caveat: this rests on laboratory threads and on the assumption that every thread is
  active. Active braiding index is ~0.4 of total (EXPERIMENTS.md E17), so the n that carries
  load is smaller than the n counted on the plain.

### A4. Sand-bed Kosi braided threads: same regime as single threads, twice the threshold width, aspect ratio roughly independent of discharge; raw thread W/H median ~90 (Gaurav et al. 2015)

Source: Gaurav, K., Métivier, F., Devauchelle, O., Sinha, R., Chauvet, H., Houssais, M., and
Bouquerel, H. (2015), Morphology of the Kosi megafan channels, Earth Surf. Dynam. 3,
321-331, doi:10.5194/esurf-3-321-2015. Open PDF downloaded and read this session
(https://esurf.copernicus.org/articles/3/321/2015/esurf-3-321-2015.pdf): abstract; Sec. 3
methods; Tables 1-3; Sec. 5.1-5.2.

Source says:
- 51 threads (34 braided in the main Kosi, 17 meandering), ADCP or float, monsoon 2012-2013,
  d50 95-300 um (Tables 2-3).
- "braided and meandering threads share common hydraulic geometries"; aspect ratio
  regression on Q*: braided log10(W/H) = 0.3 log10 Q* - 1.41, R^2 = 0.19; meandering
  "Correlation is not significant" (Table 1). "The aspect ratios thus seem to be almost"
  detrended.
- Against threshold theory: "the threads are wider (by of factor of about 2), significantly
  shallower (about a factor of 8) and about 25 times steeper then predicted. This discrepancy
  is not surprising since the threshold hypothesis corresponds to a vanishing sediment
  discharge, whereas the entire Kosi River transports about 43 Mt of suspended sediments
  every year" (Sec. 5.1).
- Detrended width: <log10 W*> ~ 0.35 (braided), 0.29 (meandering), sigma ~0.2, equivalent
  distributions; depth means differ (-1.63 braided, -1.35 meandering) (Sec. 5.2).
- Threads split from a braided section by the ratio of local to maximum depth (Sec. 3).

My computation from Table 2 (34 braided threads, wetted W over mean H): median W/H = 92
(quartiles 60 and 216).

Interpretation: in a sand-bed braid the thread W/H is ~60-220, larger than in gravel
(A2, median ~50), consistent with Crosato and Mosselman's lower bar-mode sensitivity for
sand (A1). These are suspended-load-rich sand threads, so less relevant to the cobble belt.

### A5. Flume braiding: total braiding index rises with dimensionless discharge, active index with dimensionless stream power; ABI/TBI 0.2-0.6 (Bertoldi, Zanoni and Tubino 2009)

Source: Bertoldi, W., Zanoni, L., and Tubino, M. (2009), Planform dynamics of braided
streams, Earth Surf. Process. Landforms 34, 547-557, doi:10.1002/esp.1755. Local PDF read:
REF/Bertoldi, Zanoni, Tubino - 2009 - Planform dynamics of braided streams.pdf (methods;
Table I; Eqs. 2-6; Figs. 4-5 text; 1-D model section). Already in EXPERIMENTS.md E5 as an
equilibrium study; the scaling and numbers here are new.

Source says:
- Uniform sand d_s = 0.63 mm; 14 runs, S = 0.67-1.55%, Q = 0.3-1.5 L/s, run 14-84 h.
- Scaling (Eqs. 2-3): L = Q^(2/5)/g^(1/5); q* = Q / (L sqrt(g Delta d_s^3)); omega* = q* S.
  "the ranges of dimensionless discharge (200-600) and stream power (2-7) cover approximately
  the observed values for gravel-bed braided rivers of a wide range of scales at
  approximately formative discharge."
- TBI = number of wetted channels per cross section; ABI = number transporting sediment.
  "the former is a function of the dimensionless discharge q*, whereas the latter depends on
  the dimensionless stream power omega*." No fitted formula is given in the text; the trend
  is shown in Fig. 4.
- Table I: TBI 1.7-6.3, ABI 1.0-3.0, belt width B_b 0.93-2.46 m. E.g., S = 0.0072, Q = 1.5
  L/s: TBI 6.3, ABI 2.3; S = 0.0118, Q = 1.5 L/s: TBI 5.1, ABI 3.0; S = 0.0154, Q = 0.3 L/s:
  TBI 1.7, ABI 1.0.
- "This ratio ABI/TBI increases at higher values of dimensionless stream power index,
  ranging between 0.2 and 0.6" (agrees with Egozi and Ashmore 2005, 0.4-0.6).
- 1-D panel model reproduces TBI and ABI when a branch counts as active if the Shields
  stress exceeds 0.08 in at least one panel, and as wetted if wider than 80 d_s and carrying
  > 1% of Q.

Interpretation: thread count here is set by discharge and stream power, not stated as a
function of belt W/h. The ABI of 1-3 is the count relevant to bed-load exchange, and it is
much smaller than the wetted count.

### A6. Braiding intensity is a regime property; few successive splits are possible near threshold; active channels seldom exceed three (Ashmore 2009)

Source: Ashmore, P. (2009), Intensity and characteristic length of braided channel patterns,
Can. J. Civ. Eng. 36, 1656-1666, doi:10.1139/L09-088. Local PDF read: Secs. 2.1-2.4,
Eqs. 1-3, Figs. 3-4 captions.

Source says:
- Robertson-Rintoul and Richards (1993), quoted as Eq. 1: total sinuosity P = 1 + 5.52
  (Q S_v)^0.4 D84^-0.14 (Q mean annual flood, m^3/s; S_v valley slope; D84 in the units of
  the original, not restated); gravel switches to braided "at QSv values above about 0.1
  ... and total sinuosity greater than two"; "meandering ceases to occur at QSv above about
  0.5"; maximum observed total sinuosity about eight. Data: Q = 2-5500 m^3/s.
- "assuming that mean flow depth in a regime channel is proportional to about the 0.3 power
  of discharge ..., then splitting the channel into two anabranches with half the discharge
  in each would reduce shear stress by a factor of about 1.25. If the channel begins with
  shear stress, say 1.4 times critical, ... then very few subdivisions can occur before the
  channel can no longer transport bed material supplied from upstream." (Sec. 2.3)
- "In laboratory experiments, active braiding intensity seldom exceeds three, and is often
  less than two. The ratio of active to total number of channels is typically about 0.5, but
  varies between 0.3 and 0.8, depending on the dimensionless stream power". Active intensity
  vs omega*: power-law exponent 0.77 (small sample).
- "Braiding does not propagate by successive subdivision of channels to any great extent,
  if at all." Total network is "formed over time by migration, avulsion, and bifurcation of
  the active channels" (Sec. 2.4).
- Field rivers sit at lower braiding intensity than lab channels at the same q*; bank
  strength is "one candidate" (Sec. 2.2).

Interpretation: this is the strongest argument against a large n for exchange purposes. At
FluvTree's 1.2 tau*_c, one split at fixed slope would drop each thread to ~1.2/1.25 ~ 0.96
tau*_c under Ashmore's depth ~ Q^0.3 assumption (my arithmetic on his numbers), so threads
can only multiply if the slope rises or if threads are not equal. Active n is 1-3 in the
lab. The many dry or inactive threads of a wide belt are made by migration and avulsion of
the few active ones, which is a lateral-mobility process, not simultaneous exchange.

### B1. Wickert et al. (2013): epsilon is defined against the TOTAL wetted width of all threads and the summed planform change; braided run epsilon = 1.02, vegetated single-thread run 0.39, deltas 0.06-0.25

Source: Wickert, A. D., Martin, J. M., Tal, M., Kim, W., Sheets, B., and Paola, C. (2013),
River channel lateral mobility: metrics, time scales, and controls, J. Geophys. Res. Earth
Surf. 118, doi:10.1029/2012JF002386. Local PDF read: Table 2 with footnotes; Secs. 3.2.3,
4.3, 6.1 ([30]-[32], Eqs. 27-29), 6.4 ([38]-[39]), 6.5 ([40]). Context in EXPERIMENTS.md E1.

Source says:
- P [m/hr] = "rate of channel lateral motion": fractional planform change P_f (area of
  wetted-map change per unit time) "multiplied by mean fluvial surface widths to obtain rates
  of average channel lateral mobility across a cross-section" (Sec. 4.3). "For a
  single-thread stream, this is equivalent to the migration rate integrated down the length
  of the channel plus the avulsion magnitude (areal extent) times its frequency" (Sec. 3.2.3).
- Eq. 29: P_mig = epsilon q_s / (1 - lambda_p) = epsilon Q_s / ((1 - lambda_p) b_bar h_bar), with
  b_bar the "mean channel system width" = mean wetted fraction times fluvial-surface width
  (Table 2 footnote a), i.e., the summed width of all threads, h_bar mean depth, lambda_p =
  0.39. "the downstream sediment flux ... should be proportional to the cross-stream sediment
  flux q_s,y, which is the channel lateral migration rate P times one minus the porosity ...
  this relationship must be linear by a constant of proportionality, epsilon" ([30]).
  epsilon: "ratio of channel mobility to sediment flux ('efficiency' of cross-stream or
  morphologically-altering sediment transport)" (Table 2 caption).
- Table 2 epsilon: XES02 stages 0.11, 0.24, 0.25, 0.17, 0.11; DB03-1 0.06; DB03-2 0.22; BV-1
  (braided, unvegetated) 1.02; BV-2 (vegetated, became single thread) 0.39. All sand 0.12 or
  0.5 mm, all bed load.
- "In spite of this 17-fold decrease in channel migration rate, epsilon decreased only by a
  factor of 2.6 ... The 2.6-fold change in epsilon can be attributed to a combination of
  changes in channel geometry and flow fields as the system became single-thread, and the
  greater difficulty of detaching sediment from the vegetated banks" ([38]).
- "In BV-1, epsilon is unity, meaning that the barforms moved at the same rate as the bed
  material" ([40]). BV-1 "move[s] rapidly but do[es] not lose overlap with their original
  positions or rework their fluvial surface as quickly as would be predicted" (Sec. 6.1).

Interpretation:
- FluvTree's Xi is this epsilon: lateral volume flux per unit length P h_bar (1 - lambda_p) =
  epsilon Q_s / b_bar. Because b_bar and P are summed over threads, if each of n equal threads
  obeyed epsilon_1 Q_s,i / b_i, the belt value would be epsilon_belt = n epsilon_1 (sum of
  epsilon_1 (Q_s/n)/(b_bar/n) over n threads). So in Wickert's own normalization, the
  working idea's "n times as often" is a direct consequence of using the total width, and
  the linear form n Xi (not 1 - (1 - Xi)^n) follows; the two agree for n Xi << 1.
- The only in-paper comparison at fixed sediment and flow (BV-1 vs BV-2) gives braided /
  single-thread = 2.6, consistent with n ~ 2-3 but confounded with vegetated banks; it is
  not a test of thread count.
- epsilon = 1 is not stated as a physical cap. It is the value at which bar migration equals
  the bed-material velocity; nothing in the paper excludes epsilon > 1 (UNTESTED). The cap at
  1 in the working idea is therefore not supported or refuted by this source.
- Lab epsilon (0.06-1) sits one to two orders above the field single-thread range
  0.004-0.15 quoted in the brief.

### B2. Unpublished draft (Wickert and Paola 2009): braiding index did not change the flux-migration relation; field braided rivers convert ~0.1% of downstream flux

Source: Wickert, A. D., and Paola, C. (2009, draft manuscript), Transport- and
detachment-limited river banks: sediment flux and bank strength controls on river channel
lateral migration. Local PDF: REF/Wickert, Paola - 2009 - Transport- and detachment- limited
river banks ... latera.pdf (Eqs. 8-14; Secs. 5-6; Fig. 4 caption). UNPUBLISHED DRAFT with
author notes in the figure captions; treat as Andy's own working notes, not a published
result.

Source says:
- Cross-stream bed-material flux q_b,x = zeta_dot h (Eq. 13); constant of proportionality
  "gives the efficiency by which downstream bed material flux is converted to cross-stream
  bed material flux." "We experimented with a variety of sinuosity values, radius of
  curvature relationships, and braiding indices, and scaled versions of those, but
  ultimately realized that these parameters did not seem to produce any appreciable change
  in the relationship."
- Fig. 4 caption (braided rivers): "NOTE: VERY FEW DATA POINTS, AND HALF OF THE POINTS ARE
  APPROXIMATED ... The dimensionally-consistent linear fit shows that approximately 0.1% of
  the downstream sediment discharge per unit width is converted into cross-stream sediment
  discharge via channel planform change."

Interpretation: a weak negative for "exchange rises with braiding index", on a small and
partly approximated field data set, with the normalization not stated in a way I could match
to Xi. It is worth Andy checking his own data behind Fig. 4.

### B3. Braided lateral migration: bank-sediment yield M_L H_b is set by water discharge and grain size, nearly independent of sediment discharge; migration scales inversely with bank height (Bufe, Turowski, Burbank, Paola, Wickert and Tofelde 2019)

Source: Bufe, A., Turowski, J. M., Burbank, D. W., Paola, C., Wickert, A. D., and Tofelde, S.
(2019), Controls on the lateral channel-migration rate of braided channel systems in coarse
non-cohesive sediment, Earth Surf. Process. Landforms 44, 2823-2836, doi:10.1002/esp.4710.
Full text read this session from the GFZ repository PDF
(https://gfzpublic.gfz-potsdam.de/pubman/item/item_4469907_4/component/file_4812901/4469907.pdf):
abstract; methods; Discussion, Eqs. 2-18; Figs. 6-7 captions. (FIELD.md F17 had only a
search summary; this supersedes it.)

Source says:
- Runs at Q_w = 790 mL/s, Q_s = 15.8 mL/s (Runs 1, 2, 7) or 2.4 mL/s (Run 5); plus the
  Wickert et al. (2013) compilation.
- Eq. 2-3: M_V = L_c H_b M_L = constant under constant boundary conditions, so M_L = M_V /
  (L_c H_b). Fit exponent of M_L on H_b: -0.84 +/- 0.06; prescribed -1 gives r^2 = 0.78.
  "a seven-fold difference in sediment discharges does not appear to significantly impact
  the volumetric rate of sediment reworking."
- Eq. 4-7: pi_1 = M_L H_b D / Q_s, pi_2 = Q_s/Q_w (bed-load concentration), pi_1 = k pi_2^alpha,
  alpha = -1.13 +/- 0.42, r^2 = 0.45; hence M_L = k Q_w^(1.13 +/- 0.42) Q_s^(-0.13 +/- 0.42) /
  (H_b D) (Eq. 7). With base-level and subsidence factors, alpha = -0.92 +/- 0.22, r^2 = 0.88
  (Eqs. 10-11). Range: fivefold Q_w, ninefold Q_s, 15-fold bank height, fourfold D;
  pi_2 = 1e-4 to 1e-2. DB03-2 (subcritical, 35-300 times lower Q_s) is an outlier.
- Eq. 18 (geometry form): M_L = (k'/H_b) (g S)^0.5 W_cs^(0.61 +/- 0.22) H_w^(0.88 +/- 0.22),
  W_cs = channel-system width, H_w = water depth; delta = 0.93 +/- 0.24 (r^2 = 0.62) or
  0.88 +/- 0.22 (r^2 = 0.65).
- No braiding index or thread count enters either scaling.

Interpretation:
- Bufe's pi_1 is a cross-stream / downstream flux ratio like epsilon, but with D (not b) as
  the length; with alpha ~ -1, pi_1 is proportional to Q_w/Q_s, so the fraction of the
  load exchanged laterally FALLS as the load rises. That argues against a constant Xi and,
  more strongly, against Xi rising with oversupply through n (in these runs n was not
  measured as a control).
- The exchange "per unit length" in a braided system scales with channel-system width to
  the 0.6 power and depth to ~0.9 (Eq. 18), not linearly with system width; if thread count
  were proportional to system width at fixed depth, exchange would grow as n^0.6, not n.
  That is my inference from the exponents, not a claim in the paper.

### B4. At channel-forming flow most moving grains stop on the first bar downstream; mean path length = bar spacing, ~7-8 channel widths (Pyrce and Ashmore 2003)

Source: Pyrce, R. S., and Ashmore, P. E. (2003), Particle path length distributions in
meandering gravel-bed streams: results from physical models, Earth Surf. Process.
Landforms 28, 951-966, doi:10.1002/esp.498. Local PDF read: abstract; methods (p. 954-955);
results (pp. 957-961, Fig. 8 text).

Source says:
- Flume, sand D50 = 1.14 mm (D90 2.80 mm), channel width 0.20 m, slopes 0.0202-0.0222,
  low-sinuosity meandering with point bars; meander wavelength lambda = 7.26-8.17 w.
- "At channel-forming flows, 55 to 75 per cent of the tracer grains were deposited on the
  first point bar downstream of the point of tracer input, with 15 per cent passing beyond
  the first bar. Path length distributions are symmetrical with mean equal to the pool-bar
  spacing" (abstract). Runs 6-9: 75% on or adjacent to Bar 1, 15% Bar 2, 1% Bar 3; low
  discharge (Run 10): 61% upstream of Bar 1.
- Implication stated in the introduction: bed-material virtual velocity "must approximate
  the migration rate of the meanders or bars".

Interpretation: a direct, grain-scale measure of the exchange the model needs. If most of
the load deposits on bars once per bar spacing (~7-8 widths here), the fraction of the
load leaving the active channel per channel width is of order 1/7 to 1/8 ~ 0.1-0.15 (my
arithmetic), at the top of the brief's field Xi range. The deposition is on bars inside
the channel belt, not on an overbank floodplain. In a braided belt each thread has its own
bars at a spacing that scales with that thread's width, which is the mechanism behind
"n times as often", but this paper is single-thread only.

### B5. Braided flume tracers: 81% of tracers stop at bars; mean path length 2.5 m = confluence-diffluence spacing 2.3 m (Kasprak, Wheaton, Ashmore, Hensleigh and Peirce 2015) [ABSTRACT ONLY]

Source: Kasprak, A., Wheaton, J. M., Ashmore, P. E., Hensleigh, J. W., and Peirce, S. (2015),
The relationship between particle travel distance and channel morphology: results from
physical models of braided rivers, J. Geophys. Res. Earth Surf. 120,
doi:10.1002/2014JF003310. Abstract via OpenAlex API. Full text NOT READ (green OA copy
listed at uwo.scholaris.ca, not opened); data on figshare (doi listed under
figshare.com/articles/Kasprak_et_al_2015_JGR_Earth_Surface_Data/1288618, not opened).

Source says: "81% of recovered tracers were found in association with compound, point,
lateral, or diagonal bars. Bar heads (29%) and bar margins (41%) were the most common
bar-related deposition surfaces"; "most tracers were deposited in areas that had
experienced shallow (Delta z = 0.002 m) deposition"; "Average path length distance (2.5 m)
was closely related to average confluence-diffluence spacing (2.3 m) across all runs."

Interpretation: carries B4 to braided channels: a grain leaves the active thread for a bar
roughly once per confluence-diffluence unit. If that unit scales with thread width (A6:
Ashmore's characteristic length), more, narrower threads mean more bar stops per unit
downstream length, which is the physical content of "n times as often". The ratio of unit
length to thread width was not available from the abstract.

### B6. Peirce, Ashmore and Leduc (2018): morphological active width rises with stream power and with active braiding intensity, and correlates with bed-load rate; nothing below dimensionless stream power ~0.09 [ABSTRACT ONLY]

Source: doi:10.1002/esp.4400, abstract via OpenAlex (closed access; full text NOT READ).
Already recorded in EXPERIMENTS.md E17. New relevance here: "the morphological active width
... is strongly and positively correlated with bulk change (total volume of bed material
displaced over time) and active braiding intensity (ABI)" and "results highlight the
importance of the active width, rather than the morphological active depth, in predicting
volumes of change and bedload transport rates."

Interpretation: the only source found that ties the volume of bed material reworked per
time directly to ACTIVE thread count. It SUPPORTS exchange rising with ABI, but the ABI
range is small (lab ABI 1-3, A5-A6) and the scaling exponent is not in the abstract.

### A7. Bifurcations of threads wider than the resonant aspect ratio are unbalanced; measured gravel braided threads at bifurcations have W/h ~19-29 (Redolfi, Zolezzi and Tubino 2016)

Source: Redolfi, M., Zolezzi, G., and Tubino, M. (2016), Free instability of channel
bifurcations and morphodynamic influence, J. Fluid Mech. 799, 476-504,
doi:10.1017/jfm.2016.389. Accepted manuscript read from
https://iris.unimore.it/bitstream/11380/1317316/1/31-2016-JFM-Redolfi_Bifo_MorphoInfluence.pdf
(abstract; Sec. 1; Fig. 6 caption; Sec. 5 with Fig. 7 and Table 2).

Source says:
- beta is "the half-width-to-depth ratio". "Only when the aspect ratio of the upstream
  channel of the bifurcation exceeds resonance, is the bifurcation node able to trigger the
  upstream development of a steady alternate bar pattern, thus creating an unbalanced
  configuration." Example: d_s = 0.02, theta_0 = 0.1, r = 0.5: beta_R = 13.4 (Fig. 6).
- Flume (Bertoldi and Tubino 2007) and 19 numerical runs: "nearly the whole set of balanced
  data lie in the sub-resonant region, while the unbalanced data fall in the super-resonant
  domain, independently of the Shields stress" (Fig. 7).
- Table 2 (Ridanna and Sunwapta braided gravel rivers, bankfull, from Zolezzi et al.
  2006): main-channel beta_a = 9.5-14.5; beta_R = 3.8-7.3 (r = 0.3) or 5.3-10.5 (r = 0.6); all
  six bifurcations super-resonant. "bifurcations in braided reaches of gravel-bed rivers,
  where super-resonant conditions are frequently met, are rarely symmetrical."

Interpretation: in full width-to-depth terms, gravel braided threads at bifurcations have
W/h = 2 beta = 19-29 and a resonant threshold W/h of ~8-27. Threads in this range split
unevenly, so one branch keeps most of the bed load, which is the mechanism Ashmore (A6)
proposes for ABI/TBI ~ 0.5. Against the working idea: thread count by W/h overstates the
number of threads that carry and exchange bed load.

### C1. Cross-stream bed-load diffusion length is ~0.02-0.03 grain diameters per unit downstream travel; across a near-threshold channel the local flux falls exponentially with bed elevation, e-folding over 0.12 grain diameters (Abramian, Devauchelle, Seizilles and Lajeunesse 2019; Seizilles et al. 2014 as cited there)

Source: Abramian, A., Devauchelle, O., Seizilles, G., and Lajeunesse, E. (2019), Boltzmann
distribution of sediment transport, Phys. Rev. Lett. 123, 014501. Read in full from arXiv
1907.01880v1 (https://arxiv.org/pdf/1907.01880v1): Eqs. 1-9, Table I, Figs. 2 and 4.
Seizilles, G., Lajeunesse, E., Devauchelle, O., and Bak, M. (2014), Cross-stream diffusion
in bedload transport, Phys. Fluids 26, 013302: NOT READ; its value is quoted from Abramian
et al.

Source says:
- Laminar flume (water-glycerol, Re < 250), resin grains d_s = 827 um; Q_s 19-42 grains/s;
  slopes 0.69-0.88%.
- Fickian cross-stream flux (Eq. 1) q_d = -l_d dn/dy with n the surface density of moving
  grains; fitting sigma_y^2 = 2 l_d (x - x_0) to tracked trajectories: l_d = (0.024 +/-
  0.002) d_s (Eq. 2). "Tracking resin grains in a water flume, Seizilles et al. found
  l_d ~ 0.03 d_s".
- Gravity-induced flux q_g = -alpha q_s dh/dy (Eq. 6). Balance gives (Eq. 7) q_s(y) = q_0
  exp(-h(y)/lambda_B), h the bed elevation, lambda_B = l_d/alpha; fitted lambda_B = 0.10 mm
  = (0.12 +/- 0.02) d_s (Eq. 9), alpha ~ 0.2.
- "we suggest that the scale of lambda_B is inherited from the roughness of the underlying
  granular bed ... To support this hypothesis, however, we would need more experiments with
  different grains and fluids."

Interpretation (Andy's H/D idea):
- This is the only measured law found that makes bed-load flux an explicit function of
  height above the lowest bed in grain diameters. Taken literally, the flux at a level H
  above the thalweg is exp(-H/(0.12 d)) of the thalweg flux: e^-8 ~ 3e-4 at H = 1 d, and
  essentially zero at H of several d. So in a near-threshold channel, bed load reaching a
  bank top is negligible unless H is a fraction of a grain diameter, which means a channel
  whose banks have been buried. This SUPPORTS H/D as the control, with a very short decay
  length; it is laminar, single-size, and at threshold, so its transfer to turbulent gravel
  at 1.2 tau*_c is untested.
- Diffusion length per unit travel 0.024 d_s means that a grain traveling one channel width
  b drifts sideways by sigma_y = sqrt(2 x 0.024 d_s b) (my arithmetic); for b = 100 m,
  d_s = 0.1 m, sigma_y ~ 0.7 m, much less than b. Diffusion alone does not carry bed load out
  of a channel; it needs the bars and bank erosion of B4-B5.

### C2. Vertical length scales of bed load: bed layer 2 D (Einstein 1950); hop height 1.44 D (tau*/tau*_c - 1)^0.5, max ~5 D (Sklar and Dietrich 2004); flight length grows from ~1 D at threshold (Lajeunesse et al. 2010)

Sources (all local PDFs, read this session):
- Einstein, H. A. (1950), The bed-load function for sediment transportation in open channel
  flows, USDA Tech. Bull. 1026. Glossary and the bed-layer section.
- Sklar, L. S., and Dietrich, W. E. (2004), A mechanistic model for river incision into
  bedrock by saltating bed load, Water Resour. Res. 40, W06301, doi:10.1029/2003WR002496.
  Secs. 3.3-3.4, Eqs. 12-13, Table 1, Fig. 7.
- Lajeunesse, E., Malverti, L., and Charru, F. (2010), Bed load transport in turbulent flow
  at the grain scale: experiments and modeling, J. Geophys. Res. 115, F04001,
  doi:10.1029/2009JF001628. Abstract; [34]; Eqs. 29, 33-34.
- Wiberg, P. L., and Smith, J. D. (1985), A theoretical model for saltating grains in water,
  J. Geophys. Res. 90(C4), 7341-7354. Opened; heights shown in Figs. 6-13 against Abbott and
  Francis (1977) data; no closed-form height law extracted (it is one of the data sources
  in Sklar and Dietrich's compilation).

Source says:
- Einstein: "Bed layer: A flow layer, 2 grain diameters thick, immediately above the bed";
  "The flow layer at the bed in which the mixing length is so small that suspension becomes
  impossible has been found to be about 2 grain diameters thick."
- Sklar and Dietrich, compilation of seven experimental studies plus Wiberg and Smith (1985):
  "Maximum observed hop heights are about five particle diameters, for large excess shear
  stresses." Eq. 12: H_s/D_s = 1.44 (tau*/tau*_c - 1)^0.50. Eq. 13: L_s/D_s = 8.0
  (tau*/tau*_c - 1)^0.88; these "should not apply when the transport mode shifts from bed
  load to suspended load."
- Lajeunesse et al.: flume, D = 1.15-2.6 mm, H/D ~ 4-8; heights not measured ("Measurements
  of the vertical velocity component and of the saltation height were therefore not
  feasible"); most probable flight length <L>/D = (70 +/- 2) (u* - u*_c)/V_s (Eq. 29), V_s =
  sqrt(R g D); "at threshold, the flight length is on the order of one particle diameter";
  transverse particle velocities are Gaussian about zero.

My arithmetic at FluvTree's tau*/tau*_c = 1.2: H_s = 1.44 x 0.2^0.5 D = 0.64 D; L_s = 8.0 x
0.2^0.88 D = 1.9 D.

Interpretation: at 1.2 tau*_c gravel saltates less than one grain diameter above the bed
and all bed load lies within Einstein's 2 D bed layer. A bank or bar top more than ~1-2 D
above the local bed is out of reach of ballistic bed load. Combined with C1 (flux e-folds
over 0.12 D of bed elevation, laminar), H/D is physically the right group for whether bed
load can climb onto a surface, and the critical value is of order 1. For a bank height H
of many D, gravel leaves the channel only where the bed has risen to within ~1-2 D of the
bank top (a channel nearly filled), by lateral migration (bank erosion and bar accretion,
B1-B5), or by flows deep enough that the bank top itself is a mobile bed (h - H large
enough that tau* on the bank top exceeds tau*_c).

### A8. Laminar laboratory river: aspect ratio W/D_max grows nearly linearly with sediment discharge from ~4 (no transport) until the channel braids (Popović, Devauchelle, Abramian and Lajeunesse 2021)

Source: Popović, P., Devauchelle, O., Abramian, A., and Lajeunesse, E. (2021), Sediment load
determines the shape of rivers, PNAS 118(49), e2111215118. Read from arXiv 2203.03758v1 PDF
(https://arxiv.org/pdf/2203.03758v1): Sec. I-II and Fig. 3 with caption. Summary already in
PHYSICS.md F14; the aspect-ratio numbers here are new.

Source says:
- d_s = 0.83 mm, laminar; Abramian et al. (2020) runs Q_s = 0-60 grains/s. "Beyond a certain
  value of sediment discharge (about Q_s ~ 90 grains/s), the channel destabilizes into
  intertwined threads that form a braided river."
- "The simple, nearly linear relationship between the aspect ratio and the sediment
  discharge shown in Fig. 3a means that this basic geometric property of the river shape can
  be used to infer the sediment load, at least in the case of straight, laminar, single
  thread rivers." Inert (threshold) rivers have "W/D_max ~ 4".
- Fig. 3a (read from the figure; approximate): W/D_max rises from ~4 to ~10-12 over Q_s/Q*_s
  = 0 to ~0.8, Q*_s ~ 74 grains/s.
- "laminar rivers cannot exist far from the threshold of sediment motion and, thus, cannot
  accommodate a sediment flux (discharge per unit width) larger than a maximum."

Interpretation: in this cleanest case, the largest single-thread aspect ratio is ~2.5-3 times
the threshold aspect ratio (W over maximum depth), consistent with Métivier et al.'s
limit width of 1.7 times threshold (A3) once the accompanying shallowing is included. In
terms of W over mean depth, a Glover-Florey cosine section has mean depth 2/pi of maximum
depth (geometry from memory, UNVERIFIED here), so the limiting W/h_mean would be ~15-19.
This is a laminar, uniform-grain number, far below field single-thread W/h (A1, A2).

### B7. Field and flume: area of planimetric change in a braided gravel river tracks bed-load transport and morphological change, with a common threshold discharge (Middleton, Ashmore, Leduc, Sjogren and Bailey 2019)

Source: Rates of planimetric change in a proglacial gravel-bed braided river: field
measurement and physical modelling, Earth Surf. Process. Landforms (2019),
doi:10.1002/esp.4528 (author list from the brief; not checked against the PDF title page).
Accepted manuscript read from https://uwo.scholaris.ca/bitstreams/6250f610-27a0-4535-8d19-d8541dda6bdf/download
(abstract; results "Bedload Transport Rates vs Planform and Morphological Change", lines
391-415 of the manuscript).

Source says: "there is negligible bedload transport for the gravel size fraction independent
of measurable planimetric change. Consequently, there is also a close correlation between the
area of planform change and bedload transport rate (or mass) for a hydrograph"; the
relation changes "when the main channel is confined against the flume wall ... and the
erosion-deposition exchange of active braiding is modified by pronounced local scour";
threshold ~1.6 L/s (10 m^3/s at field scale) for planimetric change, morphological change and
bed load alike.

Interpretation: consistent with an epsilon-type proportionality between lateral change and
bed-load flux in a braided river (B1), with no thread-count term tested. Confinement
against a wall (one thread pinned) changes the relation, which hints that the exchange per
unit load depends on how free the threads are to migrate.

<!-- END FINDINGS -->

## Synthesis (interpretation, built on A1-A8, B1-B7, C1-C2)

**A. Thread count and the limiting aspect ratio of one thread.**
- Best-supported closed form: Crosato and Mosselman (2009), m = (beta/pi) sqrt((b - 3)
  f(theta) C_f), linear in beta = W/h; channels = (m + 1)/2. Braiding from W/h ~ 50 (field;
  Fredsoe 60, Rosgen 40 as quoted there). Validated to W/h = 100 (about 3-4 channels); above
  that it overpredicts badly: the Upper Indus belt at W/h 1300-2800 has ~9 channels where
  linear scaling gives 25-85.
- Threshold-channel theory (A3, A8) gives the self-similar thread: width and depth both ~
  Q^1/2, so thread W/h is independent of thread discharge and belt W/h = n (W/h)_thread is an
  identity for equal threads. A loaded thread splits at ~1.7 times the threshold width
  (lab, Stebbings data); braided lab threads average 1.87 times threshold width; laminar
  single threads reach W/D_max ~ 10-12 (W/h_mean ~ 15-19) before braiding.
- Field single-thread number, as measured thread W/h: gravel (Bayanbulak) median ~50,
  quartiles 27-97, braided and meandering threads indistinguishable (A2); sand (Kosi)
  median ~90 (A4); gravel braided threads at bifurcations 19-29, with a resonant threshold
  of 8-27 (A7).
- Number for the brief: limiting W/h of one gravel thread ~ 50 (range ~25-100), with the
  lab lower bound ~15-20 and the bar-theory onset of braiding at ~50-60.
- For a cobble belt at W/h ~ 500: n ~ 500/50 = 10 by the identity; ~2-3 by the Indus
  ratio; ACTIVE threads (those carrying bed load) 1-3 in every flume (A5, A6), ~0.4-0.5 of
  the wetted count, because bifurcations of super-resonant threads are unbalanced (A7) and
  splitting at fixed slope drops each thread below threshold (Ashmore, A6).

**B. Exchange or mobility against thread count.**
- In Wickert et al. (2013) normalization, epsilon (= Xi) is defined on the summed wetted
  width of all threads and the summed planform change. Equal threads each exchanging at
  epsilon_1 give epsilon_belt = n epsilon_1 exactly (B1). So the working idea's "n times as
  often" is what the definition implies; the measured braided-vs-single-thread ratio at
  fixed water and sediment input is 2.6 (BV-1 1.02 vs BV-2 0.39), confounded with
  vegetation.
- Grain-scale support: grains leave the active channel for a bar about once per bar or
  confluence-diffluence spacing (75% on the first bar, Pyrce and Ashmore 2003; 81% at bars
  in braided flumes, Kasprak et al. 2015). Exchange per unit length therefore scales with the
  number of bar units per unit length, which rises as threads narrow. Active width and
  volume reworked rise with ACTIVE braiding index (Peirce et al. 2018, abstract).
- Against: Bufe et al. (2019): reworked volume rate is set by water discharge and grain size
  and is nearly independent of sediment discharge (alpha ~ -1), so the exchanged FRACTION
  falls as the load rises; lateral yield scales with system width^0.6, not width^1 (B3).
  Andy's 2009 draft found braiding index did not improve the flux-migration relation (B2,
  small data set). No source measured epsilon against n directly.
- The cap epsilon <= 1: not stated anywhere read; BV-1 sits at 1.02. UNTESTED.

**C. H/D.** Supported as the right dimensionless group with a critical value of order one:
bed load lives within ~2 D of the bed (Einstein's bed layer), hops 0.64 D at 1.2 tau*_c
(Sklar and Dietrich Eq. 12; max ~5 D at large excess stress), and across a near-threshold
section the flux decays as exp(-dz / (0.12 D)) with bed elevation (Abramian et al. 2019,
laminar). Lateral diffusion length is 0.024-0.03 D per unit downstream travel. So gravel
does not climb a bank of many D; it leaves the channel by bank erosion and bar accretion
(lateral migration) or when the bed has risen to within ~1-2 D of the bank top. Field
evidence of gravel spilling overbank once the bed rose is in FIELD.md F6 (Chehalis).

**Verdict on the working idea.**
- "Exchange grows with thread count": SUPPORTED in form by the definition of epsilon on
  total width (B1) and by the bar-stop mechanism (B4-B5), with one confounded factor-2.6
  measurement; NOT TESTED directly anywhere; CONTRADICTED in its implication that a larger
  oversupply raises exchange, since lateral reworking is nearly independent of sediment
  supply (B3). If used, the n should be the ACTIVE thread count (1-3), not the wetted count.
- "Capped at 1": no support or refutation found. The linear n Xi and 1 - (1 - Xi)^n differ
  only when n Xi is order one; with field Xi 0.004-0.15 and active n 1-3, n Xi <= 0.45.
- "n from belt W/h over a limiting single-thread W/h": SUPPORTED as an identity for
  self-similar threshold threads and by Crosato and Mosselman to W/h ~ 100; the limiting
  W/h is ~50 for gravel (field), ~15-20 in laminar lab channels. It overpredicts at large
  W/h (Indus), and overpredicts the active count everywhere.

## Sources checked (including dead ends)

- READ, local full text: Crosato and Mosselman 2009 (A1); Métivier et al. 2016 incl. Tables
  1-4 as rendered images (A2); Bertoldi, Zanoni and Tubino 2009 incl. Table I (A5); Ashmore
  2009 (A6); Wickert et al. 2013 (B1); Wickert and Paola 2009 draft (B2); Pyrce and Ashmore
  2003 (B4); Sklar and Dietrich 2004; Lajeunesse, Malverti and Charru 2010; Wiberg and Smith
  1985 (figures only); Einstein 1950 (C2).
- READ, web full text: Métivier, Lajeunesse and Devauchelle 2017 (ESurf PDF, A3); Gaurav et
  al. 2015 (ESurf PDF, A4); Redolfi, Zolezzi and Tubino 2016 (accepted manuscript, IRIS
  Unimore, A7); Bufe et al. 2019 (GFZ PDF, B3); Abramian et al. 2019 (arXiv 1907.01880, C1);
  Popović et al. 2021 (arXiv 2203.03758, A8); Middleton et al. 2019 (UWO accepted manuscript,
  B7).
- ABSTRACT ONLY (OpenAlex): Kasprak et al. 2015 (B5); Peirce, Ashmore and Leduc 2018 (B6);
  Egozi and Ashmore 2009 ("At equilibrium, the ratio of active to total braiding intensity
  stabilized at about 0.4"); Redolfi, Tubino, Bertoldi and Brasington 2016 WRR
  (doi:10.1002/2015WR017918: elevation-distribution index; "U shape for typical
  single-thread confined channels and a Y shape for multithread reaches"; 58 flume runs and
  three gravel braided rivers; Wiley PDF returned 403); Limaye 2020 (channel-belt width ~
  Q^0.55 in natural cases); Lauer and Parker 2008 WRR (suspendible sediment only: overbank
  deposition balanced by migration removal; not bed load); Crosato and Mosselman 2020
  (Water 12, 596, review; MDPI returned 403 and HTML instead of PDF); Seizilles et al. 2014
  (Phys. Fluids, doi:10.1063/1.4861001: lateral spreading "is the manifestation of a random
  walk"; HAL copy hal-01500382 not opened).
- From earlier notes, not redone: EXPERIMENTS.md E1, E5, E6, E9, E17, E18, E19 (Cazanacli et
  al. 2002 abstract), E16 (Ashworth et al. 2004, 2007 abstracts), E23, E27; FIELD.md F6
  (Nelson and Dube 2015, gravel overbank), F8 (Constantine et al. 2014), F17 (superseded by
  B3); PHYSICS.md F12-F14.
- NOT READ: Parker 1976 (JFM 76, 457; criterion read only as quoted in Crosato and Mosselman
  Eq. 25 and Métivier 2017 Eq. B1); Fredsoe 1978 (value 60 read only as quoted); Engelund
  and Skovgaard 1973; Colombini, Seminara and Tubino 1987 (no beta_c number obtained; OpenAlex
  title search returned other papers); Seizilles et al. 2013 (PRE 87, 052204); Abramian,
  Devauchelle and Lajeunesse 2019 JFM (streaks) and 2020 PRE (data set on Harvard Dataverse
  doi:10.7910/dvn/yqgmpb, not opened); Gaurav et al. 2017; Egozi and Ashmore 2008; Ashmore
  2013 review; Leduc et al. 2019; Vázquez-Tarrío et al. 2019 (OpenAlex search found nothing
  matching); Ashmore et al. 2011 beyond EXPERIMENTS.md E5; van Rijn 1984 Part I (bed-load
  layer; only Parts II and III are in the local library); Niño and García (not in library,
  not searched further).
- Dead ends: OpenAlex free-text search is unreliable for 1970s-80s JFM papers (returned
  Crosato and Mosselman for Parker, Fredsoe and Engelund queries); arXiv author search
  "Devauchelle" listed no Seizilles 2013/2014 preprints; web search for gravel overbank
  splays against bank height found no quantitative study (a Kyoto flume paper,
  doi-less repository link repository.kulib.kyoto-u.ac.jp/.../jsr.2023.029.pdf, not opened);
  a second MDPI download attempt with browser headers was blocked by the permission system
  and not retried.

STATUS: COMPLETE (2026-12-06)

