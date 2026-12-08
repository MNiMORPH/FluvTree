# Is each thread of a braided gravel river a threshold channel? Shields stress of individual threads

STATUS: COMPLETE (2026-12-06)

Question: Parker (1978) gives bankfull bed Shields stress ~ (1 + epsilon) tau*_c, epsilon ~ 0.2,
for a self-formed single-thread gravel channel. Does each thread of a braided gravel river hold
this locally? Related notes: THREADS.md (thread count, aspect ratio; findings A2-A6 there are cited
here, not repeated), EXPERIMENTS.md, FIELD.md.

Conventions: tau* = Shields number; tau*_c = critical; "ratio" = tau*/tau*_c. "My computation" and
"Interpretation" mark my own work, separate from what the source reports.

## Findings

### T1. Field gravel threads, Bayanbulak (Métivier et al. 2016): thread depth and slope "compare well with the threshold theory", threads wider; my per-thread Shields numbers span 0.1-11 times critical, median ~0.8

Source: Métivier, F., Devauchelle, O., Chauvet, H., Lajeunesse, E., Meunier, P., Ashmore, P.,
Blanckaert, K., Zhang, Z., Fan, Y., Liu, Y., et al. (2016), Geometry of meandering and
braided gravel-bed threads from the Bayanbulak Grassland, Tianshan, P. R. China, Earth Surf.
Dynam. 4, 273-283, doi:10.5194/esurf-4-273-2016. Local PDF read in full:
~/Dropbox/references/Métivier et al. - 2016 - Geometry of meandering and braided gravel-bed threads
from the Bayanbulak Grassland, Tianshan, P. R. China.pdf (abstract; Secs. 2-7; Eqs. 2-8; Tables
1-4; Figs. 7-9). Author list from the HAL cover page.

Source says:
- Thread = wetted channel at the time of measurement; campaigns July 2012 and July 2013 "during
  the high-flow season" (Sec. 3). No bankfull or formative flow is defined per thread. Slope by
  theodolite over 100 m to >3 km, uncertainty ~5e-4; d50 and d90 from surface counts.
- Abstract: "Their depths and slopes compare well with the threshold theory, but they are wider
  than predicted by this theory."
- Threshold theory (Glover-Florey) with theta_t ~ 0.04, C_f ~ 0.1, mu ~ 0.7 (Eqs. 2-5). Table 4,
  means of log10 of the detrended quantities (d50): braided W* 0.7, H* -0.2, S* 0.5; meandering
  W* 0.6, H* -0.1, S* 0.4; GBR (literature single threads plus Sunwapta threads) W* 0.3, H* -0.2,
  S* 0.7. SD of log10 S* is 0.7 for Bayanbulak.
- "On average, the Bayanbulak threads are wider, shallower and steeper than the corresponding
  threshold thread." "The means of the rescaled distributions of width, depth and slope all fall
  about 1 order of magnitude away from one, and their dispersion around this mean is also about
  1 order of magnitude" (Sec. 6). Braided and meandering cannot be distinguished at 95%.
- Hypothesis: "bedload transport causes the threads to be wider than predicted by the threshold
  theory"; "a heavier sediment load tends to increase the aspect ratio of a thread ... This
  proposition remains speculative" (abstract, Sec. 7).
- The paper reports no Shields stress per thread.

My computation (script /tmp/claude-1000/-home-awickert-models-FluvTree/3a19f76b-4432-4709-9390-40d67e5302d9/scratchpad/shields_met16.py on rows parsed
with pdftotext -raw from Tables 1-2; 96 rows parsed, 57 braided and 39 meandering, against 53 and
39 stated, no duplicate codes, so 4 rows may be misassigned): tau* = H S / (1.65 d50), H = the
table's mean depth (W H = wetted area to within rounding, so H is mean depth, not maximum).
- Braided threads, d50: median tau* = 0.031, IQR 0.013-0.071, range 0.003-0.45. Against
  theta_c = 0.04: median ratio 0.77, IQR 0.33-1.77; 40% of threads above 1.
- Meandering threads: median tau* = 0.025, IQR 0.011-0.056; median ratio 0.62.
- Larger braided threads sit higher: upper half by Q, median tau* 0.071 (ratio ~1.8); lower half
  0.016 (ratio ~0.4). The four ADCP braided threads with Q = 26-51 m3/s (codes 646, 649, 652,
  655; H 0.59-0.68 m, S 0.012, d50 0.011 m) give tau* 0.39-0.45, about 10 times critical.
- With d90 in place of d50, median braided tau*_90 = 0.009 (all below 0.05).

Interpretation: at the formative-flow level the test is weak, because these are July
high-flow snapshots of wetted threads, not bankfull, and the Shields number depends on S and
d50 measured with large error (S* SD = 0.7 in log10). With that caveat, individual gravel
threads center on the threshold to within a factor of ~2 (median ratio 0.6-0.8, IQR spanning
0.3-1.8), consistent with "near threshold" but NOT with a tight 1.2. The scatter is an order of
magnitude, and the largest braided threads sit well above threshold. The Bayanbulak threads
match the threshold scaling in form (W, H ~ Q^0.5 approximately; fitted exponents 0.32 and 0.44,
Table 3), and they are wider than threshold, which the authors attribute to bed load.

### T2. Review (Phillips et al. 2022): the braided-thread evidence for "1 + epsilon" is one laboratory run (Reitz 2014) and one sand-bed field site (Gaurav 2015); lab channels cannot exceed ~1.22 tau_c on the bed before splitting (from Abramian 2020)

Source: Phillips, C. B., Masteller, C. C., Slater, L. J., Dunne, K. B. J., Francalanci, S.,
Lanzoni, S., Merritts, D. J., Lajeunesse, E., and Jerolmack, D. J. (2022), Threshold constraints
on the size, shape and stability of alluvial rivers, Nat. Rev. Earth Environ. 3, 406-419,
doi:10.1038/s43017-022-00282-z. Local PDF read: ~/Dropbox/references/Phillips et al. - 2022 -
Threshold constraints on the size, shape and stability of alluvial rivers(2).pdf (main text,
pp. 409-414, Box 1, Fig. 3 caption, reference list). The file without "(2)" is the supplement only.

Source says:
- 1 + epsilon model: "tau = (1 + epsilon) tau_c ... Parker ... tau ~ 1.2 tau_c; that is,
  epsilon ~ 0.2"; Box 1 sets epsilon = 0.2 "as it provides good predictions for natural rivers".
- Laminar laboratory model (ref. 36, Abramian et al. 2020): raising sediment discharge raises
  W/H and slope "away from the threshold state ... However, the stress on the riverbed cannot
  exceed a value 22% higher than the critical value for sediment motion. This limited stress
  range bounds the intensity of the sediment flux, and thus forces the river to widen as its
  sediment load increases. Experiments show that, above this 22% value, a single channel
  destabilizes into multiple near-threshold threads akin to a braided river" (refs. 36, 38,
  85-88 = Abramian 2020; Métivier 2017; Stebbings 1963; Parker 1976; Reitz 2014; Gaurav 2015).
- Global gravel database: bankfull tau* "cluster around tau_c ... the scatter around this trend,
  however, is more than an order of magnitude"; with measured tau_c (<8% of rivers, ref. 52 =
  Phillips and Jerolmack 2019, WRR 55, 11316) "tau_bf = 1.19 tau_c ... scatter was reduced to the
  range tau_c <= tau_bf < 2 tau_c". Salmon River example: average tau_bf/tau_c = 1.17 (Fig. 3c).
- Braided rivers: "a laboratory experiment demonstrated that the average geometry of a thread
  conformed to the near-threshold model, despite the braided threads' high mobility" (ref. 87,
  Reitz 2014); "field observations of a braided river found that the individual threads were,
  on average, each near-threshold channels" (ref. 88, Gaurav et al. 2015, Kosi, sand bed).
- Data caveat (supplement): USGS gage sites "typically precluding braided rivers".

Interpretation: the review asserts the braided-thread claim on two sources, neither of which is
a gravel field test of a Shields ratio, and the gage database behind tau_bf = 1.19 tau_c
excludes braided rivers. The 22% ceiling is a laminar laboratory result for a single channel,
and it is the splitting criterion, not a measured thread value. Gaurav 2015 itself (THREADS.md
A4) found Kosi threads twice as wide, eight times shallower and ~25 times steeper than
threshold, so "near-threshold on average" there refers to the scaling, not to a Shields ratio
near 1.2.

### T3. Single-thread context (Phillips and Jerolmack 2016): U*bf/U*c = 1.3 on average along the Mameyes; the formative flood sits at U*/U*c ~ 1.1; no braided rivers

Source: Phillips, C. B., and Jerolmack, D. J. (2016), Self-organization of river channels as a
critical filter on climate signals, Science 352, 694-697, doi:10.1126/science.aad3348. Local PDF
read (pp. 694-696).

Source says: near-threshold channel "U*/U*c ~ 1.1" (note: shear velocity ratio, so Shields
ratio ~1.2); Mameyes "<f(U* >= U*c)>/U*c = 0.38/0.35 = 1.1"; floods restricted to "U*c <= U* <=
2 U*c"; downstream "<U*bf/U*c> = 1.3" (shear velocity; Shields ratio ~1.7). The word "braid" does
not occur in the paper.

Interpretation: single-thread gravel rivers only; relevant as the reference value, not as a
thread test. Note the conversion: a shear-velocity ratio of 1.1 is a Shields ratio of 1.21.

### T4. High supply raises the bankfull Shields ratio of gravel rivers: median 2.35 (West Coast, high erosion) against 1.03 elsewhere (Pfeiffer, Finnegan and Willenbring 2017); no thread-level data

Source: Pfeiffer, A. M., Finnegan, N. J., and Willenbring, J. K. (2017), Sediment supply
controls equilibrium channel geometry in gravel rivers, PNAS 114(13), 3346-3351,
doi:10.1073/pnas.1612907114. Local PDF read (abstract; pp. 3346-3350; Materials and Methods,
Eqs. 1-2).

Source says:
- tau*_bf = rho R_bf S / ((rho_s - rho) D50) (Eq. 1), D50 of the bed surface, normalized by a
  slope-dependent tau*_c = 0.15 S^0.25 (Eq. 2, Lamb et al. 2008 form).
- 341 gravel reaches (n = 96 West Coast, 245 other): median tau*_bf/tau*_c 2.35 vs 1.03
  (Welch P = 3e-12); with depth in place of R_bf, 2.81 vs 1.12. Significant correlation with
  upstream 10Be erosion rate; armor ratio falls as tau*_bf/tau*_c rises.
- "Threshold channels may therefore simply reflect settings with low sediment supplies."
  "bankfull stresses can be, and are, maintained well above critical where sediment supplies
  are sufficiently high to require it." "bank cohesion, although likely not responsible for
  driving increases in tau*_bf/tau*_c, is likely required to stabilize the banks of
  above-threshold channels." Introduction: "Rivers with very high sediment supply are often
  braided".
- Reaches selected as primarily alluvial; planform is not reported as a variable, and no
  braided threads are analyzed separately.

Interpretation: this is the reach-scale (single-thread dominated) statement that high supply
moves the ratio from ~1.0 to ~2.4, achieved by surface fining rather than by geometry alone.
For braided threads it is indirect: the authors tie above-threshold stress to bank strength,
and braided threads have the weakest banks, so the same supply may instead go into widening and
splitting (Métivier 2017; Abramian 2020). Untested for threads.

### T5. Braided gravel rivers treated as an ensemble: reach-averaged stress ~1.4 tau_c fits braided rivers best, not 1.2; Parker's hypothesis not expected "locally in every channel" (Paola and Mohrig 1996)

Source: Paola, C., and Mohrig, D. (1996), Palaeohydraulics revisited: palaeoslope estimation in
coarse-grained braided rivers, Basin Research 8, 243-254, doi:10.1046/j.1365-2117.1996.00253.x.
Local PDF read (abstract; pp. 248-252, Eqs. 8-11, Figs. 4-6).

Source says:
- "In natural rivers, conditions of bedload-dominated transport and noncohesive banks are
  nearly always associated with braiding. ... One would not expect Parker's
  equilibrium-channel hypothesis to apply locally in every channel, but the average conditions
  over an ensemble of channels might approach the equilibrium condition." (p. 249)
- Eq. 10: S_est = (1 + e)(s - 1) tau*_c D50 / <h>, angle brackets = spatial average; e = 0.2,
  tau*_c = 0.047 gives S_est = 0.094 D50/<h> (Eq. 11).
- Test on Church and Rood (1983), gravel D50 > 8 mm, 2-year or floodplain-bankfull depths:
  anastomosed, braided/anastomosed or braided planforms, S_est/S geometric mean 0.79 (geometric
  SD 1.66); adding split channels with unstable, aggrading, torrent or distributary behavior,
  0.91 (SD 1.72); relaxed selection 1.20 (SD 2.08); cohesive or bedrock banks 1.34 (SD 2.27);
  meandering, sinuous or canal 0.87 (SD 2.94).
- "For these two sets Eq. (11) underpredicts the slope by a factor of 0.85, suggesting that the
  optimal value for e in Eq. (10) is 0.4 rather than 0.2. ... Part or all of this difference
  could be accounted for by weak form resistance due to bar topography." Abstract: "this
  boundary shear stress is equal to about 1.4 times the critical shear stress for movement of
  the median-sized clast of the surface layer."

Interpretation: the strongest field calibration for braided gravel rivers, but at reach scale
(depth averaged over the braid, whether per thread or per section is set by Church and Rood's
compilation, not stated here). Best-fit ratio 1.4 (e = 0.4), with a factor ~1.7 scatter in
slope, so a Shields ratio uncertain by a similar factor. It is evidence that the 1 + epsilon
idea works for a braided reach on average with a somewhat larger epsilon; it is not a per-thread
test, and the authors explicitly do not expect it to hold thread by thread.

### T6. Classification by Shields number at channel-forming flow: cobble threshold channels "0.04+", gravel braided channels "up to 0.15" (Church 2006)

Source: Church, M. (2006), Bed material transport and the morphology of alluvial river channels,
Annu. Rev. Earth Planet. Sci. 34, 325-354, doi:10.1146/annurev.earth.33.092203.122721. Local
PDF read (Table 1 with footnotes, pp. 327-336; the planform passage p. ~340).

Source says:
- Table 1 (after Schumm 1963 and Dade and Friend 1998), Shields number "Values apply to
  channel-forming (i.e., flood) flows": threshold channel, cobble-gravel, "0.04+", "single
  thread or wandering", w/d > 20; threshold channel, sandy-gravel to cobble-gravel, "up to
  0.15", "single thread to braided", "w/d very high (>40)"; transitional 0.15-1.0.
- "bed material transport is restricted to conditions near threshold (O[0.01 <= tau* <= 0.1])".
- "It appears as if the driving force for sediment transport in bed load-dominated channels
  never rises far above the threshold for motion (see Parker & Klingeman 1982, Wilcock &
  McArdell 1997)."
- "If the imposed sediment concentration is greater than can be moved on the available
  gradient, then the channel must deposit part of its load and it will generally aggrade and
  braid. Bed load-transporting channels may also braid at grade when banks are noncohesive".

Interpretation: a classification, not a thread measurement. It places braided gravel channels
at tau* up to ~0.15 at formative flow, i.e., up to ~3-4 times a critical value of 0.04-0.045,
above the cobble single-thread class. Whether the 0.15 is a thread value or a section mean is
not stated.

### T7. Laboratory gravel braids: section-averaged Shields stress 1.2-2.1 times critical (median ~1.45) at equilibrium (my computation from Ashmore 1988); single gravel channels "say 1.4 times critical" (Ashmore 2009)

Source: Ashmore, P. E. (1988), Bed load transport in braided gravel-bed stream models, Earth
Surf. Process. Landforms 13, 677-695, doi:10.1002/esp.3290130803. Local PDF read (pp. 678-685,
Tables I-II, Fig. 4, Eq. 4; Discussion pp. 692-693). Also Ashmore (2009), Can. J. Civ. Eng. 36,
1656-1666 (local PDF, Sec. 2.3), already summarized in THREADS.md A6.

Source says (1988):
- Flume 10 m x 2 m, sand-granule mixture D50 = 1.16 mm (D90 4 mm), Froude-scaled ~1:20, sediment
  recirculated, 60 h runs; ten runs, Q = 1.2-4.5 L/s, flume slope 0.010-0.015 (Table I).
- Individual channels in model and Sunwapta River prototype: Fr 0.56-0.93 (lab), 0.41-1.08
  (field); h/D50 3.2-13.4 (lab, mean 6.9), 1.9-12.2 (field, mean 5.2) (p. 679).
- "At any one time there were often only one or two channels that could be seen to be
  transporting bed load ... averaged from 1.3 (run 7) to 2.4 (run 2)" (p. 680).
- Table II: mean width 0.38-1.06 m, mean depth 7.7-12.1 mm.
- Transport fitted to the section-averaged tau* with tau*_c taken as 0.045: q_b* = 3.11 (tau* -
  0.045)^1.53 (Eq. 4), axis of Fig. 4 spans tau* ~0.033-0.2; Meyer-Peter and Muller (0.047)
  fits better than Parker (0.03).
- Discussion: "an approach in which calculations are made separately for each channel may prove
  more accurate"; braiding lowers capacity at fixed stream power (EXPERIMENTS.md E4).
Source says (2009): "If the channel begins with shear stress, say 1.4 times critical, (typical
for single gravel-bed rivers) ... then very few subdivisions can occur before the channel can no
longer transport bed material supplied from upstream."

My computation (1988, Table I slope x Table II mean depth / (1.65 x 1.16 mm)): section-mean
tau* = 0.055-0.095, median 0.065; over 0.045, 1.23-2.11, median 1.45 (run 4b, a 1.1-thread
state, is the 2.11). Caveats: flume slope used for S, mean depth averaged over all wetted
channels including inactive ones, so active-thread stress is higher than this.

Interpretation: the laboratory braid as a whole sits at ~1.2-1.7 times critical, a little above
Parker's 1.2, but the stress is carried by 1.3-2.4 active threads whose own values are not
reported. Ashmore's own framing (2009) is that a gravel channel near 1.2-1.4 times critical
cannot subdivide far, which is the same constraint as Abramian's 1.22 ceiling read the other way.

### T8. Laboratory and Sunwapta field: only one or two threads carry bed load; a panel model with a single critical Shields value of 0.06 reproduces active width (Ashmore, Bertoldi and Gardner 2011)

Source: Ashmore, P., Bertoldi, W., and Gardner, J. T. (2011), Active width of gravel-bed
braided rivers, Earth Surf. Process. Landforms 36, 1510-1521, doi:10.1002/esp.2182. Local PDF
read (methods; Sunwapta model results; Figs. 11-12; discussion pp. 1517-1519).

Source says:
- "The field surveys confirm that activity is always restricted to only a small portion of the
  overall wetted width of the river, is usually limited to only one or two anabranches".
- Panel model, horizontal water surface across the section, uniform grain size, critical
  Shields 0.06; D50 of 60 mm matches active width above 14 m3/s. "In the braided Tagliamento
  River, Mao and Surian (2010) found partial mobility up to a Shields number of 0.1. Thus, for
  morphological activity the threshold Shields parameter may be higher than that for grain
  entrainment."
- Sunwapta measurements "very close to the lower limit of bed activity".

Interpretation: the active threads of a gravel braid are the ones above threshold; the many
others are below it at the same stage. So at a given flow the population of threads is NOT
uniformly at 1.2: a few are above, most below. A thread-by-thread 1.2 can hold only for each
thread at its own formative stage, which the braid reaches at different times.

### T9. Laboratory braided threads: channel-center Shields stress ~1.3 tau*_c, averaged over ~100 cross-stream profiles per width class (Reitz et al. 2014)

Source: Reitz, M. D., Jerolmack, D. J., Lajeunesse, E., Limare, A., Devauchelle, O., and
Métivier, F. (2014), Diffusive evolution of experimental braided rivers, Phys. Rev. E 89,
052809, doi:10.1103/PhysRevE.89.052809. Local PDF read (Secs. II-III, Eq. 1, Fig. 4, Sec. VI).
Setup is in EXPERIMENTS.md E9 (glass beads 0.261 mm, h ~1 mm, Re = 250, slope free to
equilibrate).

Source says:
- tau* = sqrt((hS/(R d_s))^2 + sin^2 phi) / cos phi (Eq. 1), local depth h, cross-stream slope
  phi, computed at each point and "averaged ... across the channels".
- "average instantaneous Shields stress values were approximately constant with a value tau* ~
  0.06-0.08 across most of the channel, with a decline at the outer margins". "Assuming the
  threshold Shields stress for our experiments to be approximately tau*_c = 0.05 ... the
  calculated Shields stress in the channel center was on average higher than threshold by a
  factor of approximately tau* = 1.3 tau*_c. These results are consistent with theory and field
  measurements for single-channel gravel rivers, which found a narrow range for the prefactor of
  1.2-1.4". "Although individual channels in the braided river are constantly changing shape
  through scour and fill, these appear to be fluctuations around a robust equilibrium geometry
  that becomes apparent when many individual channel geometries are averaged together."
- Conclusion: "individual channels are threshold equilibrium channels".

Interpretation: the one direct per-thread Shields measurement found, and it SUPPORTS the
hypothesis in the lab: ~1.3 times an assumed (not measured) tau*_c of 0.05, under constant
discharge (so "formative flow" = the run discharge), in a near-laminar, uniform-bead system.
The 1.3 depends linearly on the assumed 0.05. It is an ensemble average; individual threads
fluctuate around it.

### T10. Laminar laboratory single threads stay within ~0.2-0.3 of threshold for any sediment load and braid when the load exceeds what that ceiling allows (Abramian, Devauchelle and Lajeunesse 2020; Popović, Devauchelle, Abramian and Lajeunesse 2021)

Sources:
- Abramian, A., Devauchelle, O., and Lajeunesse, E. (2020), Laboratory rivers adjust their shape
  to sediment transport, Phys. Rev. E 102, 053101, doi:10.1103/PhysRevE.102.053101. Open
  copy read: https://hal.archives-ouvertes.fr/hal-02987014/document (Secs. I-III, Sec. on
  Shields estimate, Conclusion, Fig. 9).
- Popović, P., Devauchelle, O., Abramian, A., and Lajeunesse, E. (2021), Sediment load
  determines the shape of rivers, PNAS 118, e2111215118. Read as arXiv:2203.03758v1 (abstract;
  Secs. II, V-VI; Discussion).

Source says:
- Abramian: "Most rivers, however, carry some sediment, and their bed is therefore above the
  threshold of motion. These so-called 'active' rivers are generally wider, shallower, and
  steeper than predicted by the threshold theory, and destabilise into braids beyond a critical
  sediment load." "Beyond a sediment supply of about 1.5 g/min, the river destabilises into a
  braid of intertwined, active channels." From the measured flux and the linear law q_s =
  q_0 (theta - theta_t) (theta_t = 0.167, laminar): theta "exceeds its threshold value by less
  than 0.3 theta_t". "a river accommodates a larger sediment discharge by widening its center,
  where transport occurs, while narrowing its banks." "In nature, the shear stress on the bed of
  a river seldom exceeds the threshold by more than 10 %" (cited, not shown).
- Popović abstract: "we confirm the hypothesis, originally proposed by Parker, that rivers are
  restricted to exist close to the threshold of sediment motion (within about 20%). This limit is
  set by the fluid-sediment interaction and is independent of the water and sediment load
  carried by the river. Thus, as the total sediment discharge increases, the intensity of
  sediment flux ... saturates, and the river can only transport more sediment by widening."
  Sec. VI: "a fluid-induced stress on the river bottom that is about 22% higher than critical";
  maximum distance to threshold D_max,c - mu_t ~ 0.22 (mu_t = 0.9). Discussion: the
  characteristic load Q*_s ~ 74 grains/s is "close to the discharge Qs ~ 90 grains/s at which
  the experimental rivers destabilize into braids, suggesting that Q*_s may define an upper
  bound for the sediment load a single channel can carry"; the theory is for laminar flow, and
  extension to turbulent flow is future work.

Interpretation: these are single threads, not threads inside a braid, and laminar. They give
the mechanism for a near-constant ratio: a ceiling of ~1.2 set by the fluid-grain interaction,
beyond which a thread widens and then braids. If each thread of a braid obeys the same ceiling,
the braid is a set of threads each at <= ~1.2, which matches Reitz 2014 (T9, ~1.3) in the same
family of experiments. The ceiling is a laboratory result; its value for turbulent gravel is
untested, and Parker's 1.2 for turbulent gravel is the analogous number.

### T11. Sand-bed Himalayan threads (braided and meandering) share one width-discharge relation, about twice the threshold width; no Shields ratio reported (Gaurav et al. 2021, after Gaurav et al. 2017)

Source: Gaurav, K., Métivier, F., Sreejith, A. V., Sinha, R., Kumar, A., and Tandon, S. K.
(2021), Coupling threshold theory and satellite-derived channel width to estimate the formative
discharge of Himalayan foreland rivers, Earth Surf. Dynam. 9, 47-70,
doi:10.5194/esurf-9-47-2021. Open PDF read (Secs. 1, 3, Eq. 4, Fig. 2). The title in the brief
("Gaurav et al. 2017, Coupling threshold theory ...") is this 2021 paper. The 2017 paper it
builds on (Gaurav, K., et al. (2017), Geomorphology 295, 126-133, a single width-discharge
regime relation for threads of braided and meandering Himalayan foreland rivers) is NOT READ.

Source says: ADCP threads 2012-2018, "measurements were performed during the period when the
Himalayan rivers usually flow at their formative discharge" (Fig. 2 caption); "the individual
threads of the Himalayan foreland rivers share a common width-discharge regime relation ...
However, the threads are wider than predicted by a factor of about 2"; theta_t taken as 0.3
"as a conservative estimate" for 100-300 um sand.

Interpretation: width scaling only; the Shields ratio of a thread is not tested, and these are
sand threads with a poorly constrained theta_t. Not a test of 1.2.

### T12. Bank-strength version of 1 + epsilon and a braiding criterion (Dunne and Jerolmack 2020): no braided threads in the data

Source: Dunne, K. B. J., and Jerolmack, D. J. (2020), What sets river width?, Sci. Adv. 6,
eabc1505, doi:10.1126/sciadv.abc1505. Open copy read: https://par.nsf.gov/servlets/purl/10223862
(Results, "Planform morphology", Eq. 3, Figs. 3-4).

Source says: Parker model "tau_bf = tau_c at the bank toe and tau_bf = 1.2 tau_c in the center";
"U* ~ 1.1 U*c (equivalent to tau_bf ~ 1.2 tau_c ...)". Braiding criterion (after Parker 1976)
recast as epsilon = Q_bf S^(5/2) g^2 rho^(5/2) / (C_f^2 (1.2 tau_c)^(5/2)), "braiding for epsilon
> 1"; "Our global dataset is composed almost exclusively of U.S. Geological Survey gauging
stations placed in single-threaded channels"; "Almost all of the gravel rivers (392 of 406) plot
below the epsilon = 1 plane".

Interpretation: no thread measurements. It shows the 1.2 closure being used to predict when a
river braids, which presumes the braid's threads are not themselves analyzed.

### T13. Single-thread to braided transitions in mountain gravel rivers (Mueller and Pitlick 2014): FULL TEXT NOT READ; two conference abstracts only

Source: Mueller, E. R., and Pitlick, J. (2014), Sediment supply and channel morphology in
mountain river systems: 2. Single thread to braided transitions, J. Geophys. Res. Earth Surf.
119, 1516-1541, doi:10.1002/2013JF003045. NOT READ (Wiley). Read instead: Mueller and Pitlick
AGU abstract (https://civil.colorado.edu/~balajir/waterseminar/Fall-09/erich-agu-abst) and
Pitlick seminar abstract (https://civil.colorado.edu/~balajir/waterseminar/Fall-11/pitlick-abst).

Abstracts say: Sunlight Creek, Wyoming; braided reaches "appear to behave as pseudo-equilibrium
conveyors of sediment" between single-thread reaches with bankfull bed load "on the order of 1
kg/m/s"; "the seemingly large difference in bed load transport capacity of braided and
single-thread channels is due primarily to differences in transport intensity, driven by lower
thresholds for transport in braided rivers characterized by a very wide range of grain sizes,
including sand."

Interpretation (ABSTRACT ONLY): suggests braided gravel reaches sit at a higher tau*/tau*_c
than adjacent single-thread reaches, largely because tau*_c is lowered by sand and finer
texture. The thread-level values are in the paper, which I could not open.

## Synthesis (interpretation, built on T1-T13 and THREADS.md, EXPERIMENTS.md)

**Answer.** Each thread of a braided gravel river being a threshold channel at ~1.2 tau*_c is
SUPPORTED IN THE LABORATORY and UNTESTED (and only loosely consistent) IN THE FIELD.

- Laboratory threads: Reitz et al. 2014 measured channel-center tau* ~ 1.3 tau*_c inside a braid
  (T9), with tau*_c assumed, not measured. Abramian 2020 and Popović 2021 show a laminar single
  thread cannot exceed ~1.2-1.3 tau*_c and braids when the load demands more (T10). Ashmore
  1988's gravel-analog braids average 1.2-2.1 (median ~1.45) times 0.045 over the whole wetted
  section (my computation, T7), carried by 1.3-2.4 active threads.
- Field threads: no study found reports a measured Shields ratio per thread at a defined
  formative flow in a braided gravel river. My computation from Métivier 2016 Bayanbulak tables
  (July high flow, not bankfull) gives braided-thread tau*_50 median 0.031, ratio to 0.04 of
  ~0.8 (IQR 0.3-1.8), with the largest threads 1.8-11 (T1): centered near threshold within a
  factor of two, with an order-of-magnitude spread, and not a tight 1.2. At reach scale, Paola
  and Mohrig 1996's best fit for braided gravel rivers is 1.4 (e = 0.4) with factor ~1.7
  scatter (T5); Church 2006 places braided gravel channels at tau* up to 0.15 (T6). Sand-bed
  thread studies (Gaurav 2015, 2021) test width scaling only (T11).
- Value in place of 1.2: laboratory threads 1.2-1.3; braided reach average 1.4 (field,
  Paola-Mohrig) to ~1.45 (lab section mean); field thread population median ~0.8 at the
  measured stage, with active main threads above 1.

**Formative flow for a thread** is defined nowhere in the field work found: threads are measured
at whatever stage the campaign met (Métivier: July high flow; Gaurav: monsoon "formative"
season). In the lab it is the constant run discharge. At any one stage only one or two threads
are active (Ashmore 1988; Ashmore et al. 2011, T8), so a snapshot of all wetted threads mixes
active threads above threshold with inactive ones below it.

**Main vs minor threads.** In Bayanbulak the larger-discharge braided threads sit higher (upper
half median tau* 0.071 vs 0.016 for the lower half; T1). In the lab the active threads are the
large ones (Ashmore 1988). Interpretation: main threads are at or above threshold; minor threads
are below it at the same stage.

**High supply or aggradation.** Single-thread gravel: ratio rises from ~1.0 to ~2.4 where supply
is high (Pfeiffer 2017, T4), by surface fining, with banks held by cohesion. Laboratory: the
ratio is capped near 1.2 and extra load goes into widening and then braiding (Abramian 2020,
Popović 2021, Métivier 2017; T10, THREADS.md A3). Braided gravel reaches in the field may sit
higher because tau*_c drops with sand and finer surfaces (Mueller and Pitlick abstracts, T13)
and, at reach scale, epsilon ~0.4 fits braided rivers best (T5). Aggradation-specific thread
values: none found (UNTESTED).

**Consequences for a 1-D reach-averaged model** (my derivation, using the threshold scaling of
Métivier 2016 Eqs. 2-4: W, H ~ Q^(1/2), S ~ Q^(-1/2) at fixed grain size):
- If a braid is n equal threads each at the same tau*/tau*_c and carrying Q/n, then total width
  = n W(Q/n) = n^(1/2) W(Q), mean depth = H(Q)/n^(1/2), and the slope needed to keep each thread
  at the same ratio is n^(1/2) times that of one thread carrying Q. So "total width = sum of
  threshold threads" holds (it is the definition), but it implies a wider, shallower and steeper
  reach than a single thread, by n^(1/2). This matches, in direction, Ashmore 1988 ("the need for
  increased gradient", EXPERIMENTS.md E4) and Ashmore 2009 (one split at fixed slope drops the
  stress by ~1.25, THREADS.md A6). A model that holds the reach-averaged tau* at 1.2 tau*_c over
  the total width would therefore overstate the depth of each thread and misplace the slope.
- Width-averaging also matters because transport is nonlinear near threshold: Ferguson 2003
  argues 1-D width-averaged calculations miss the effect of lateral stress variance (NOT READ;
  search summary only), and Ashmore 1988 recommends calculating "separately for each channel".
- Usable numbers: lab braid section-mean ratio ~1.45; field braided reach ratio 1.4 (Paola and
  Mohrig); active fraction of wetted width 10-50% (EXPERIMENTS.md E5).


