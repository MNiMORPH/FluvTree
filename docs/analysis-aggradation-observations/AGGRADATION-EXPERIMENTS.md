# Aggradation rate in braided and fan-delta experiments: channels, relief, mobility, topography

STATUS: COMPLETE (2026-12-06)

Read-only literature and data search for AW. Scope: what aggradation RATE does to braided
or distributary experimental systems; fan deltas at different aggradation rates; topographic
signatures of braided surfaces; DB03-1 and XES02 data. Companion notes (not duplicated here):
EXPERIMENTS.md, FIELD.md, THREADS.md, THRESHOLD-THREADS.md, BRAIDED-MODELS.md in this folder.

Conventions: "READ" = full text opened (local PDF path given); "ABSTRACT ONLY"; "NOT READ".
Interpretations are marked [INTERPRETATION].

## Findings

### X1. DB03-1, DB03-2 and XES02 as used in Wickert et al. (2013): forcing, geometry, mobility, in numbers

Source: Wickert, A. D., Martin, J. M., Tal, M., Kim, W., Sheets, B., and Paola, C. (2013),
River channel lateral mobility: metrics, time scales, and controls, JGR Earth Surf. 118,
doi:10.1029/2012JF002386. READ, local PDF
~/Dropbox/references/Wickert et al. - 2013 - River channel lateral mobility Metrics, time scales, and controls.pdf
(Sec. 2 [6]; Tables 1-3; Sec. 3.2; Eqs. 13-14, 28-30; Secs. 6.2-6.5; Figs. 8-9). Already
summarized for the mobility-flux law in EXPERIMENTS.md E1 and THREADS.md B1; the numbers
below are added for the aggradation question.

Source says:
- DB03-1 and DB03-2 "first prograded to a defined radius (2.5 m for DB03-1 and 2.8 m for
  DB03-2), after which base level ... was raised at a rate that produced a purely
  aggradational delta of uniform size"; only that phase was sampled ([6]). DB03-2 had much
  lower sediment discharge, "subcritical flow, a lower fan surface slope, and a much lower
  aggradation rate". XES02 is "a subsiding alluvial fan delta" with stillstand, slow and
  rapid cycles of base-level fall and rise; linear hinge subsidence, mean rate given (Table 2
  note e).
- "When calculating [aggradation] on the deltas, we assumed that delta surface aggradation
  rates matched the respective rates of base level change (i.e. sea level rise plus
  subsidence)" ([29]). So the aggradation rates below are imposed accommodation rates, not
  measured bed aggradation.
- Table 2 (f_w mean wetted fraction; b mean channel-system width = f_w x fluvial-surface
  width; h mean depth; S slope; Qs, Q; SLR; subsidence sigma; P lateral motion; epsilon):

| Run | f_w | b (m) | h (mm) | S | Qs (m3/hr) | Q (m3/hr) | SLR (mm/hr) | subs. (mm/hr) | P (m/hr) | epsilon |
|---|---|---|---|---|---|---|---|---|---|---|
| XES02-SS | 0.171 | 0.39 | 5 | 0.024 | 0.0182 | 1.50 | 0 | 1.85 | 0.99 | 0.11 |
| XES02-SF | 0.175 | 0.44 | 9 | 0.036 | 0.0182 | 1.50 | -2.26 | 1.85 | 1.09 | 0.24 |
| XES02-SR | 0.233 | 0.50 | 8 | 0.022 | 0.0182 | 1.50 | +2.26 | 1.85 | 1.15 | 0.25 |
| XES02-RF | 0.234 | 0.29 | 17 | 0.064 | 0.0182 | 1.50 | -13.57 | 1.85 | 0.63 | 0.17 |
| XES02-RR | 0.464 | 0.52 | 4 | 0.036 | 0.0182 | 1.50 | +13.57 | 1.85 | 0.94 | 0.11 |
| DB03-1 | 0.063 | 0.14 | 6 | 0.05 | 0.036 | 1.44 | 5 | 0 | 2.71 | 0.06 |
| DB03-2 | 0.180 | 0.47 | 3 | 0.009 | 0.00018 | 1.44 | 0.023 | 0 | 0.028 | 0.22 |
| BV-1 (braided, no aggradation) | 0.276 | 0.34 | 12 | 0.015 | 0.0062 | 7.2 | 0 | 0 | 1.56 | 1.02 |

- Table 3, reworking decay constant R (1/hr) in 1 - f_R = (a_R - p_R) e^{-R t} + p_R (Eq.
  14; f_R = fraction of the initially dry fluvial surface visited by flow): XES02-SS 0.648,
  SF 0.921, SR 1.333, RF 0.921, RR 2.750; DB03-1 1.210; DB03-2 0.0395; BV-1 0.620. Planform
  overlap decay M (1/hr): XES02 3.33, 5.29, 4.57, 3.74, 6.22; DB03-1 no fit ("patterns of
  lobe occupation and abandonment"); DB03-2 0.197; BV-1 1.75. Never-visited fraction p_R:
  0.07-0.13 on the deltas, 0.003 on DB03-2.
- "rates of fluvial surface reworking and loss of planform overlap increase with base level
  rise. While rates of fluvial surface reworking are significantly higher for the base level
  rise phases of XES02 than they are for the base level fall phases, rates of loss of
  planform overlap are roughly constant throughout" ([37]). Fig. 9 caption: "Rapid base level
  rise caused the channel to become more avulsive and more rapidly visit the whole fluvial
  surface." Fig. 8C: "no relationship between our superelevation-based avulsion criterion and
  channel mobility".
- [46]: exponential reworking is "physically reasonable for highly-avulsive aggrading fan
  delta experiments, in which the fans maintain a symmetrical shape with subtle surface
  topography. Prograding deltas, on the other hand, have been shown to persistently reoccupy
  certain positions ... because topographic signatures of past channel occupation are not
  erased".

Numbers I formed from these tables (my arithmetic, verified by a python one-liner in this
session): wetted fraction in XES02 rose from 0.17 (stillstand, slow fall) to 0.23 (slow rise,
rapid fall) to 0.46 (rapid rise), with depth falling from 8-17 mm in the fall/slow phases to
4 mm in rapid rise. Reworking rate R in rapid rise is 4.2 times stillstand and 3.0 times
rapid fall. See "Reworking against aggradation ratio" below for T_agg / T_rework.

Interpretation [INTERPRETATION]: within one experiment (XES02, fixed Qs and Qw), faster
aggradation gave a wider, shallower, more fully wetted channel system and faster reworking of
the surface, while the local channel migration rate (P, M) stayed roughly fixed. This is the
"channel widens and visits more of the surface as aggradation speeds up" response, delivered
by avulsion and flow spreading rather than by faster migration. Caveat: XES02 aggradation is
the imposed accommodation rate (sea level + subsidence), and in the rapid-rise phase much of it
is shoreline transgression into a previously incised valley (EXPERIMENTS.md E10, Kim and
Jerolmack 2008).

### X2. Wickert (2007) MS thesis: DB03-1 vs DB03-2 mobility scaled by aggradation; Rstrat = M h / (aggradation rate) against channel-deposit fraction; cohesive delta and XES02 base-level phases

Source: Wickert, A. D. (2007), Measuring channel mobility through the analysis of area-based
change in analog experiments, with insights into alluvial ..., MS thesis (University of
Minnesota). READ, local PDF ~/Dropbox/references/Wickert - 2007 - Measuring channel
mobility*.pdf (Chapter 5, Tables 5.1-5.4; Sec. 6.1.2.c, Tables 6.6-6.10; Sec. 7.1, Table 7.1).

Source says:
- DB03-1 ("High-Res", Sheets et al. 2007): 70% quartz sand 0.120 mm, 30% bimodal anthracite
  (0.190 and 0.460 mm); premixed single feed; Qw = 0.400 L/s, Qs = 0.0100 L/s (Qw:Qs 40:1);
  "average aggradation rate of this experiment was 5.0 mm/hr"; self-built slope 0.05;
  subaerial quarter-circle of radius 2.5 m held constant; "Pseudo-subsidence from base-level
  rise was set to balance aggradation"; Fr ~ 2.2 (Fr = S^0.5 / cf^0.5 with cf = 0.01, Eq. 5.1
  as I read the garbled formula) (Table 5.2).
- DB03-2 ("Low-Fr", Martin 2007): Qw = 0.400 L/s, Qs ~ 0.000040 L/s (~10000:1); aggradation
  0.023 mm/hr in Table 5.2 but 0.030 mm/hr in the text, with the note that the feeder "was
  pushed to its absolute minimum"; slope 0.009 (0.001-0.013); measured Fr 0.63 (0.29-1.58).
- XES02 (Kim et al. 2006; Kim 2007): Qw = 0.417 L/s, Qs = 0.00506 L/s (Qw:Qs 82.4:1); 63%
  quartz sand 0.110 mm, 27% anthracite (0.460, 0.190 mm), 10% kaolinite "to improve the
  stability of the deposit by adding some cohesion"; linear hinge subsidence over the
  upstream 4.2 m from 0 to 3.71 mm/hr, last 1.8 m at 3.71 mm/hr; base level fell 11 cm and
  rose back in both a slow cycle (hours 26-134) and a rapid cycle (hours 144-162); mean rates
  of base-level change 2.0 mm/hr (slow) and 12.2 mm/hr (rapid) (Sec. 5.4, 6.3.2).
- Tables 6.6-6.7: M = 1.314 /hr (DB03-1) and 0.0258 /hr (DB03-2); scaled by aggradation
  rate, M_agg = M / (d eta/dt) = 0.263 /mm (DB03-1) and 1.123 /mm (DB03-2). "Both the
  sediment flux and the aggradation rate of DB03-1 were approximately 213 times" those of
  DB03-2, but channels moved only 51 times faster: "scaled to aggradation (or sediment flux),
  the channels in the low-Froude-number experiment are moving at approximately four times the
  rate". Attributed to flow-depth-high ripples acting as bars and to "wide, shallow flow"
  on the low slope.
- Cohesive delta (Hoyal and Sheets mixture, run by J. Martin, 2007): Qw 0.1667 L/s, Qs
  0.00017 L/s; base level constant vs rising at 0.237 mm/hr; mobility 0.1342 vs 0.2081 /hr,
  i.e. 1.55 times more mobile during base-level rise (Eq. 6.8).
- XES02 decorrelation (Table 6.10, normalized): slow fall M = 2.75, slow rise 2.50 /hr (no
  significant difference); rapid fall (incised valley) 6.30, rapid rise (part 1) 2.41 /hr in
  the normalized table, while the text says rise channels "moved at approximately three times
  the rate of the channels in the base-level fall sequence" (Sec. 6.3.2). [NOTE: the table and
  the sentence disagree in direction as extracted; the abstract says "Channels in an
  experimental basin with rapid (12.2 mm/hr) aggradation are three times as mobile during
  base-level rise as during base-level [fall]". The 2013 paper (X1) supersedes this.] "a
  six-fold change in rate of base-level change resulted in a three-fold change in channel
  mobility"; "the slow base-level cycle had little statistically significant effect on
  channel mobility ... the slow cycle was designed such that the change in base level
  occurred on a long time scale with respect to a channel mobility time scale."
- Sec. 7.1, Eq. 7.1: "a nondimensional ratio (Rstrat) between aggradation and scour",
  Rstrat = M h / (d eta/dt), h a characteristic scour depth. Table 7.1 with an "arbitrary
  scour depth, h, of 1 cm": Rstrat = 2.63 (DB03-1), 12.3 (DB03-2); "Approximate Volume
  Percentage of Channel Deposit" ~60% (DB03-1), ~95% (DB03-2), from Martin et al. (in prep.),
  flagged as "vague estimates, and should not be taken as hard data". Proposed
  (1 - V_c/V_tot) = exp(-q Rstrat) (Eq. 7.3), not fitted.

Interpretation [INTERPRETATION]: Rstrat is exactly the ratio the FluvTree design needs (time
to aggrade one depth over time for channels to decorrelate). Across the two DB03 runs, the
run with the larger ratio (DB03-2, channels revisit a spot ~12 times per depth of
aggradation) left nearly all its deposit as channel deposit; the run with the smaller ratio
(DB03-1, ~2.6) left ~40% as non-channel (sheet-flow/overbank) deposit. Two points, with a
confounded Froude number and slope, and with deposit fractions that the author calls vague.

### X3. The time for channels to visit every spot scales with the time to aggrade a channel depth: about seven depths in XES99 across a fourfold change in subsidence (Sheets et al. 2002, as reported by Straub et al. 2009); compensation time T_C = l / r = max channel depth / aggradation rate (Wang, Straub and Hajek 2011)

Sources:
- Straub, K. M., Paola, C., Mohrig, D., Wolinsky, M. A., and George, T. (2009), Compensational
  stacking of channelized sedimentary deposits, J. Sediment. Res. 79, 673-688,
  doi:10.2110/jsr.2009.070. READ, local PDF (abstract; "Stratigraphic integral scale";
  DB-03 section; Tables 1-3; Eqs. 7-8).
- Wang, Y., Straub, K. M., and Hajek, E. A. (2011), Scale-dependent compensational stacking:
  an estimate of autogenic time scales in channelized sedimentary deposits, Geology 39(9),
  811-814, doi:10.1130/G32068.1. READ, local PDF (abstract; Eq. 3; experiment section).
- Sheets, Hickson and Paola (2002): full text NOT READ (abstract in EXPERIMENTS.md E19); the
  "seven channel depths" number is as reported by Straub et al. 2009.

Source says:
- Straub et al. 2009 on Sheets et al. 2002: in XES-99, "the stratigraphic integral scale was
  equal to the time required to aggrade the bed by a vertical distance equal to about seven
  channel depths, regardless of the subsidence rate." Stage 3 had "rates of subsidence, along
  with water and sediment influx, ... reduced to 25% of their Stage 2 values". Channel depths
  (Table 3): XES99 stages 1-3: 18, 19, 15 mm; DB-03: 18 mm.
- DB-03 (DB03-1): basin 5 m x 5 m x 0.61 m; buildout at constant base level to 2.5 m, then
  "base-level rise was initiated at a rate equal to the total sediment discharge (Qs) divided
  by the desired delta-top area", keeping the shoreline fixed. "DB-03 topography was
  monitored at 2 minute intervals along three flow-perpendicular transects, located 1.50 m,
  1.75 m, and 2.00 m from the infeed point", every 0.8 mm along transect, vertical
  resolution 0.9 mm; 30 hours; "an average of 0.20 m of stratigraphy". Table 2: DB 03-1 Qw
  0.4 L/s, Qs 0.01 L/s, 40:1, aggradation 5.0 mm/hr, slope 0.05; XES 99 stage 2 Qw 0.53, Qs
  0.0136 L/s, 39:1, 7.0 mm/hr, slope 0.047. "The stratigraphic integral scale was 11 hours
  compared to 17 hours for stage 2 of XES-99, while k was 0.81 compared to 0.86".
- Across six basins (lab and field), sigma_ss collapses onto one power law (k ~ 0.75) when
  aggradation thickness is divided by mean channel depth: "the dominant vertical scale
  controlling stratigraphic architecture in channelized systems is channel depth"; H_C ~
  deposit thickness at which sigma_ss = 0.33 (Eq. 8).
- Wang et al. 2011: T_C = l / r, "the maximum scale of surface roughness in a transport system
  divided by the long-term aggradation rate"; in Tulane experiment TDB-10-1 (4.2 m x 2.8 m
  basin, delta 3.1 m source to shore, base-level rise r = 5 mm/hr = Qs / fluvial area,
  transects every 2 min at 1.6, 2.1, 2.6 m, 1 mm horizontal, 0.5 mm vertical) "the maximum
  roughness on the transport system was associated with channels that had depths between 10
  and 14 mm", giving T_C = 120-168 min, matching the breaks where kappa shifts "from 0.55-0.7
  below T_C to 1.0 above T_C". Abstract: "the maximum surface roughness is equal to the depth
  of the experimental channels."

My arithmetic: DB-03 integral scale 11 hr x 5.0 mm/hr = 55 mm = 3.1 x 18 mm channel depth
(9 x the 6 mm mean wetted depth of Wickert et al. 2013). XES99 stage 2: 17 hr x 7.0 mm/hr =
119 mm = 6.3 x 19 mm.

Interpretation [INTERPRETATION]: these experiments say that a fan-delta channel network
needs a roughly FIXED NUMBER of channel depths of aggradation (about 3-7, depending on which
depth is used) before deposition evens out over the whole surface (the integral scale, a
stricter criterion than "every spot visited once"), independent of a fourfold change in
subsidence when Qs and Qw were scaled together (XES99 stage 3). So reworking time and
aggradation time scale together, with reworking the SLOWER of the two by this criterion. The
XES99 stage 3 test is confounded: Qs and Qw were cut along with subsidence, so it does not
isolate aggradation rate at fixed supply. T_C = l / r also identifies the characteristic
relief of these fan-delta surfaces with one (maximum) channel depth.

### X4. Martin et al. (2009) is DB07 (cohesive), not DB03-1: base-level rise doubled aggradation and halved the channel decorrelation time, so that channels decorrelate after about one channel depth of aggradation in BOTH phases (h* = 1.08 and 0.90)

Source: Martin, J., Sheets, B., Paola, C., and Hoyal, D. (2009), Influence of steady
base-level rise on channel mobility, shoreline migration, and scaling properties of a
cohesive experimental delta, J. Geophys. Res. 114, F03017, doi:10.1029/2008JF001142. READ,
local PDF (now full text; EXPERIMENTS.md E11 had the abstract only): Sec. 2 setup, Table 1,
Secs. 4-5 (Eqs. 1-3), Fig. 2 caption.

Source says:
- The experiment is "DB07": cohesive mixture "that ranges uniformly from bentonite clay to
  coarse sand" plus a polymer (Hoyal and Sheets 2009); Table 1: Qw 0.167 L/s, Qs 1.7e-4 L/s,
  Qw/Qs 1000, fan length 1100 mm, water depth 30 mm, alluvial slope 0.03, base-level rise
  0.28 mm/hr. Two 100 h stages: progradation into water of constant depth, then "constant,
  uniform base level rise ... matched to the sediment supply so as to maintain the averaged
  fan radius of approximately 1100 mm". Laser topography scans (0.1 mm) and dyed overhead
  images.
- Geometric argument (Eqs. 1-2): equilibrium base-level rise sequesters bypassed sediment on
  the topset; predicted aggradation ratio 1.9, "Direct measurement of delta aggradation rates
  yields a slightly smaller ratio (1.7)."
- "T_ch,prog is 23.5 h whereas T_ch,agg is 12.5 h" (T_ch = time to ~95% channel
  decorrelation); asymptotic correlation 0.13-0.14 (the inlet channel persisted).
- Eq. 3: h* = (aggradation integrated over T_ch) / h_ch with h_ch = 5 mm "determined from
  direct measurement". "despite a twofold change in channel mobility the average values for
  h* are similar: h*,prog = 1.08 and h*,agg = 0.90, indicating that the loss in channel
  pattern is driven by deposition that on average creates differential topography of about
  one channel depth."
- Cohesive vs noncohesive (XES02-type) deltas: median active confluences / bifurcations 2.0 /
  2.7 (noncohesive) vs 0.5 / 7.4 (cohesive). Noncohesive deltas lose channel definition by
  "unconfined sheet flow, which is a common depositional flow configuration in braided
  environments".
- Mechanism in DB07: "channel network migration to be driven by upstream-migrating
  sedimentation waves that backfill channels and originate at the shoreline".

Interpretation [INTERPRETATION]: this is the cleanest single-experiment test of the FluvTree
ratio at fixed Qs and Qw: when aggradation rate doubled, the channel time scale halved, so
T_ch x (aggradation rate) / h stayed at ~1. The channels reorganize after ONE depth of
aggradation (95% decorrelation), whatever the rate, in a cohesive distributary system. It
also corrects the task brief: DB03-1 is Sheets et al. (2007), and the Martin et al. (2009)
experiment is DB07.

### X5. XES02 (XES 02-1) experimental record: forcing, scans, archive

Sources: Kim, W., Paola, C., Voller, V. R., and Swenson, J. B. (2006a), Experimental
measurement of the relative importance of controls on shoreline migration, J. Sediment. Res.
76, 270-283, doi:10.2110/jsr.2006.019; Kim, W., Paola, C., Swenson, J. B., and Voller, V. R.
(2006b), Shoreline response to autogenic processes of sediment storage and release in the
fluvial system, J. Geophys. Res. 111, F04013, doi:10.1029/2006JF000470. Both READ in part,
local PDFs (experimental design; data collection; acknowledgments).

Source says (2006a): area 5.72 m x 2.98 m (a quarter of the XES basin), 108 subsidence
cells; sediment 0.0182 m3/hr, water 1.5 m3/hr, constant; 63% quartz 110 um, 27% coal (460
and 190 um), 10% kaolinite; linear-hinge subsidence, maximum 3.7 mm/hr at the downstream
end, constant in time; slow sinusoidal cycle (108 h from run hour 26), rapid cycle (18 h from
run hour 144), then six rapid cycles superimposed on one slow cycle from hour 202; amplitude
0.11 m (0.21 m in superimposed cycles); maximum rate of base-level change 22.3 mm/hr; run
length 310 h. "Fluvial and submarine topography was collected 101 times during the 310-hour
duration"; laser altimeter (0.1 mm vertical) on land, sonar (1 mm) under water; grid 0.05 m
(dip) x 0.01 m (strike); 93 of 101 scans usable; subsidence logged every 4 min. "The movie
described in this paper is available through the JSR data archive, URL:
http://www.sepm.org/archive/index.html". (2006b) [5]: "the shoreline tends to be stable during
periods of more sheetlike flow, while regressing during phases of strongly channelized flow";
autogenic slope variability 1-4% of the mean slope.

### X6. Theory and channel time scale formulas used by the SAFL/Tulane group: T_c = (B_t - B_w) h / q_s (Straub, Paola, Kim and Sheets 2013); alluvial-fan theory with an imposed channelized fraction (Parker, Paola, Whipple and Mohrig 1998)

Sources: Straub, K. M., Paola, C., Kim, W., and Sheets, B. (2013), Experimental investigation
of sediment-dominated vs. tectonics-dominated sediment transport systems in subsiding basins,
J. Sediment. Res. 83, 1162-1180, doi:10.2110/jsr.2013.91 (local file is labeled 2014). READ in
part (theory, Eqs. 1-6; methods on wetted fraction and channel depth). Parker, G., Paola, C.,
Whipple, K. X., and Mohrig, D. (1998), Alluvial fans formed by channelized fluvial and sheet
flow. I: Theory, J. Hydraul. Eng. 124(10), 985-995 (pages from header seen, 988 and 991 on
the extracted pages). READ in part (abstract; internal relations; gravel and sand examples).

Source says:
- Straub et al. 2013: "One definition for T_c ... is the time necessary for channels to
  migrate over the width of the basin, thus visiting every point at least once", T_c ~ (B_t -
  B_w) / v_c (Eq. 3), with v_c ~ q_s / h (Eq. 4) after Paola et al. (2001) and Sheets (2004):
  "systems with high sediment discharge and shallow depths should migrate laterally faster".
  XES08 and XES05: "Calculated mean wetted fractions for individual stages were all between
  0.67 and 0.8 with no trend with respect to the absolute magnitudes of Qs and Qw" (the text
  writes this fraction as (B_t - B_w)/B_t, i.e. the DRY fraction; the label is ambiguous as
  printed). Channel scour depth: "we do not see a detectable difference in the mean
  channel-scour depth or preserved channel-body thickness between stages and thus use a
  constant measured value of 0.01 m". Transport slope rose as Qs and Qw fell together (Sx
  0.034-0.056).
- Parker et al. 1998: all channels are lumped "into a single 'effective' channel with average
  depth H"; sheet flow is "treated in terms of a spreading angle that is a set fraction of fan
  angle"; examples compare channelized flow to sheet flow covering half the fan (chi = 0.5).
  Channelized gravel fan: active Shields stress 1.4 times critical; channelized active widths
  ~200 m, depths ~1 m; sheet-flow depths "quickly drop off to the order of centimeters" and
  sheet-flow slopes ~0.03, "an order of magnitude larger than channelized slopes"; a sheet
  flow covering half the fan "would become so shallow as to be unsustainable beyond 30% or 40%
  of the fan length"; B/H ~300 (gravel) vs ~40 (sand) on the upper fan.

Interpretation [INTERPRETATION]: the channelized fraction is an INPUT in Parker et al. (1998),
not a prediction; the theory gives no law for how it responds to aggradation rate. The T_c
formula is the same mobility law as Wickert et al. (2013) (lateral speed ~ q_s / h), so the
ratio of interest is T_agg / T_c = (h / sigma) / ((1 - f_w) B h / q_s) = q_s / (sigma (1 - f_w)
B), with q_s per unit wetted width.

### X7. DB03-1 topography statistics: mean channel depth ~2 cm, deepest 35 mm; deposition and erosion events capped at the maximum channel depth; quiescent periods capped at T_A = h / aggradation rate = 4 h (Ganti, Straub, Foufoula-Georgiou and Paola 2011)

Source: Ganti, V., Straub, K. M., Foufoula-Georgiou, E., and Paola, C. (2011), Space-time
dynamics of depositional systems: experimental evidence and theoretical modeling of
heavy-tailed statistics, J. Geophys. Res. 116, F02011, doi:10.1029/2010JF001893. READ in part,
local PDF (abstract; Sec. 7 [29]-[30]; Fig. 15 caption; Table 1 row for t_i).

Source says: uses the DB-03 2-minute transect topography. "The observed mean channel depth in
the DB-03 experiment was reported to be of the order of 2 cm, while the maximum channel depth
was reported to be about 3 cm [Sheets et al., 2007]. Specifically, the maximum channel depth
calculated from the topographic cross sections ... was 35 mm, which is equal to the estimated
upper bound of both the magnitudes of erosion and deposition". Periods of inactivity follow a
truncated Pareto distribution with truncation 240 min; "Substituting h = 2 cm and sigma_A = 5
mm/h [Sheets et al., 2007]", T_A = h / sigma_A = 4 h "roughly governed by the mean avulsion
rate". Preserved bed thickness is exponential; elevation time series multifractal.

Note on depth (my comparison): DB03-1 "channel depth" is 6 mm (Wickert et al. 2013, mean
over wetted area from images), 18 mm (Straub et al. 2009, Table 3), ~20 mm mean and ~30-35 mm
maximum (Sheets et al. 2007 as cited by Ganti et al. 2011). The factor of 3 between a
wetted-area mean and a channel (thalweg) depth carries straight into any T_agg ratio. Also,
draft parameter files in AW's Dropbox (measured_parameters_20FEB2012.txt, see Datasets) list
14 mm for DB03-1 and 10 mm for XES02-SS, against 6 mm and 5 mm in the published Table 2.

Interpretation [INTERPRETATION]: on the DB03-1 surface, the maximum relief that matters (the
largest erosion or deposition at a point between channel visits) is one maximum channel depth,
~1.5-2 mean channel depths; and a point waits up to one "depth of aggradation" time (4 h) for
the next channel. This is a topographic signature with a characteristic scale in flow depths.

### X8. Braided-surface statistics that are silent on aggradation: 90-99% of discharge carried by 60-84% of the wetted width on a sandy braided fan (Paola et al. 1999); flume scour-fill compensation mostly 2-6 mm, "very little ... beyond 15 mm, which is nearly the maximum relief" (Lindsay and Ashmore 2002); planform dynamic scaling z ~ 0.5 (Sapozhnikov and Foufoula-Georgiou 1997)

Sources:
- Paola, C., Parker, G., Mohrig, D. C., and Whipple, K. X. (1999), The influence of transport
  fluctuations on spatially averaged topography on a sandy, braided fluvial fan, SEPM Spec.
  Publ. 62 (Numerical experiments in stratigraphy), pp. ~211-218 (page 216 seen in OCR; volume
  from memory, UNVERIFIED). READ: local scanned PDF, OCR'd in this session
  (scratchpad/ocr/paola1999.txt): abstract; field parameters; Table 1; Figs. 6-7 text.
- Lindsay, J. B., and Ashmore, P. E. (2002), The effects of survey frequency on estimates of
  scour and fill in a braided river model, ESPL 27, 27-43, doi:10.1002/esp.282. READ in part,
  local PDF (abstract; compensation section).
- Sapozhnikov, V. B., and Foufoula-Georgiou, E. (1997), Experimental evidence of dynamic
  scaling and indications of self-organized criticality in braided rivers, WRR 33(8),
  1983-1991. READ in part, local PDF (abstract; experiment; results).

Source says:
- Paola et al. 1999 (Rolling Stone mine-tailings fan, field): mean Shields stress taken as
  1.8 to close width; 678 depth-velocity points on three traverses; mean depth 0.070, 0.0675,
  0.079 m; P = 0.90 of discharge corresponds to "about 60% of the total wetted width" and
  P = 0.99 to "about 84%"; "the effect of the fluctuations in sediment flux can increase total
  sediment flux by a factor of two to four relative to what would be predicted from mean values
  alone."
- Lindsay and Ashmore 2002: 100 min of DEMs at 10 min intervals; scour-fill volumes 420%
  larger at 10 min than at 100 min survey interval; "nearly 65 per cent of the channel area
  experienced significant compensation"; mean compensation depth 3.4-4.3 mm; "very little
  compensation was measured beyond 15 mm, which is nearly the maximum relief". Constant
  discharge, near net equilibrium; no aggradation forcing.
- Sapozhnikov and Foufoula-Georgiou 1997: steady flume braided river (water 20 g/s, sediment
  0.6 g/s), data collected after the slope stabilized; dynamic exponent z ~ 0.5; natural braided
  rivers self-affine with nu_x = 0.72-0.74, nu_y = 0.51-0.59 (from their 1996 paper, as
  summarized). Planform (wet-area) statistics only; no topography, no aggradation.

Interpretation [INTERPRETATION]: none of these varies aggradation; they give the steady-state
background against which an aggradation effect would be measured. The Paola et al. (1999)
"P" statistic is a practical definition of an active (transport-carrying) fraction of the
wetted width.

### X9. Doubling Qs, Qw AND base-level rise together (TDB-10-2 vs TDB-10-1) halved T_c = H_c / r but shortened the channel visiting time only ~25%, so channels visited each spot fewer times per channel depth of aggradation (T* = 2.8-4.0 vs 3.4-5.5); doubling Qw alone deepened channels and slowed them (Straub and Esposito 2013)

Source: Straub, K. M., and Esposito, C. R. (2013), Influence of water and sediment supply on
the stratigraphic record of alluvial fans and deltas: process controls on stratigraphic
completeness, J. Geophys. Res. Earth Surf. 118, doi:10.1002/jgrf.20061. READ (PDF from
https://www2.tulane.edu/~kmstraub/Publications/Straub_Esposito_2013.pdf): abstract; Secs. 2,
4 (Eqs. 1-7), 5.1; Tables 1-2. (The brief's "Straub and Wang 2013" is cited by Hajek and
Straub 2017 for TDB-10-1; that paper was not found; NOT READ.)

Source says:
- Tulane Delta Basin, 2.8 m x 4.2 m x 0.65 m; buildout to 3.1 m, then base-level rise "equal to
  the total sediment discharge divided by the desired delta-top area" (shoreline fixed). 70%
  quartz sand D50 110 um, 30% coal D50 440 um (noncohesive). Images every 1 min; topography
  every 2 min on three strike transects at 1.6, 2.1, 2.6 m (~1 mm resolution); ~415 mm of
  stratigraphy per run.
- Table 1: TDB-10-1: 78.2 h, Qs 0.011 L/s, Qw 0.451 L/s, Qw/Qs 41, base-level rise 5 mm/h.
  TDB-10-2: 39.3 h, Qs 0.022, Qw 0.902, 41, 10 mm/h. TDB-11-1: 77.2 h, Qs 0.011, Qw 0.902, 82,
  5 mm/h.
- Definitions: T_c = H_c / r with H_c the 95th percentile flow depth on the transect (maximum
  channel depth); T_ch = time for flow to visit 95% of the transect, t(f_d = 5%), compared
  with T_ch = (B_t - B_w)/v_c, v_c = q_s/h (Eq. 3); T* = T_c / T_ch, "the minimum number of
  times channelized flow visits a site during the basin-wide aggradation of one H_c". For
  pure aggradation, "T* can be estimated solely from knowledge of delta area, the width of a
  cross-section, and its wetted fraction": T* = A / (B_w (B_t - B_w)) (Eq. 7).
- Initial dry fraction on transects f_d,t=0 ~0.64 (TDB-10-1), 0.41 (TDB-10-2), 0.42
  (TDB-11-1), i.e. wetted fraction ~0.36 vs ~0.59 with doubled Qw.
- Table 2 (proximal / medial / distal): H_c (mm) 18.5/14.2/11.1 (10-1), 21.0/18.9/13.4 (10-2),
  21.0/18.5/13.7 (11-1); T_c (h) 3.70/2.84/2.23, 2.10/1.89/1.34, 4.20/3.70/2.74; measured T_ch
  (h) 0.67/0.67/0.65, 0.52/0.50/0.48, 0.70/0.70/0.68; T* 5.52/4.24/3.43, 4.03/3.78/2.78,
  6.01/5.29/4.01. "increases in Qw:Qs reduce channel mobility". Estimated T_ch with maximum
  depths overestimates measured T_ch; "When using mean channel depths, our estimated Tch values
  move closer to our measured Tch values." H_c falls downstream with the fraction of supply
  already deposited (chi).
- Abstract: completeness "increases as a function of t/Tc but decreases as a function of
  Tc/Tch".

Interpretation [INTERPRETATION]: in FluvTree terms N = 1/T* = 0.18-0.36 (using maximum channel
depth; would be ~2-3 times larger with mean depth). Doubling the aggradation rate together
with the supply raised N by ~30% (fewer visits per depth): channel speed did not keep up
one-for-one with aggradation, consistent with XES02 (X1) and in contrast with the cohesive DB07
(X4). Eq. 7 says that in a closed, purely aggrading fan delta N is a geometric quantity, N =
f_w (1 - f_w) B_t^2 / A, i.e. set by the wetted fraction and plan shape, not by the rate. In
a through-going river (most supply bypasses), the same algebra gives N = f_w (1 - f_w) B^2
sigma / Q_s, which is small when the deposited fraction of the flux is small. This is the
bridge from these fan-delta numbers to a valley river.

### X10. A twentyfold slower aggradation rate in a cohesive, single-thread delta (TDB-12, 0.25 mm/h) gave T_c = 49 h against 3.7 h for noncohesive braided TDB-10-1 (5 mm/h); RSL cycles are stored only if their range exceeds H_c or their period exceeds T_c (Li, Yu and Straub 2016; Hajek and Straub 2017)

Sources: Li, Q., Yu, L., and Straub, K. M. (2016), Storage thresholds for relative sea-level
signals in the stratigraphic record, Geology 44(3), 179-182 (volume/pages from memory,
UNVERIFIED), PDF https://www2.tulane.edu/~kmstraub/Publications/Li_etal_2016.pdf, READ in
part (abstract; experiment). Hajek, E. A., and Straub, K. M. (2017), Autogenic sedimentation in
clastic stratigraphy, Annu. Rev. Earth Planet. Sci. 45, 681-709, PDF from the same site, READ
in part (Figs. 3 and 8 captions).

Source says: TDB-12: constant Qw 1.7e-4 m3/s, Qs 3.9e-4 kg/s, sea-level rise 0.25 mm/hr,
"~18 channel depths of stratigraphy"; cohesive mixture (polymer, 1-1000 um, mean 67 um, after
Hoyal and Sheets 2009); hourly laser DEMs on a 5 mm grid. Hypothesis: RSL cycles with
H* = R_RSL / H_c > 1 and/or T* = T_RSL / T_c > 1 are stored; "no statistically significant"
differences from the control where both < 1. Hajek and Straub Fig. 3: TDB-10-1 "had a
laterally mobile, braided channel network due to noncohesive sediment introduced ... with a
high ratio of sediment to water flux (1:40)"; TDB-12 "had a more stable, single-thread channel
network caused by cohesive sediment introduced with a low ratio of sediment to water flux
(1:1,000)". Fig. 8: accommodation rates 5 mm/h (TDB-10-1) and 0.25 mm/h (TDB-12); T_c = 3.7 h
and 49 h.

My arithmetic: H_c = T_c x r = 49 h x 0.25 mm/h ~ 12 mm (TDB-12) and 3.7 x 5 = 18.5 mm (TDB-10-1,
matching Table 2 of X9).

Interpretation [INTERPRETATION]: NOT a clean aggradation-rate series: sediment, cohesion and
Qw/Qs all changed with the rate. Listed because it is the widest range of aggradation rate
(20x) in one lab with the same measurement scheme.

### X11. Abstract-level results on fans and braided rivers under aggradation (ABSTRACT ONLY unless stated)

- Whipple, K. X., Parker, G., Paola, C., and Mohrig, D. (1998), Channel dynamics, sediment
  transport, and the slope of alluvial fans: experimental study, J. Geol. 106,
  doi:10.1086/516053 (OpenAlex abstract; full text 403 at core.ac.uk; NOT READ). "Steady
  conditions were achieved by imposing a steadily rising base level, just in balance with the
  average sediment aggradation rate"; results fit "an expanding-flow channel model"; "a strong,
  inverse relationship between Qw and fan slope"; "a strong, but secondary, relationship
  between Qso and fan slope"; slope nearly independent of D at high transport stage; "no
  confident conclusions regarding the debate over the relative importance of 'sheet-floods'
  and braided channel flows can be drawn". No wetted-fraction numbers in the abstract.
- Cazanacli, Paola and Parker (2002), J. Hydraul. Eng. 128(3), 322-330,
  doi:10.1061/(ASCE)0733-9429(2002)128:3(322): "the average flow occupancy was 21% of the
  surface"; "The percentage of the surface remaining dry was found to decay harmonically with
  time"; reworking time (half of the initially dry surface visited) "is proportional to the
  average cross sectional area of flow and inversely proportional to the sediment supply."
- Sheets, Hickson and Paola (2002), Basin Research, doi:10.1046/j.1365-2117.2002.00185.x:
  "channelized flows serve mainly as conduits for sediment, while most deposition occurs via
  short-lived unchannelized flow events"; the averaging time "can be scaled in terms of the time
  required for a single channel-depth of aggradation, and in this form is constant through a
  four-fold variation of experimental subsidence rate" (see X3 for the "seven depths").
- Reitz, M. D., Jerolmack, D. J., and Swenson, J. B. (2010), Flooding and flow path selection on
  alluvial fans and deltas, GRL, doi:10.1029/2009GL041985: "The avulsion cycle occurs with a
  period that is predictable from conservation of mass"; "once a network of 4-5 channels is
  established, flow oscillates among these channels indefinitely".
- Clarke, L., Quine, T. A., and Nicholas, A. (2010), An experimental investigation of autogenic
  behaviour during alluvial fan evolution, Geomorphology 115, 278-285,
  doi:10.1016/j.geomorph.2009.06.033 (repository and search summaries only): "In the absence of
  any change in the extrinsic variables there is an autogenic transition from sheetflow to
  channelised flow as the experimental fans evolve"; an EGU 2011 abstract by the same group
  (as summarized by search, NOT OPENED) attributes it to declining aggradation as the fan area
  grows. Nicholas, A. P., Clarke, L. E., and Quine, T. A. (2009), A numerical modelling and
  experimental study of flow width dynamics on alluvial fans, ESPL 34(15), 1985-1993,
  doi:10.1002/esp.1839 (repository record; PDF restricted): "flow width is a function of fan
  aggradation rate", so equilibrium width models may be of limited use when aggrading. No
  numbers seen.
- van Dijk, M., Kleinhans, M. G., Postma, G., and Kraal, E. (2012), Contrasting morphodynamics
  in alluvial fans and fan deltas: effect of the downstream boundary, Sedimentology 59(7),
  2125-2145, doi:10.1111/j.1365-3091.2012.01337.x (search summary of the repository record
  only): "alluvial fans build up by sheet flow, whilst quasi-regular periods of incision cause
  temporary channelized flow"; backfilling weaker on fans than fan deltas.
- Piliouras, A., Kim, W., and Carlson, B. (2018 in OpenAlex; the brief's "2017"), Delta size and
  plant patchiness as controls on channel network organization in experimental deltas, ESPL,
  doi:10.1002/esp.4492 (OA copy https://www.osti.gov/servlets/purl/1469528, NOT READ): small
  deltas: "floods could completely fill the incised channel network"; large deltas: channel
  volume "could remain underfilled to keep channel memory"; plant patches increase channel
  number; large patches "enhance topset deposition and channel filling".

Interpretation [INTERPRETATION]: the abstract-level record is consistent: fan aggradation is
carried by unconfined or sheet flow, channels are erosional or bypass conduits, and flow width
grows with aggradation rate (Nicholas et al. 2009; Clarke et al. 2010, sheet flow giving way
to channels as aggradation slows). Reworking time ~ flow cross-section / supply (Cazanacli et
al. 2002) is the same law as v_c = q_s / h.

### X12. Braided bed-elevation distributions (no aggradation forcing): braided runs have the largest bed-elevation spread when scaled by mean flow depth; median elevation ~0.25 depths above the mean bed; standard deviation 6-9 mm in 1 mm sand (Garcia Lugo et al. 2015); a stage-independent width-depth indicator, wetted width ~ D^alpha, Y-shaped for braided reaches (Redolfi et al. 2016, ABSTRACT/summary only)

Sources: Garcia Lugo, G. A., Bertoldi, W., Henshaw, A. J., and Gurnell, A. M. (2015), The effect
of lateral confinement on gravel bed river morphology, Water Resour. Res. 51,
doi:10.1002/2015WR017081. READ in part, local PDF (methods; bed-elevation statistics section
around Figs. 6-8 and 10). Redolfi, M., Tubino, M., Bertoldi, W., and Brasington, J. (2016),
Analysis of reach-scale elevation distribution in braided rivers: definition of a new
morphologic indicator and estimation of mean quantities, WRR 52(8), 5951-5970,
doi:10.1002/2015WR017918. Full text NOT READ (QMRO and PMC returned a CAPTCHA); search summary
and Eos research spotlight read.

Source says:
- Garcia Lugo et al.: 27 runs, 1 mm sand, Q = 1.5-2.5 L/s, flume width 0.15-1.5 m, feed equal
  to transport (no net aggradation); detrended DEMs. Confined runs: near-Gaussian, low
  standard deviation. Alternate bars: median 3.5 mm, standard deviation up to ~10 mm.
  "Planform configurations characterized by wandering or braiding patterns ... show less
  pronounced changes, with a slowly decreasing median (from 3.5 to 1 mm) and standard
  deviation (from 9 to 6 mm)"; negatively skewed, fat-tailed (deep scours). Normalized by
  average flow depth, the median rises "to a value of around 0.25 for all the runs
  characterized by a wandering and a braided configuration", and the depth-scaled standard
  deviation shows "continuously increasing values for decreasing values of the stream power":
  "braided channels have the largest bed elevation variability, if it is scaled using the
  flow depth." (The Fig. 10 values themselves were not extracted.)
- Redolfi et al. (summaries): an indicator alpha from the bed-elevation frequency distribution,
  "a statistical width-depth curve averaged longitudinally"; total wetted width ~ D^alpha;
  "Larger alpha values correspond to Y-shaped riverbeds, while lower ones produce U-shaped";
  tested on 58 flume experiments and three braided gravel rivers; stage independent; no
  aggradation or supply analysis mentioned in the summaries.

Interpretation [INTERPRETATION]: for question 3, the measured "characteristic relief in flow
depths" for steady braided beds is: median bed ~0.25 mean depths above the mean bed (i.e. the
bulk of the bed is bar), with a fat lower tail of scours; in the fan deltas (X3, X7, X9),
maximum relief ~ one maximum channel depth ~ 1.5-3 mean depths. No study read here measured
how either changes with imposed aggradation rate; Madej et al. 2009 (EXPERIMENTS.md E26) is
the closest: oversupply between fixed walls lowered bar-to-thalweg relief from 4.0 to 2.8 cm
(moderate) and 2.1 cm (high). This is a gap.

## Synthesis by question (interpretation, built on X1-X12 and EXPERIMENTS.md)

1. Aggradation rate as the control. At fixed supply (XES02), faster accommodation gave a
   wider, shallower, more fully wetted network (wetted fraction 0.17 -> 0.23 -> 0.46; mean
   depth 5-9 mm -> 4 mm) and faster surface reworking (R 0.65 -> 1.33 -> 2.75 /hr), with local
   migration rate unchanged; avulsion, not migration, carried the extra reworking (X1). In a
   cohesive delta, doubling aggradation halved the channel time scale exactly (h* ~ 1, X4);
   in noncohesive deltas, doubling Qs, Qw and rise together made channels revisit each spot
   fewer times per channel depth (X9). Avulsion frequency rises with supply and sedimentation
   rate (Bryant et al. 1995; Ashworth et al. 2004, 2007; EXPERIMENTS.md E2, E16). Deposit
   partition: channel deposit ~95% where channels revisit a spot many times per depth (DB03-2)
   and ~60% where they do not (DB03-1) (X2, vague numbers); unchannelized flow does most
   deposition in XES99 (Sheets et al. 2002). Fan flow width grows with aggradation rate
   (Nicholas et al. 2009, abstract).
2. Fan deltas at different rates of aggradation: no series varies ONLY the aggradation rate
   at fixed Qs, Qw and sediment except within-run phases (XES02 slow vs rapid rise, X1/X2;
   DB07 progradation vs rise, X4; cohesive 2007 delta, X2). Between-run comparisons confound
   the rate with Qs, Qw (DB03-1 vs DB03-2; TDB-10-1 vs 10-2; XES99 stages) or with sediment
   (TDB-10-1 vs TDB-12).
3. Topographic signatures: the fan-delta surfaces carry one characteristic vertical scale, the
   (maximum) channel depth: it sets the compensation time T_C = H_c / r, the cap on single
   erosion/deposition events, and the stratigraphic collapse across six basins (X3, X7, X9,
   X10). Steady braided beds: median bed ~0.25 mean depths above the mean bed, spread largest
   in depth units for braiding (X12). No study read measured the elevation distribution
   against aggradation rate; this is a gap. The fixed-wall oversupply flume (Madej et al. 2009)
   lowered bar-to-thalweg relief by 30-48%.
4. Data: see Datasets. DB03-1 is in the NCED repository (dataset 17) and partly on this
   machine; XES02 scans partly on this machine (5 of 101), base-level curve on SERC.
5. Ratio for the model: see the table above. N (depths of aggradation per reworking) is
   O(0.2-4) in every aggrading laboratory fan delta, depending on the depth and reworking
   definitions; the experiments do not reach N << 1 because nearly all supply is deposited.
   Straub and Esposito's Eq. 7 makes this explicit; the through-going river version is
   N = f_w (1 - f_w) B^2 sigma / Q_s (X9, my algebra).

## Reworking against aggradation ratio

Definition used here: N = (time for channels to rework the surface) x (aggradation rate) /
(channel depth) = depths of aggradation per reworking. N << 1: channels rework the surface
many times per depth of aggradation (banks keep pace); N >> 1: the bed rises by more than a
depth before channels come back (surface left behind, avulsion and sheet flow). All arithmetic
mine, from the cited numbers; "rework" is defined differently in each row, as stated.

| Experiment | Reworking measure | T_rework | Aggradation (mm/hr) | Depth (mm) | N | Source |
|---|---|---|---|---|---|---|
| XES02-SS (stillstand, subsidence only) | 95% of dry surface visited, 3/R | 4.6 h | 1.85 (mean subsidence) | 5 | 1.7 | X1 |
| XES02-SR (slow rise) | 3/R | 2.25 h | 4.11 | 8 | 1.2 | X1 |
| XES02-RR (rapid rise) | 3/R | 1.09 h | 15.4 | 4 | 4.2 | X1 |
| DB03-1 | 3/R | 2.48 h | 5.0 | 6 (Wickert 2013) or 18 (Straub 2009) | 2.1 or 0.7 | X1, X3 |
| DB03-2 | 3/R | 76 h | 0.023 | 3 | 0.58 | X1 |
| DB03-1 vs DB03-2 | Rstrat = M h / rate with h = 10 mm | - | 5.0 / 0.023 | 10 (arbitrary) | 1/Rstrat = 0.38 / 0.08 | X2 |
| DB07 cohesive, progradation | 95% channel decorrelation | 23.5 h | ~0.23 (inferred: h* x h / T_ch = 1.08 x 5 / 23.5) | 5 | 1.08 (h*) | X4 |
| DB07 cohesive, base-level rise | 95% channel decorrelation | 12.5 h | 0.28 imposed base-level rise; ~0.36 inferred (0.90 x 5 / 12.5) | 5 | 0.90 (h*) | X4 |
| XES99 stages 1-3 | stratigraphic integral scale | ~7 depths | 4-fold range | 15-19 | ~7 | X3 (Sheets 2002 via Straub 2009) |
| DB03-1 | stratigraphic integral scale | 11 h | 5.0 | 18 | 3.1 | X3 |
| TDB-10-1 | compensation time T_C | 120-168 min | 5 | 10-14 (max) | 1 by construction | X3 |
| TDB-10-1 (noncohesive, 5 mm/h) | T_ch, 95% of transect visited | 0.65-0.67 h | 5 | 11-18.5 (95th pct) | 0.18-0.29 (1/T*) | X9 |
| TDB-10-2 (Qs, Qw, rate all x2) | T_ch | 0.48-0.52 h | 10 | 13-21 | 0.25-0.36 | X9 |
| TDB-11-1 (Qw x2) | T_ch | 0.68-0.70 h | 5 | 14-21 | 0.17-0.25 | X9 |
| BV-1 braided, no net aggradation | - | 3/R = 4.8 h | 0 | 12 | 0 | X1 |

Interpretation [INTERPRETATION]:
- In every aggrading laboratory fan delta with numbers, N is of order one (0.6-4 for "visit
  95% of the surface"; ~1 for 95% channel decorrelation; 3-7 for full stratigraphic averaging).
  None is in the N << 1 regime where banks would trivially keep pace. That is a consequence
  of the setup: these are closed fan deltas where all (DB03, DB07) or most supply is stored on
  the surface, so the aggradation rate is high compared with the through-flux.
- Within XES02 at fixed supply, N rose from ~1.2-1.7 to 4.2 when the accommodation rate went
  from 2-4 to 15 mm/hr: reworking sped up (R x 2-4) but less than aggradation (x 4-8), and the
  channels went shallow and wide (f_w 0.17 -> 0.46). This is the measured version of "banks
  fall behind the bed": the system responds by spreading flow (sheet-like, wider, shallower),
  not by deepening.
- Martin et al. (2009) at fixed supply found the opposite constancy (N ~ 1 in both phases)
  for a COHESIVE delta: there, the channel time scale tracked aggradation one for one.
- For DB03, lower N (DB03-2) went with more channel deposit (~95%) and higher N (DB03-1) with
  ~40% non-channel deposit (X2), which is the partition the FluvTree exchange term should
  produce: when channels cannot rework the surface within one depth of aggradation, part of
  the deposit is laid down outside channels.

## Datasets

| Experiment | Forcing | Measured | Where | Size / format | Local copy |
|---|---|---|---|---|---|
| DB03-1 (Sheets et al. 2007; SAFL Delta Basin 2003) | Qw 0.4 L/s, Qs 0.01 L/s, base-level rise matched to supply, 5.0 mm/hr; shoreline fixed at 2.5 m; 30 h | Overhead images every 15 s (Nikon NEF, corrected JPG "Ryyyy-mm-dd-hhmmss.jpg"); laser topography every 2 min on 3 strike transects at 1.50, 1.75, 2.00 m (0.8 mm horizontal, 0.9 mm vertical); deposit-face images | NCED Data Repository dataset 17, https://nced.umn.edu/node/181 ; folder Repository/long_term_dynamics/data/delta_basin; archive nfs.umn.edu:/ifs/umn/s/nfs/safl/nceddatarepo/archive/delta_basin.zip; Globus collection (link truncated on page); contact C. Paola | Sizes not stated; elevations in Excel ("pixels-above-bottom-of-image", one workbook per run day, 3 sheets = 3 lines); no license stated | PARTIAL: ~/Dropbox/Papers/Completed/Channel_mobility/Revising2012/analyses_and_work/DB03-1_depths/topo_02_04.txt (1.3 MB) and topo_02_04_clipped.txt (5.8 MB; 7015 rows x 77 columns; readme "Clip to between 530 and 3545"); units and layout not documented |
| DB03-2 (Martin 2007) | Qw 0.4 L/s, Qs ~4e-5 L/s, rise 0.023-0.030 mm/hr | Overhead images; final deposit composite images | Same NCED dataset 17 | Not stated | None found |
| XES02 / XES 02-1 (Kim et al. 2006a, b) | Qw 1.5 m3/hr, Qs 0.0182 m3/hr; hinge subsidence 0-3.7 mm/hr; slow (108 h), rapid (18 h) and superimposed base-level cycles, amplitude 0.11-0.21 m, max 22.3 mm/hr; 310 h | 101 topographic scans (laser 0.1 mm on land, sonar 1 mm under water; 0.05 m dip x 0.01 m strike grid); subsidence every 4 min; overhead images | Base-level curve: SERC file 12180, base_level_data_xes.xls (646 kB, CC BY-NC-SA), sourced from the NCED repository; movie in the JSR (SEPM) data archive http://www.sepm.org/archive/index.html; full image/scan set: NCED repository presumed, dataset page NOT FOUND (NCED site returned Cloudflare checks) | Scans ASCII x y z (mm), CR line endings, 261 x 111 grid (~470 kB each) | PARTIAL: ~/Dropbox/Papers/Completed/Channel_mobility/Revising2012/analyses_and_work/XES02/topo/gridscan002/008/018/025/030.dat (5 scans); image stacks were on a USB drive "/mnt/usb/Decorrelation/FILES/XES02/{baselevel_constant,baselevel_fall,baselevel_rise}" (only 2008 file-manager metadata survives in ~/Dropbox/MIT_ClassesItook/Summer 08/.../OldFiles 1/.nautilus) ; NOT FOUND on this machine |
| Wickert et al. 2013 analysis files | - | Measured parameters, decay fits, scripts (Matlab, Python), parameter tables (.ods, .txt) | Local only | small | ~/Dropbox/Papers/Completed/Channel_mobility/ (1.9 GB total incl. drafts); measured_parameters_20FEB2012.txt has depths differing from published Table 2 (see X7) |
| DB07 cohesive delta (Martin et al. 2009; Hoyal and Sheets 2009) | Qw 0.167 L/s, Qs 1.7e-4 L/s, rise 0.28 mm/hr after 100 h progradation | Laser scans (0.1 mm), overhead images | ExxonMobil/SAFL; no repository found | - | None found |
| TDB-10-1, TDB-10-2, TDB-11-1 (Straub and Esposito 2013; Wang et al. 2011) | Tulane Delta Basin; Qs, Qw, rise rate in X9 | Images every 1 min; topography every 2 min on 3 transects; sectioned deposits | GSA Data Repository item 2011239 (movie, methods) for TDB-10-1; Tulane data via SEAD (prefix 10.26009) per EXPERIMENTS.md, not checked here | Not stated | None |
| TDB-12 (Li et al. 2016; Straub et al. 2015) | cohesive, 0.25 mm/hr rise | Hourly laser DEMs, 5 mm grid | Not checked | - | None |
| XES02 cross-stream relief, exploratory (my computation, not a result) | - | From the 5 local scans: detrended cross-stream standard deviation 5-17 mm at 1.5-2.5 m from the inlet (5-95% range 9-41 mm); conical fan shape not removed, no fluvial/wet mask, phases not identified | - | - | Script inline in this session's log; NOT a finding |

## Sources checked

Local PDFs (~/Dropbox/references), READ in part or full: Wickert et al. 2013; Wickert 2007 (MS
thesis); Straub et al. 2009; Wang, Straub and Hajek 2011; Straub, Paola, Kim and Sheets 2013 (file
labeled 2014); Kim et al. 2006a, 2006b; Martin et al. 2009 (full text; EXPERIMENTS.md had the
abstract); Parker et al. 1998; Ganti et al. 2011; Paola et al. 1999 (scanned, OCR'd);
Sapozhnikov and Foufoula-Georgiou 1997; Lindsay and Ashmore 2002; Garcia Lugo et al. 2015.
Extracted but not used: Paola et al. 2001 (GSA Today; XES design, no rate series); Powell, Kim and
Muto 2012 (Qs and Qw matrix, progradation without base-level rise: autogenic storage-release
time scale falls with Qs, rises with Qw; abstract read, numbers not extracted); Kim, Sheets and
Paola 2010 (tilting; abstract); Straub and Pyles 2012 (submarine); Brasington, Vericat and Rychkov
2012 (grain-scale roughness, not relief); Hsu et al. 2015 (data management; not read); Paola et
al. 2009 (review; not read).

Web, READ: Straub and Esposito 2013, Li, Yu and Straub 2016, Hajek and Straub 2017 (PDFs from
www2.tulane.edu/~kmstraub/Publications/); NCED Delta Basin page https://nced.umn.edu/node/181;
SERC file page 12180.

ABSTRACT ONLY (OpenAlex API or repository records): Whipple et al. 1998; Cazanacli et al. 2002;
Sheets et al. 2002; Reitz, Jerolmack and Swenson 2010; Ashworth, Best and Jones 2004 (OpenAlex
lists it as 2003) and 2007 (listed 2006); Piliouras, Kim and Carlson 2018; Clarke, Quine and
Nicholas 2010 and Nicholas, Clarke and Quine 2009 (repository records); van Dijk et al. 2012
(search summary); Redolfi et al. 2016 (search summary and Eos spotlight).

Dead ends: core.ac.uk PDF of Whipple et al. 1998 (403); QMRO and PMC for Redolfi et al. 2016
(CAPTCHA; the PMC id PMC5042110 is Williams, Measures, Hicks and Brasington 2016, Rees River
Delft3D DoD study, not Redolfi); Utrecht repository for van Dijk 2012 (no response); Straub lab
"Straub_Wang_2013.pdf" (404; the paper may not exist under that name; Hajek and Straub 2017 cite
"Straub & Wang 2013" for TDB-10-1); NCED node pages near 181 (Cloudflare "Just a moment" or 404);
Gloucestershire PDF of Nicholas et al. 2009 (restricted). No XES02 image/scan dataset page found.
NOT READ (not attempted for time, or no access): Hickson et al. 2005; Kim and Paola 2007; Kim et al.
2006 JGR full shoreline analysis; Heller and Paola 1996; Hoyal and Sheets 2009 full text; Bufe et
al. 2016 and 2019 (covered in EXPERIMENTS.md E13 and THREADS.md B3); Limaye 2020 (EXPERIMENTS.md
E18); Sapozhnikov and Foufoula-Georgiou 1996; Foufoula-Georgiou and Sapozhnikov 2001; Bertoldi et
al. 2009, 2011 topography; Ashmore 2013; Leduc et al. 2019 and Peirce et al. 2018 (EXPERIMENTS.md
E17); Brasington et al. 2012 relief; Lane et al. 2003; Kasprak et al. 2019 (not found by search);
Singh et al. flume topography; Williams et al. Rees River DoDs (only the PMC model paper seen).
Local search for data: find over ~/Dropbox, ~/data, /data, /media, /mnt, ~ (depth 8) for DB03,
DB-03, XES0*, "Delta Basin", Decorrelation, channel*mobility: hits listed in Datasets; /data and
~/data do not exist; /media/awickert and /mnt returned nothing (no mounted drives).
