# Aggradation rate in braided and fan-delta experiments: channels, relief, mobility, topography

STATUS: IN PROGRESS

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
needs a FIXED NUMBER of channel depths of aggradation (about 3-7, depending on which depth)
to visit the whole surface, independent of a fourfold change in subsidence when Qs and Qw
were scaled together (XES99 stage 3). In FluvTree terms, the ratio T_agg / T_rework is not
free in these runs: the channels self-adjust so that it stays O(0.15-0.3) per depth, i.e.
surface reworking keeps pace with aggradation. The XES99 stage 3 test is confounded, though:
Qs and Qw were cut along with subsidence, so it does not isolate aggradation rate at fixed
supply. Also, T_C is a statement about stacking and surface roughness (channel depth as the
relief), which is the "characteristic relief in flow depths" sought in question 3 for
fan deltas: relief ~ one (maximum) channel depth.

## Reworking against aggradation ratio

## Datasets

| Experiment | Forcing | Measured | Where | Size / format | Local copy |
|---|---|---|---|---|---|

## Sources checked
