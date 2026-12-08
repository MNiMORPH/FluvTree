# Tofelde et al. (2019) equilibria against GRLP's equilibrium relation

STATUS: COMPLETE (2026-12-06; see end)

Sources are logged as they are checked; results are appended as they are produced.

## Source log

- `NOTES.md` (earlier agent, this folder): setup, transient of IQs,in_DQs,in, digitized Fig. 6e width.
- Supplement `esurf-7-609-2019-supplement.pdf` (this folder): 10-min tables for all 7 runs (inlet, outlet bed height, slope, Qs,out). Parsed by `parse_supplement.py` (below).
- Paper text (`~/projects/alluv-no-knickpoints/agents/text/O/kn/Tofelde et al. - 2019 - ....txt`): Methods p. 611-614, Results p. 614-619. Qs,out: "collecting the discharged sediment in a container over a 10 s period and measuring its volume" (p. 612). Steady state judged by authors: Qs,in ~ Qs,out and "a constant slope for over more than 30 min" (p. 612-613).
- Fig. 6 (paper p. 618, raster on PDF page 10): widths of all runs, read below by `digitize_fig6_widths.py`. Qs,out panels plotted as Qs,out / 1.3 mL/s: they confirm that the supplement's Qs,out values are in mL/s (Ctrl late values ~2-4 x Qs,ref in both).
- Wickert & Schildgen (2019), `~/Dropbox/references/Wickert, Schildgen - 2019 - Long-profile evolution of transport-limited gravel-bed rivers.pdf`, Eqs. 3-19.
- GRLP code `~/models/GRLP/grlp/grlp.py` (HEAD 0650410): `basic_constants` (l. 154-161), `bedload_lumped_constants` (l. 163-169), `compute_channel_width` (l. 912-919), `compute_flow_depth` (l. 922-926), equilibrium slope (l. 1330-1374).
- AW's scripts `~/Dropbox/Papers/Completed/TerraceAggradationIncision_Experiments/GRLP_Qs_Qw_Tofelde_Experiments{,_2}.py`: GRLP run with Q = 9.5e-5 m3/s, Q_s = 8.385e-7 m3/s (= 1.29 mL/s x 0.65, solids), B = 0.20 m, S0 = 0.075, intermittency 1, k_Qs multiplied by 4.64 ("sand moves more readily in the experiment than the field relationship would indicate ... scours are important in braided systems"). Version _2 also halves Q_s ("Some of the incoming sediment is not bedload") and notes suspended load ~100x bedload. No measured data are compared in either script; they draw GRLP profiles only.
- `summary_runs.docx`: Qs,in "1.29 ml/s (incl. pores)" (bulk volume). Observation for MC_DS_01 (= DQs,in): "the change in Qs in does not affect Qs out so much, but it has large influence on the slope". MC_IW_01 (= IQw): "at 430: large amount of landsliding in lower half of the stretch, results in high variability in Qs_out".
- `SedHopperCalibration.ods`: hopper settings 2-7 give 0.20, 0.85, 1.33, 1.82, 2.31, 2.83 mL/s incl. pores.
- `SmallFlume_JuanLouis_1.ods` (sheets Run, Slope_Qs_analysis): a SEPARATE fixed-width flume, width 1.905 cm, Qw = 12.02 mL/s, Qs,in stepped 2.31, 1.82, 1.33, 0.85, 0.20, 0.53 mL/s (incl. pores), slope from inlet/outlet heights over 86.04 cm. Grain size not recorded ("Guessing the ~100 um standard sand - not even checking this D"). A wall-bound control: used below. Note: its column "Qs, no pores" is Qs/0.65, not Qs x 0.65 (inverted); exponents are unaffected.
- `~/Dropbox/Papers/InProgress/Tofelde_JeanLouisFlume/SedTrans_Equations_for_Tofelde.pdf` (3 handwritten pages): MPM-type q_s* = phi (tau* - tau*_c)^(3/2) -> nonlinear diffusion dz/dt = -k1 h^(3/2) d2z/dx2; plan "Measure h, S at known Q", back out Manning n = b h^(5/3) S^(1/2) / Q. No numbers.
- FluvTree sand closure `/home/awickert/models/FluvTree-backwater/src/fluvtree/closures/sand.py`: self-formed cohesive-bank width, Engelund-Hansen + Manning; fixed-width form Q_s = k_w Q^1.7 b^-0.7 S^1.65.
- Not on this machine: Malverti et al. (2008), Seizilles et al., Abramian et al., Devauchelle et al. laminar-channel papers. Lajeunesse, Malverti & Charru (2010) is present (turbulent bedload). Laminar thresholds quoted below are therefore from memory and marked UNVERIFIED.

## 1. GRLP's equilibrium relation (from Wickert & Schildgen 2019 and grlp.py)

Assumptions (W&S 2019 p. 20-23): (1) transport-limited river, (2) bedload only, single grain size D, (3) normal flow, wide rectangular channel (b >> h), depth-slope stress tau_b = rho g h S, all stress is skin friction (no bedforms), (4) channel-forming flow with intermittency I (I = 1 in a flume), (5) **threshold (Parker 1978) channel: bed Shields stress tau_b* = (1 + eps) tau_c*, width adjusts to hold it.**

- Transport (Wong & Parker 2006 MPM, Eq. 3): q_s = phi R^(1/2) g^(1/2) D^(3/2) (tau_b* - tau_c*)^(3/2); phi = 3.97, tau_c* = 0.0495 (Wong & Parker 2006); R = (rho_s - rho)/rho = 1.65 (rho_s = 2650, rho = 1000 kg m-3).
- Threshold closure (Eq. 7): tau_b* = (1 + eps) tau_c*, eps = 0.2 (Parker 1978). Hence q_s = k_qs D^(3/2), k_qs = phi R^(1/2) g^(1/2) eps^(3/2) tau_c*^(3/2) (Eq. 8).
- Depth (Eq. 9): h = R (1 + eps) tau_c* D / S.
- Resistance (Manning-Strickler, Eqs. 10-12): u = 8.1 (h/lambda_r)^(1/6) (g h S)^(1/2), lambda_r = 6.8 D (Clifford et al. 1992) -> u = 5.9 g^(1/2) h^(2/3) S^(1/2) D^(-1/6). (Code uses 0.17 = 1/5.9.)
- Width (Eq. 16): b = k_b Q S^(7/6) / D^(3/2), k_b = 0.17 g^(-1/2) R^(-5/3) (1 + eps)^(-5/3) tau_c*^(-5/3).
- Sediment discharge (Eqs. 17, 19): **Q_s = k_Qs I Q S^(7/6)**, k_Qs = k_qs k_b = 0.17 phi eps^(3/2) / (R^(7/6) (1+eps)^(5/3) tau_c*^(1/6)); independent of D.
- **Equilibrium slope** (grlp.py l. 1334, uniform Q and Q_s, no uplift): **S = (Q_s / (k_Qs I Q))^(6/7)**. Exponents: +6/7 on Q_s, -6/7 on Q; only the ratio Q_s/Q matters.
- Equilibrium width b proportional to Q S^(7/6) D^(-3/2) = Q_s / (k_qs D^(3/2)): the width is Q_s divided by the fixed per-width flux. Width scales as Q_s^1 Q^0 at equilibrium. Depth h proportional to D/S.
- Q_s in GRLP is a solid (pore-free) volume flux; the flume's Qs,in is bulk (incl. pores), converted with (1 - lambda_p), lambda_p = 0.35 as in grlp.py (AW's scripts used 0.645).

Numbers of the lumped constants: computed by `grlp_equilibrium.py` (below), checked against W&S's printed k_qs = 0.0157, k_b = 2.61, k_Qs = 0.041.

Verified by `equilibria.py` (output `equilibria.out`, section 1): k_qs = 0.0157, k_b = 2.606, k_Qs = 0.0410, matching W&S's printed 0.0157, 2.61, 0.041.

## Scripts and outputs (all in this folder)

| script | output | role |
|---|---|---|
| `parse_supplement.py` | `supplement_all_runs.csv`, `parse_supplement.out` | all 7 supplement tables, 499 rows; check: the IQs,in_DQs,in rows are IDENTICAL to the earlier hand transcription (74/74) |
| `digitize_fig6_widths.py` | `fig6_widths_10min.csv`, `digitize_fig6_widths.out` | wetted width of all 6 panels READ FROM FIG. 6; check: panel e reproduces the earlier agent's digitization to 0.05 cm max; IQw 35.9 -> 16.8 cm (text: ~35 -> ~15), DQw 29.3 -> 45.7 cm (text: ~25 -> ~45), Ctrl_2 22.5-36.8 cm (text: ca. 20-35) |
| `equilibria.py` | `equilibria.out` | everything below (sections 1-10 of the output) |
| `fig_slope_vs_QsQw.py` | `fig_slope_vs_QsQw.pdf/.png` | the figure; `figcheck` clean |

## 2. The experimental equilibria (measurement)

PROPOSED criterion, applied uniformly: a phase is steady if the mean slope over its last 60 min differs from the mean over the 60 min before by no more than 0.002 (about 3 % of S, twice the authors' rounding of 0.001). Every phase passes it, so I also fit an exponential approach S(t) = S_inf + A exp(-(t - t_switch)/T) to every step; where S_inf departs from the window mean, the phase is still moving. Qs,in and Qw are the supplement's settings; Qs,in is bulk (incl. pores). Width is the WETTED width READ FROM FIG. 6 (no width for Ctrl_1). D = 144 um in all runs.

| run | phase | t [min] | Qw [mL/s] | Qs,in [mL/s] | S, last 60 min (sd, n) | S_inf (exp. fit) | dS/dt [/100 min] | Qs,out [mL/s] | Qs,out/Qs,in | b [cm] (figure) |
|---|---|---|---|---|---|---|---|---|---|---|
| Ctrl_1 | ref | 630-690 | 94.6 | 1.29 | 0.0700 (0.0000, 3) | - | 0.0000 | 3.02 | 2.34 | - |
| Ctrl_2 | ref | 630-690 | 94.6 | 1.29 | 0.0683 (0.0015, 6) | - | -0.0023 | 2.80 | 2.17 | 26.1 |
| IQw | spin-up | 180-240 | 94.6 | 1.29 | 0.0735 (0.0008, 8) | - | -0.0027 | 6.39 | 4.95 | 35.9 |
| IQw | Qw x2 | 480-540 | 189.2 | 1.29 | 0.0436 (0.0008, 7) | 0.0438 +- 0.0003 (T 58 min) | +0.0024 | 5.82 | 4.51 | 20.5 |
| DQw_IQw | spin-up | 180-240 | 94.6 | 1.29 | 0.0727 (0.0010, 6) | - | +0.0006 | 6.00 | 4.65 | 28.2 |
| DQw_IQw | Qw /2 | 420-480 | 47.2 | 1.29 | 0.0833 (0.0008, 6) | 0.0858 +- 0.0013 (T 144 min) | **+0.0040** | 1.33 | 1.03 | 45.6 |
| DQw_IQw | back to ref | 630-690 | 94.6 | 1.29 | 0.0697 (0.0014, 6) | 0.0699 +- 0.0003 (T 38 min) | +0.0023 | 4.23 | 3.28 | 29.9 |
| DQs | spin-up | 180-240 | 94.6 | 1.29 | 0.0789 (0.0004, 7) | - | +0.0008 | 6.68 | 5.18 | 40.3 |
| DQs | Qs,in /5.9 | 540-600 | 94.6 | 0.22 | 0.0615 (0.0008, 6) | 0.0573 +- 0.0015 (T 225 min) | **-0.0037** | 3.92 | 17.80 | 20.8 |
| IQs_DQs | spin-up | 180-240 | 94.6 | 1.29 | 0.0698 (0.0008, 6) | - | +0.0014 | 6.23 | 4.83 | 26.8 |
| IQs_DQs | Qs,in x2 | 420-480 | 94.6 | 2.60 | 0.0772 (0.0010, 6) | 0.0786 +- 0.0016 (T 130 min) | +0.0009 | 4.00 | 1.54 | 48.1 |
| IQs_DQs | back to ref | 660-720 | 94.6 | 1.29 | 0.0698 (0.0010, 6) | 0.0695 +- 0.0004 (T 45 min) | +0.0014 | 4.97 | 3.85 | 39.6 |
| BLF | after base-level fall | 420-480 | 94.6 | 1.29 | 0.0740 (0.0006, 6) | - | -0.0023 | 7.23 | 5.61 | 41.7 |

- Excluded: BLF 0-240 min (outlet 14 cm higher, slope 0.047 still rising through the phase). Spin-up phases are included as reference states; the authors call them quasi-steady (p. 611).
- Reference conditions (Qw 94.6, Qs,in 1.29), 9 steady phases from 7 runs: S = 0.0719 mean, sd 0.0033 (0.0683-0.0789). The return phases come back to 0.0697-0.0698 within ~40 min. This equilibrium is real and reproducible.
- Still moving at the end: DQs (Qs,in /5.9; S falling 0.0037 per 100 min, asymptote 0.057) and DQw (Qw /2; rising 0.004 per 100 min, asymptote 0.086). IQs (Qs,in x2) is level over its last ~100 min, but see section 4, H4: it holds about the mass delivered, not GRLP's equilibrium.
- Qs,out exceeds Qs,in in every reference state by 2.2-5.6 x (Fig. 6 shows the same in normalized form, so this is not a unit error). The authors' text says the spin-up reached "Qs,out approximately equaled Qs,in" (p. 611); their own numbers do not show it.
- Independent equilibria behind each perturbation: ONE run each (IQw, DQw, DQs, IQs, none repeated).

## 3. Comparison with GRLP

### (a) Absolute (equilibria.out, section 3a)

| quantity | GRLP (k_Qs = 0.041, D = 144 um, solids = 0.65 x bulk) | flume, reference state |
|---|---|---|
| equilibrium slope | 0.269 | 0.0719 (n = 9): **3.7 x lower** |
| width at GRLP's own slope | 30.9 m | - |
| threshold width at the MEASURED slope (b = k_b Q S^(7/6)/D^1.5) | 6.2-7.4 m | 0.26-0.42 m (wetted): **16-24 x narrower** |
| threshold depth at the measured slope (h = R(1+eps)tau_c* D/S) | 0.20 mm (1.4 D) | not measured; 1.0-1.4 mm estimated (section 4): **5-7 x deeper** |
| k_Qs multiplier that makes the measured S GRLP's equilibrium | - | 4.19-4.95 in the 9 reference phases (geometric mean 4.67; AW's 2019 script used 4.64), but **0.95 (DQs) to 8.66 (IQs)** across perturbations |

So the reference equilibrium is not GRLP's: the slope is 3.7 x lower than GRLP predicts and the channel 16-24 x narrower than the threshold width at that slope. A single multiplier (4.7) fixes the reference slope but not the perturbations, and not the width.

### (b) Relative, coefficient-free (sections 3b, 7)

GRLP: S ~ Qs^(+6/7) Qw^(-6/7), +-0.857; at equilibrium b ~ Qs^1 Qw^0, and b ~ Q S^(7/6).

| test | measured | n of points (independent runs) | GRLP |
|---|---|---|---|
| ln S on ln Qs,in and ln Qw, pooled | alpha = 0.082 +- 0.044, beta = -0.467 +- 0.084 | 13 phases; the Qs and Qw exponents each rest on 2 unrepeated runs | +0.857, -0.857 |
| IQw step (Qw x2), asymptote | -0.713 [-0.723, -0.702] | 1 run | -0.857 |
| DQw step (Qw /2), asymptote | -0.256 [-0.277, -0.234] (still moving) | 1 run | -0.857 |
| DQs step (Qs,in /5.9), asymptote | +0.128 [+0.114, +0.143] (still moving) | 1 run | +0.857 |
| IQs step (Qs,in x2), asymptote | +0.128 [+0.098, +0.157] | 1 run | +0.857 |
| same with Qs,out as the load | alpha' = 0.165 +- 0.056, beta' = -0.642 +- 0.093 | 13 | +0.857, -0.857 |
| width, ln b on ln Qs,in, ln Qw | a_s = 0.30 +- 0.10, a_w = -0.58 +- 0.19 | 12 | 1, 0 |
| width, ln b on ln Qw, ln S | r = 0.23 +- 0.37, p = 1.72 +- 0.66 | 12 | 1, 7/6 |
| b/(Q S^(7/6)) | 4.2e4 to 1.75e5 m^-1 s (factor 4.2 spread) | 12 | constant, 1.51e6 |

- The best-converged step, Qw x2, comes within 17 % of GRLP's exponent (-0.71 against -0.857; S ratio 0.61 against 0.55). Every other step falls far short of GRLP's slope change, and in the aggradational ones (Qs,in x2, Qw /2) the slope changed by an eighth to a fifth of GRLP's change (0.0074 of 0.058; 0.0106 of 0.059).
- The width does the opposite of GRLP's: it narrows when Qw rises (35.9 -> 20.5 cm) and widens when Qw falls (28.2 -> 45.6 cm); GRLP's equilibrium width does not depend on Qw. Width follows slope (p = 1.72 +- 0.66) more than discharge.
- Fixed-width control (separate 1.905 cm flume, ONE run, grain size unknown): S ~ Qs,in^(0.511 +- 0.037) (6 steps) or ^(0.472 +- 0.047) (4 steady steps), i.e. Qs ~ S^2.0-2.1 at fixed Qw and b. When the walls fix the width, slope answers supply 4-6 x more strongly than in the 2.5 m flume.

Figure `fig_slope_vs_QsQw.png`: measured slopes against Qs,in/Qw, GRLP's line (black) and GRLP with k_Qs x 4.7 (gray), fixed-width flume in gray squares.

## 4. What the mismatch implies for the transport mechanics (HYPOTHESES, ranked by the support in the numbers)

Governing numbers, computed for every phase end (equilibria.out, section 4). DEPTH IS NOT MEASURED. It is estimated from q = Qw/b (wetted width read from the figure) and the measured S, two ways: laminar sheet flow, q = g S h^3/(3 nu), and GRLP's own turbulent Manning-Strickler law. Assumed: nu = 1.0e-6 m2/s (water temperature not reported), sigma = 0.072 N/m (dye may lower it). Settling velocity of 144 um quartz: 1.40 cm/s (Ferguson & Church 2004, C1 = 18, C2 = 1.0); Re_p = 6.95; D* = 3.64. Critical Shields stress for this sand: 0.060 (Soulsby-Whitehouse) or 0.069 (Brownlie): both formulas FROM MEMORY, UNVERIFIED; GRLP uses 0.0495.

| quantity | reference states (range) | all steady phases (range) | how it is computed |
|---|---|---|---|
| flow Reynolds number Re = q/nu | 227-362 | 104-924 | width only, no depth needed |
| depth h | 1.0-1.2 mm (lam.), 1.0-1.4 mm (turb.) | 0.6-2.8 mm | estimated |
| relative submergence h/D | 7-10 | 4-19 | estimated |
| Shields stress tau* | 0.30-0.34 (lam.), 0.31-0.40 (turb.) | 0.22-0.51 | estimated |
| transport stage tau*/tau_c* (0.060) | 5.0-5.7 (lam.) | 3.6-8.5 | estimated |
| Froude number | 2.4-2.9 (lam.), 2.2-2.3 (turb.) | 1.7-3.7 | estimated |
| Rouse number w_s/(0.41 u*) | 1.1-1.3 | 1.0-1.5 | estimated |
| shear Reynolds number u* D/nu | 3.8-4.1 | 3.5-4.1 | estimated (laminar depth) |
| Weber number rho u^2 h/sigma | 0.7-1.6 | 0.2-6.4 | estimated |

**H1 (strongest). The width is not a Parker threshold width; GRLP's transport law is roughly right at the width the flume actually has.** Evaluated at the measured wetted width and slope, with no width closure and no fitted coefficient, GRLP's own Wong-Parker MPM predicts the supplied load within a factor 0.98-1.88 (laminar depth; 0.99-2.10 with the turbulent depth) in 11 of 12 steady phases (geometric mean 1.62 with the laminar depth, 1.94 with the turbulent depth; the twelfth is DQs, 6.3, still incising and exporting 18 x its supply) (section 10). GRLP's full closure, by contrast, is off by 4.7 in k_Qs. So the factor AW found in 2019 belongs to the width closure, not to the transport law. The channel runs at tau* ~ 0.32, five to six times critical, where Parker's closure holds 1.2 x critical; at that stage MPM's per-width flux is ~130-210 x its value at (1 + eps) tau_c*, so a 16-24 x narrower channel carries the supply at a 3.7 x lower slope. What holds the width there is open. One candidate, from the numbers: with the laminar depth, tau* is nearly constant across all steady phases (mean 0.319, CV 0.08, 0.25-0.34), much more so than with the turbulent depth (CV 0.20). Width may adjust to hold a Shields stress of ~0.3, a threshold-like channel at a much higher stage (as if eps ~ 4-5 instead of 0.2), perhaps because damp sand banks stand steep by capillary cohesion and fail by collapse, not by grain-by-grain entrainment.

**H2. Laminar to transitional, supercritical, grain-scale flow: the hydraulics GRLP's width and depth rest on do not apply.** Re = 104-924 with no assumption about depth; the open-channel laminar-turbulent transition is ~500 (Lajeunesse et al. 2010, Sect. 3.2, VERIFIED in the local PDF), so every reference state is laminar or nearly so. Flow is ~7-10 grains deep, supercritical (Fr 2-3), hydraulically smooth (u* D/nu ~ 4; viscous sublayer 11.6 nu/u* ~ 0.4 mm ~ 2.7 D, so the grains sit inside it), and surface tension matters (We ~ 1; capillary length 2.7 mm > h). GRLP's Manning-Strickler law (8.1 (h/6.8D)^(1/6)) is for turbulent flow over a rough bed with h >> D, so its depth and width (Eqs. 9-16) cannot hold here. The laminar collapse of tau* (H1) supports laminar resistance. The Rouse number of 1.1-1.3 would mean much suspension in a deep flow, but a profile seven grains deep has no room for one: "suspension" here is long saltation. AW's 2019 note that suspended load is ~100 x bedload is not testable from these data.

**H3. The inlet supply is not the load the channel carries.** Qs,out/Qs,in = 2.2-5.6 at every reference state, ~1.0 at Qw /2, 1.5 at Qs,in x2, 17.8 at Qs,in /5.9. Either the channel takes sand from its own walls (the run log records "large amount of landsliding" in IQw), or the 10-s grab over-measures. A budget test on DQw points both ways: Qs,out ~ Qs,in, yet the inlet rose 3.3 cm. With Qs,out as the load the slope exponent is still only 0.165 +- 0.056, so H3 does not explain the weak slope response on its own, but it does mean Qs,in/Qw is not the controlling ratio GRLP assumes.

**H4. The supply steps never reached GRLP's equilibrium; there was not enough mass or time.** For Qs,in x2, GRLP's new equilibrium (S 0.070 -> 0.127, outlet fixed) needs a 23 cm rise at the inlet, 138-230 L of sand (b = 0.3-0.5 m), 29-49 h of the excess supply. The phase lasted 4 h and delivered 18.9 L; the measured 3.0 cm rise, as a wedge, holds 18-30 L. The slope moved about as far as the delivered mass allows (the paper agrees: "We did not run the experiments long enough to analyze the adjusted steady-state phase", p. 622). The Qs,in exponent of ~0.1 is therefore a lower bound, not a test of GRLP's 0.857. The Qw /2 step is aggradational and limited the same way. The tests of equilibrium that stand are the reference states (n = 9) and the Qw x2 step (one run, well converged): -0.71 against -0.857.

**H5. Response time: after Qw steps the profile adjusts 25-40 x faster than GRLP's diffusion predicts.** Measured e-folding times: 38-58 min after Qw steps, 130-225 min after supply steps. GRLP's slowest diffusive mode on 4 m with n = 7/6 and Qs,in: 1551 min; with Qs,out: 690 min (section 8). Fig. 5 shows the change confined to the upstream ~1-1.5 m, and T ~ L^2 makes that 7-16 x faster. This is the same discrepancy AW met in 2019 ("tmult = 25. # Experimental scaling factor -- why needed?", later 200).

**H6. The transport law at fixed width is steeper in S than GRLP's form.** The fixed-width flume gives Qs ~ S^2.0-2.1 (alpha_fixed 0.47-0.51), against: MPM far above threshold with Manning-Strickler, S^1.05; Engelund-Hansen with Manning (FluvTree sand, fixed width), S^1.65; laminar flow with qs ~ tau*^2, S^1.33. A threshold term steepens any of them, so this fits a law with a threshold at a moderate stage. Weak: one run, grain size not recorded, and its q (6.3 cm2/s, Re 631) is twice the big flume's. In the big flume, a per-width fit of qs on q and S is unconstrained (m = 0.14 +- 0.69, n = -0.03 +- 2.19, 12 points) because the wetted width carries the noise.

Laws at the measured width (section 10, ratio Q_pred/Qs,in, geometric mean over the steady phases, laminar/turbulent depth): WP-MPM 1.62/1.94; Engelund-Hansen 0.81/0.77 (but scatter sd ln 0.79/0.74, and 0.21 at Qw /2); Lajeunesse et al. (2010) Eq. 35 (turbulent law, VERIFIED on the page) 2.76/3.39 against Qs,in, 0.71/0.88 against Qs,out. None is ruled out; MPM has the least scatter against the supply.

**FluvTree / SRLP sand closure** (`src/fluvtree/closures/sand.py`). Self-formed (cohesive mud banks): Q_s ~ Q S^(5/6), so S ~ (Qs/Q)^(6/5): exponents +-1.2, further from the flume than GRLP. Width b ~ Q S^(7/6), the same form as GRLP, so it fails the width test the same way. Fixed-width form (Q_s ~ Q^1.7 b^-0.7 S^1.65, so S ~ Qs^0.61 Q^-1.03 b^0.42): its 0.61 is close to the fixed-width flume's 0.47-0.51, and its Qw exponent (-1.03) brackets the IQw step (-0.71) with GRLP's. With the measured widths it predicts S x1.95 for Qs,in x2 (measured 1.10, mass-limited, H4). Neither closure has a width rule that sets b by Shields stress in laminar flow.

## 5. Measurements that would tell the hypotheses apart

1. **Flow depth** (DEM of the bed with a water-surface scan, or dye depth photometry) in the reference state and after Qw x2: gives tau*, Re, h/D directly. H1/H2 predict tau* ~ 0.3 (laminar) or 0.35-0.4 (turbulent) with b x h x u closing on Qw; a laminar test is q = g S h^3/(3 nu) against Manning-Strickler. Needs the SEAD laser scans (offline today).
2. **Active (transporting) width against wetted width** from the 20-s overhead photos (moving-grain or bed-change differencing). Tests whether the wetted width in the widened phases is mostly inactive shallow water (H1, H6).
3. **Sediment budget by DEM differencing** for each phase: valley-wall erosion plus bed change against Qs,in - Qs,out. Separates real lateral supply from a biased grab (H3).
4. **A long supply-step run** (>= 30 h at Qs,in x2), or a narrower flume with less volume to fill: the only direct test of whether the equilibrium slope follows Qs^(6/7) (H4).
5. **Grain size and a Qw series in the fixed-width flume**: fixes the transport-law exponents in S and q at known width (H6).

## What could not be done

- No depth, active width or DEM-based budget: the SEAD deposit was unreachable (NOTES.md), and no DEM of the 7 runs is on this machine.
- Laminar-channel literature (Malverti et al. 2008; Seizilles, Devauchelle, Métivier, Abramian) is not on this machine and could not be read; no laminar threshold value from it is used. The critical Shields stresses (Soulsby-Whitehouse, Brownlie) are from memory.
- Widths are read from a figure; a wetted width is not a transporting width.
- Every perturbation exponent rests on one unrepeated run.

STATUS: COMPLETE (2026-12-06)
