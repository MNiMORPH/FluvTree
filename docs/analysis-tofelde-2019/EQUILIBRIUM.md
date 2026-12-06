# Tofelde et al. (2019) equilibria against GRLP's equilibrium relation

STATUS: IN PROGRESS (started 2026-12-06)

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
