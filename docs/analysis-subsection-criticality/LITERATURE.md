# Compound-channel criticality: literature

STATUS: COMPLETE (2026-12-07)

Question: is a "compound critical" (supercritical-reading) node, when each subsection is subcritical,
physical or an artifact of the divided-channel method (DCM) and 1-D energy averaging? How do 1-D models
treat it, and what would a principled two-subsection formulation look like?

Conventions: READ = opened and read at the cited place; ABSTRACT ONLY; NOT READ. Interpretation is marked
"Interpretation:".

## Findings

### F1. HEC-RAS 5.0: multiple energy minima are known; the code keeps the DCM alpha and picks one
READ. USACE HEC (2016) *HEC-RAS River Analysis System Hydraulic Reference Manual, Version 5.0*, CPD-69,
Ch. 2, pp. 2-8 to 2-15 (local `~/models/HEC-RAS/docs/HEC-RAS_5.0_Reference_Manual.txt`, lines 1180-1560).
Source says:
- alpha is the discharge-weighted velocity head, alpha V^2/2g = (Q1 V1^2/2g + Q2 V2^2/2g)/(Q1+Q2)
  (Eqs. 2-7, 2-8), with subsection Q split by conveyance (same as FluvTree's form).
- Critical WS = minimum of H = WS + alpha V^2/2g (Eq. 2-19).
- "In certain situations it is possible to have more than one minimum on the total energy curve.
  Multiple minimums are often associated with cross sections that have breaks in the total energy curve.
  These breaks can occur due to very wide and flat overbanks, as well as cross sections with levees and
  ineffective flow areas." The secant method finds up to three local minima; "If more than one local
  minimum is found, the program sets critical depth equal to the one with the minimum energy", skipping a
  minimum at a levee or ineffective-area break.
- Subcritical regime check: Froude number "for both the main channel only and the entire cross section.
  If either of these two Froude numbers are greater than 0.94" the program computes critical depth by
  minimum specific energy; 0.94 is used "because the calculation of Froude number in irregular channels
  is not accurate."
- If the balanced WS is "on the wrong side of critical depth, critical depth is assumed for the cross
  section and a warning message ... is displayed", and these "in many cases ... result from reach
  lengths being too long or from misrepresentation of the effective flow areas of cross sections."
Interpretation: HEC-RAS treats the minimum of the DCM specific energy as THE critical condition, and
recognizes wide flat overbanks as a source of extra minima, but gives no statement whether those
minima are physical. It does not offer a per-subsection criterion. A subcritical node whose DCM energy
minimum sits above the computed WS will be reset to "critical", which is the symptom FluvTree sees.

### F2. FHWA-RD-99-156 (Sturm group review): the compound-Froude lineage, as summarized
READ (secondary). FHWA (2004 web edition) *Enhanced Abutment Scour Studies for Compound Channels*,
FHWA-RD-99-156, Ch. 2 literature review,
https://www.fhwa.dot.gov/publications/research/infrastructure/hydraulics/99156/2.cfm (text copy in
session scratchpad `dl/ias/fhwa.txt`). Source says: "the existence of multiple critical depths can lead
to difficulties in both computing and interpreting water-surface profiles. Blalock and Sturm (36) and
Chaudhry and Bhallamudi (37) have suggested the use of a compound-channel Froude number ... Blalock and
Sturm (36) used the energy equation, while Chaudhry and Bhallamudi (37) employed the momentum equation
... Blalock and Sturm (38) showed from their experimental results that the energy and momentum
approaches resulted in the same values for critical depth. Yuen and Knight (39) have confirmed from
their experimental results that the compound-channel Froude number suggested by Blalock and Sturm (36)
gives values for critical depth that are reasonably close to the measured values. Sturm and Sadiq (40)
... compound channels having two values for critical depth: one in overbank flow and one in main-channel
flow alone."
Blalock and Sturm (1981) bibliographic (ASCE landing page, via search snippet only; page returned 403):
J. Hydraul. Div. 107(6), 699-717, doi:10.1061/JYCEAJ.0005680; abstract per search snippet: a
compound-channel Froude number for overbank flow and a laboratory study of cases with two points of
minimum specific energy, concluding the UPPER point can be treated as the limit of subcritical flow.
ABSTRACT ONLY (and that only via search snippet). Closure: J. Hydraul. Eng. 109(3), 483-487 (1983). NOT READ.

### F3. Ackers (1991) HR Wallingford SR281: the energy and momentum compound Froude numbers, Knight and Yuen's flume data, and "use separate Froude numbers"
READ. Ackers, P. (1991) *Hydraulic Design of Straight Compound Channels*, Vol. 1, HR Wallingford Report
SR 281, Sec. 7.3 (pp. 6-8) and Sec. 7.6.4 (p. 19), Fig. 7.6.
https://eprints.hrwallingford.com/283/1/SR281.pdf (PDF pages 214-216, 233; scratchpad `dl/hrw/`).
Source says:
- Eq. 7.5 (energy basis), as printed: Fr = sqrt[ (alpha W/A - d alpha/dd) Q^2/(2 g A^2) ];
  Eq. 7.6 (momentum basis): the same with beta for alpha. W = water-surface width, A = area,
  d = depth, alpha, beta = energy and momentum coefficients. "which revert of course to the conventional
  definition for alpha = beta = 1. The appearance of the water surface width, W, in the above functions
  indicates that in a channel with horizontal berms, there will be a discontinuity in the calculated
  Froude number/stage function ... and there could be duality in the critical condition."
  (My check, interpretation: d/dd[alpha Q^2/(2gA^2)] = -alpha Q^2 W/(g A^3) + (d alpha/dd) Q^2/(2gA^2),
  so the energy-basis Fr^2 consistent with dE/dd = 1 - Fr^2 is alpha Q^2 W/(gA^3) - (d alpha/dd) Q^2/(2gA^2);
  the printed form appears to drop a factor 2 on the first term. This is the Blalock-Sturm form.)
- Knight and Yuen (1990) flume: b = h = 75 mm, B = 225 mm, side slopes 1:1, 0.05 < H* < 0.5, depths
  and velocities at many verticals. "the water level is the same at each point across the section";
  Fig. 7.6 (local Fr = U/sqrt(gy) across the section when the overall flow is critical, Fr(av)
  0.90-1.02): "there can be local zones of super-critical velocity on the berms near the channel bank
  line, induced by the increase of discharge intensity due to lateral shear, although on the berms away
  from the bank line the flow is sub-critical, as it is within the central deep section." (Fig. 7.6:
  local Fr over the main channel ~0.9-1.0, peaks 1.2-1.6 near the bank line and at the outer berm edge.)
- Petryk and Grant (1978): field observations of surface disturbances in the main channels of flooded
  rivers "when overall the flow might be expected to be sub-critical", i.e. a main channel can be locally
  supercritical while the whole-section value is subcritical (the opposite of FluvTree's case).
- Sec. 7.3.5 conclusion: "the simple 'text book' definition of Froude number no longer applies to
  compound channels, and that with a knowledge of the separate flows ... approximate values for the main
  channel and for the flood plain zones could be calculated. They will not be the same as the overall
  section value but are probably more relevant for engineering purposes."
- Sec. 7.6.4: "the Froude Numbers in the main channel and on the berms will be different, and also
  different from a whole cross-section value. These differences are real ... it is therefore
  conceivable that the flood plain component could be computationally stable whilst the main channel
  component would be unstable - and that the stability status could not be obtained from the
  whole-channel parameters."
Interpretation: the authoritative UK design manual (Ackers) sides with Andy: per-zone Froude numbers are
the physically relevant ones; the whole-section energy Froude number has a built-in discontinuity at
the berm (W term). The flume evidence of near-critical compound flow comes from steep flumes with the
whole section near Fr = 1 and narrow berms (B/b ~ 3), not from a case where every zone is subcritical
and the compound number says supercritical.

### F4. Sturm and Sadiq (1996): in the multiple-critical-depth range, channel and floodplain draw down separately
ABSTRACT ONLY (via search-engine summary of the ASCE listing; the ASCE page itself returned 403).
Sturm, T. W., and Sadiq, A. (1996) Water surface profiles in compound channel with multiple critical
depths, J. Hydraul. Eng. 122(12), 703-709, doi:10.1061/(ASCE)0733-9429(1996)122:12(703).
Abstract (as relayed): measured laboratory profiles in a compound channel with rough floodplains and
multiple critical depths compared with 1-D gradually-varied-flow computations; outside the discharge
range of multiple critical depths agreement is good; inside it, "the profile near a free overfall cannot
be computed as a one-dimensional flow because it separates into distinctly different drawdown profiles
in the main channel and floodplain." A method is proposed to identify the discharge range of multiple
critical depths.
Interpretation: the one experimental test of the compound (single-section) criticality under
drawdown found that where the compound number predicts the odd behavior, the real flow does NOT behave
as one section; channel and floodplain respond separately. That is direct experimental support for
treating the two zones as separate flows with their own criticality, i.e. the compound minimum is a
property of the 1-D lumping. Needs the full text to confirm.

### F5. Lee, Lambert and Simpson (2002): no sharp compound transition; subsection Froude numbers bracket it
ABSTRACT ONLY (via search-engine summary of structurae.net / Adelaide repository listings; not opened).
Lee, P. J., Lambert, M. F., and Simpson, A. R. (2002) Critical depth prediction in straight compound
channels, Proc. ICE Water and Maritime Engineering 154, 317-332. Abstract (as relayed): flow in
compound channels "does not undergo a sharp critical flow transition as occurs in prismatic channels";
methods including momentum interaction between channel and floodplain give subsection Froude numbers
that locate the key points of the critical transition zone.

### F6. MASCARET (EDF/CEREMA, openTELEMAC): two momentum equations summed into one with beta; Debord split; steady kernel in momentum form
READ. openTELEMAC consortium, *MASCARET Theory Guide* (LaTeX sources, main branch, read 2026-12-07),
`documentation/mascaret/theory_guide/latex/2_1_Engines_FD_Principles.tex` (Sec. "Modelling a reach with
high flow: compound channel", "Debord Modelling", "Progressive Overflow") and `2_2_Engines_FD_Resolution.tex`
(steady kernel, "Dealing with the transcritical flows"),
https://gitlab.pam-retd.fr/otm/telemac-mascaret/-/tree/main/documentation/mascaret/theory_guide/latex
(copies in scratchpad `dl/masc/`).
Source says:
- Starts from TWO systems, minor bed m and major bed M, each with its own continuity and momentum:
  dQ_m/dt + d(Q_m^2/S_m)/dx = -g S_m dZ/dx - g S_m J_m + gamma_mM, and the same for M with
  gamma_Mm = -gamma_mM; "we preserve the fundamental hypothesis: a free surface Z identical in both".
  S = area, J = friction slope, gamma = interaction (momentum exchange) term.
- These are then ADDED, giving one momentum equation in Q with beta = (S/Q^2)(Q_m^2/S_m + Q_M^2/S_M) and
  S J = S_m J_m + S_M J_M. The extra unknown (the split) is closed algebraically, not by a second
  differential equation: "it is necessary to write an additional differential equation or, more simply,
  to write an additional relationship linking the two unknowns." Equal energy slopes (Q_m/D_m = Q_M/D_M,
  D = conveyance) is the DCM; the Debord closure instead sets D_mg = A D_m, D_Mg = D_M sqrt(1 + (S_m/S_M)
  (1 - A^2)), with A = (1-A_0)/2 cos(pi r/0.3) + (1+A_0)/2 for r = R_M/R_m in [0, 0.3] and
  A = A_0 = 0.9 (K_m/K_M)^(-1/6) for r > 0.3 (K = Strickler); "A = 1 when R_M = 0 (no overflow)",
  i.e. the Debord closure is constructed to be continuous at the onset of overbank flow.
- Onset: parts of the major bed below bank level are made progressively effective with
  alpha_k = (S_k - S_k^0)/S_k, S_k^eff = [1 - (1-alpha_k)^2] S_k, B_k^eff = [1-(1-alpha_k)^2] B_k, "to
  avoid a discontinuity of the discharge when the high flow channel starts to be flooded"; "The
  activation law ensures the continuity of the conveyance; it is not derived from a momentum balance".
  When a second bank level is reached "its wetted perimeter appears at once, while its section is still
  almost nil": R_M drops, A rises, and the major-bed share "decreases, or stops increasing, over a small
  range of water levels."
- Steady subcritical kernel: d(beta Q V)/dx + g S (dZ/dx + J + J_s) = 0 discretized with a DXBETA term
  (1/2g)(beta_2 - beta_1)(V_1^2+V_2^2)/2; it is a momentum-form backwater, solved for Z_1 by a secant
  iteration seeking "the subcritical solution" among "a priori several solutions"; supercritical zones
  are swept downstream with a dichotomy from the critical level; jump location by the impulse function.
- Unsteady subcritical kernel (REZO, since v7.1.4): convection term multiplied by
  alpha = max(0, 1 - Fr^2) (after Guinot 2010) so the code never meets a critical condition; "the fast
  phenomena are not represented. They are replaced by the calculation of a dummy water level that has
  no physical reality."
Interpretation: MASCARET derives the principled two-subsection system (two momentum equations, one
water surface, an exchange term) and then collapses it to a lumped equation with beta and an algebraic
split; its criticality follows from the lumped section. It uses the momentum (beta) form, not the energy
(alpha) form, in both steady and unsteady kernels. The guide does not discuss compound critical depth
as such (searched "critical", "Froude", "debord").

### F7. Bousmar (2002) PhD thesis: the compound critical depths are linked to FLOODPLAIN supercritical flow in flumes; the Blalock-Sturm estimate fails above bank level; EDM equations
READ. Bousmar, D. (2002) *Flow modelling in compound channels: Momentum transfer between main channel and
prismatic or non-prismatic floodplains*, PhD thesis, Universite catholique de Louvain (supervisor Y. Zech;
jury incl. D. Knight). Open repository PDF:
https://research.dial.uclouvain.be/bitstreams/5049c927-be11-4a15-8dc3-7daf430baaba/download
(scratchpad `dl/bousmar/thesis.pdf`, 326 pp.). Sections read: Ch. 4 (EDM, pp. 47-55, 73-75), Ch. 15
(flow near critical depth, pp. 249-257).
Source says (Ch. 15.2, the state of the art as Bousmar reads it):
- "Blalock and Sturm (1981) first observed experimentally two minima in the specific-energy curve ...
  they calculated the specific-energy values, using for the kinetic energy value alpha U^2/2g a Coriolis
  coefficient alpha estimation based on the DCM discharge distribution." For rising depth, "the first
  critical depth is below the bank level and corresponds to the transition from super- to subcritical flow
  in the main channel. At the beginning of overbanking, supercritical flow appears in floodplains while flow
  remains subcritical in the main channel. The second critical level is then above the bank level and
  corresponds to the depth where flow changes from super- to subcritical in the floodplains. Strong
  two-dimensional aspects are observed in the flow between those two depths (Blalock and Sturm, 1983)."
- "Yuen and Knight measured a relative inaccuracy of Blalock and Sturm's critical-depth estimation, as
  the latter neglects the momentum transfer between subsections. Sturm and Sadiq (1996) observed, at
  critical depths, lower water levels in the main channel than in the floodplains, invalidating locally
  the one-dimensional flow modelling."
Own experiments (Ch. 15.3-15.6; UCL flume, symmetric 400-mm floodplains, S0 = 0.85e-3, free overfall):
- Q = 10 l/s: Blalock-Sturm analysis gives a unique critical depth in the main channel, 39.9 mm,
  confirmed by measured 30.2 mm at the outlet and 41.5 mm 0.20 m upstream.
- Q = 13.5 l/s: measured main-channel levels 51.6 and 37.5 mm while the floodplain stands at 56.0 mm at
  the same sections (transverse water-surface slope, strong lateral inflow from floodplain to channel);
  "The critical depth is computed as unique at 57.4 mm, and seems thus overestimated ... this could be
  explained by a wrong estimation of the specific energy, the computation of which neglects the momentum
  transfer influence." At 13 l/s "a double critical depth appears, at 47.4 and 56.3 mm."
- Conclusion (15.6): "specific-energy curve analysis, performed according to Blalock and Sturm (1981)
  fails in estimating accurately the critical depth above floodplains level, probably because the
  momentum transfer between subsections is not taken into account"; "none of the tested methods succeed
  in modelling the profile in areas adjacent to critical depth, probably due to the observed
  two-dimensional characteristics." Velocity mapping of subsection Froude numbers is named as the needed
  experiment (not done).
EDM equations (Ch. 4, Eqs. 4.2-4.18), subsection i, steady:
- Mass: dQ_i/dx = q_in - q_out (4.2). Momentum (4.6, steady): S_e = -d/dx(z + U_i^2/2g)
  = S_f,i + [q_in,r (U_i - u_L,r) + q_in,l (U_i - u_L,l)]/(g A_i) = S_f,i (1 + chi_i) (4.7-4.9). Note the
  subsection's OWN velocity head U_i^2/2g, and only INFLOW carries momentum (outflow leaves at U_i).
  u_L = velocity of the inflowing water.
- "the total energy slope S_e is the same in all subsections, as we suppose a one-dimensional modelling.
  This assumption means that the river adjusts its energy budget in such a way that no more difference
  in head subsists between adjacent subsections."
- Turbulent exchange q_t = psi_t |U_c - U_f| (H - h_f) (4.10), psi_t = 0.16; geometric exchange
  q_g = psi_g kappa dK_f/dx S_ff^(1/2) (4.11-4.12), psi_g = 0.5, kappa selects the direction.
- Closure: Q_i = K_i [S_e/(1+chi_i)]^(1/2) (4.13), Q = sum K_i (1+chi_i)^(-1/2) S_e^(1/2) (4.15), and a
  global additional loss chi = [sum K_i / sum K_i (1+chi_i)^(-1/2)]^2 - 1 (4.18) added to the DCM friction
  slope for standard-step use (Sec. 4.9.2).
Interpretation: (1) Bousmar's reading of Blalock and Sturm is that the upper compound critical depth in
their flume marks a real regime change ON THE FLOODPLAIN (thin, fast overbank flow, supercritical at
the start of overbanking), i.e. it is physical where a subsection actually is supercritical. That is not
FluvTree's case: FluvTree's floodplain Froude number is 0.22 and the channel's 0.44. (2) Even in the
flume, the DCM-based energy minimum mislocates critical depth above bank level, and the 1-D section
assumption fails there (water levels differ across the section). (3) The EDM, as practiced, is still a
single-section standard step: it corrects the friction slope, not the energy head or criticality.
Its subsection momentum equation (4.7), however, is exactly the per-subsection form a two-equation
model would use, with each subsection's own U_i^2/2g.

### F8. Independent Subsections Method (ISM; Proust et al. 2009), as written out by Dordevic (2025): per-subsection momentum, per-subsection Froude number
READ (secondary, course text that reproduces the ISM equations). Dordevic, D. (2025, PDF dated 3 Jan 2025)
"Hydraulic Modelling", course chapter, pp. 69-99, REAL repository of the Hungarian Academy of Sciences,
https://real.mtak.hu/248487/1/1052_69-99.pdf (scratchpad `dl/proust/mtak.pdf`; equations read from
rendered pages 91-94). Primary source NOT READ: Proust, S., Bousmar, D., Riviere, N., Paquier, A., and
Zech, Y. (2009) Nonuniform flow in compound channel: A 1-D method for assessing water level and
discharge distribution, Water Resour. Res. 45(12), W12411, doi:10.1029/2009WR008202 (HAL hal-00842409
and Wiley blocked by bot protection / 403).
Source says:
- "In contrast to EDM, where a single water level value for the cross-section is calculated, the water
  surface profile in the ISM is estimated within each subsection."
- Subsection momentum (37): S_f,i = S_0 - dh_i/dx +/- tau_ij h_if/(rho g A_i) - (1/(g A_i)) d(A_i U_i^2)/dx
  + (U_in q_in - U_out q_out)/(g A_i); h_i = subsection depth, h_if = depth at the interface, tau_ij =
  apparent interface shear, U_in, U_out = streamwise velocities of the water entering and leaving.
- Subsection mass (38): d(A_i U_i)/dx = q_in - q_out; for floodplain l: dQ_l/dx = -q_lm (39), channel:
  dQ_m/dx = q_lm + q_rm (41); total dQ/dx = 0 (42).
- Floodplain momentum, rectangular subsections (43):
  (1 - U_l^2/(g h_l)) dh_l/dx = S_0 - S_fl + (U_l^2/(g B_l)) dB_l/dx + tau_lm h_l/(rho g A_l)
  + q_lm (2 U_l - U_if,l)/(g A_l); main channel (45) the same with minus signs on the shear and exchange
  terms. Interface shear |tau_lm| = rho psi_t (U_mc - U_l)^2 (46). Interface velocity U_if = U_i of the
  donor subsection in prismatic channels (47); switched by sign of dB_i/dx otherwise (48-49).
- Energy form (51): S_e,i = -dE_i/dx with E_i = Z_i + U_i^2/(2g), "the subsection total head".
- (52): "(1 - Fr_i) dh_i/dx = S_0 - S_e,i" with Fr_i (as printed; the bracket defines it as U_i^2/(g h_i),
  i.e. Fr_i^2) "the analogy with equations for the simple-channel non-uniform flow becomes more obvious."
- "The system of three mass conservation and three momentum conservation equations together with the four
  closure equations is solved iteratively using finite differences."
- Chapter also: in the ISM "the system of equations is kept together ... and solved iteratively" whereas
  the EDM collapses everything to one nonlinear equation per section.
Interpretation: the ISM is the published model closest to what Andy proposes: each subsection carries
its own discharge, its own momentum equation, its own velocity head U_i^2/2g and therefore its own
singular point at Fr_i = 1. There is no compound Froude number in it. The redistribution dQ_c/dh that
makes the DCM energy derivative negative is replaced by a lateral discharge q that is an UNKNOWN solved
from the subsection momentum balances, so redistribution is not imposed instantaneously at a section;
it is driven by the difference between the subsection momentum balances along x. Whether Proust et al.
impose a single water level Z across subsections (the usual 1-D assumption; then the six equations
close the six unknowns Z, Q_l, Q_m, Q_r, q_lm, q_rm) or allow h_i to differ is not stated explicitly in
the pages read; the count (3 mass + 3 momentum + 4 closures) is consistent with one common level and two
lateral discharges. Needs the 2009 paper to confirm.

### F9. Dey and Lambert (2006); Chaudhry and Bhallamudi (1988): per-zone Froude numbers; momentum-based compound number
ABSTRACT ONLY.
- Dey, S., and Lambert, M. F. (2006) Discharge prediction in compound channels by end depth method,
  J. Hydraul. Res. 44(6). IAHR library abstract (via fetch summary, http://www.iahr.org/library/infor?pid=5212):
  free-overfall experiments; free surface not level across the channel near the end section, sagging
  over the main channel; Froude number should be computed for each zone (main channel, two floodplains)
  since the critical depths differ; Boussinesq momentum per zone.
- Chaudhry, M. H., and Bhallamudi, S. M. (1988) Computation of critical depth in symmetrical compound
  channels, J. Hydraul. Res. 26(4), 377-396, doi:10.1080/00221688809499199. Abstract (via search summary):
  compound-channel Froude number from the 1-D unsteady momentum and continuity equations; procedure to
  find how many critical depths exist and compute each; a design procedure so that only one critical
  depth exists, "reducing the range of flow depth over which flow may be highly unstable."

### F10. My check: the momentum (beta) form of the DCM compound criterion also goes negative, about half as much
COMPUTED this session (scratch scripts, not in the repo:
`/tmp/claude-1000/-home-awickert-models-FluvTree/3a19f76b-4432-4709-9390-40d67e5302d9/scratchpad/mom_check.py`
and `mom_sweep.py`, built on the solver's own `_flow` as in `bank_top_energy.py` and `sweep_forms.py`).
Momentum criterion 1 - Fr_M^2 = 1 + (1/(g A)) d/dh [sum_i Q_i^2/A_i] with the DCM split (= beta Q^2/A),
least value over y from 1e-5 to 2H above the banks, plain DCM (pasted):
```
   B/b  Fr_bf |    alpha     beta
   5.0    0.9 |   -0.438   -0.401
  33.3    0.3 |    0.503    0.617
  33.3    0.6 |   -0.990   -0.533
  33.3    0.9 |   -3.477   -2.448
 100.0    0.6 |   -2.868   -1.460
 300.0    0.3 |   -0.874    0.046
 300.0    0.9 |  -15.868   -7.590
```
At the Beaver node (B/b 33, bank_top_energy set-up), y = 0.01 m: alpha form -0.121, beta form 0.162,
frozen energy 0.837, frozen momentum 1 - sum_i (A_i/A) Fr_i^2 = 0.882.
Interpretation: switching from an energy to a momentum lumped equation (as MASCARET does) halves the
spurious supercritical reading but does not remove it, because the cause (the instantaneous DCM
redistribution dQ_i/dh inside the derivative) is common to both. Only holding the subsection discharges
(i.e. making them separate unknowns) removes it.

### F11. HEC-RAS unsteady (Fread 1976, Smith 1978, Barkau 1982): two momentum equations, one water surface, split still by conveyance; oscillations at the onset
READ. HEC-RAS 5.0 Hydraulic Reference Manual, Ch. 2 "Application of the 1D Unsteady Flow Equations within
HEC-RAS", pp. 2-28 to 2-34 and "Flow Distribution Factor", p. 2-41 (local txt lines 2172-2470, 2836-2852).
Source says:
- "Fread (1976) and Smith (1978) approached this problem by dividing the system into two separate
  channels and writing continuity and momentum equations for each channel. To simplify the problem they
  assumed a horizontal water surface at each cross section normal to the direction of flow; such that the
  exchange of momentum between the channel and the floodplain was negligible and that the discharge was
  distributed according to conveyance": Q_c = phi Q, phi = K_c/(K_c + K_f) (2-68).
- Combined equations (2-69, 2-70) with separate flow lengths x_c, x_f, "solved numerically using the
  Newton-Raphson iteration technique. The model was successful ... Numerical oscillations, however, can
  occur when the flow at one node, bounding a finite difference cell, is within banks and the flow at the
  other node is not."
- Current HEC-RAS: channel and floodplain continuity (2-78, 2-79) with exchange q_c, q_f and momentum
  (2-84, 2-85) dQ_c/dt + d(V_c Q_c)/dx_c + g A_c (dz/dx_c + S_fc) = M_f (and the same for f), "the water
  surface elevation is the same for the channel and the floodplain at a given cross section";
  dx_c M_c = -dx_f M_f. "Equation 2-104 [phi = K_c/(K_c+K_f)] is used in the HEC-RAS model."
Interpretation: the US industry unsteady engine writes the two-subsection momentum system but closes the
split with the DCM conveyance ratio, so it inherits the same lumped behavior. The manual's own note that
oscillations occur where one node is in-bank and the next is overbank is the onset problem FluvTree meets.

### F12. Flood Modeller (Jacobs) River Section: panel conveyance; Froude-based simplification of the momentum equation
READ (web help page). Flood Modeller help, "River Section" overview,
https://help.floodmodeller.com/docs/river-section-overview (via fetch summary). Source says: conveyance from
user-defined vertical panels summed; "it is more accurate to subdivide the channel into a number of vertical
panels"; Saint-Venant continuity and momentum; "Supercritical flow can be accommodated in localised regions
by simplifying the momentum equation", with Froude lower and upper limits (recommended 0.75 and 0.9), a
weighted average between them. The page does not say how the Froude number of a compound section is
computed, nor give alpha/beta formulas. Defra/EA river-modeling standard (search summary only, NOT READ):
missing panel markers let wetted perimeter grow without area, reducing conveyance, "unrealistic or
mathematically unstable model results."

### F13. My derivation and check: a two-subsection system with a shared water surface, and where ITS critical point sits
COMPUTED this session (my derivation, not from a source; scratch script
`/tmp/claude-1000/-home-awickert-models-FluvTree/3a19f76b-4432-4709-9390-40d67e5302d9/scratchpad/two_eq_det.py`,
Beaver node set-up of `bank_top_energy.py`, solver's own `_flow` and conveyance split for the state).
Steady, prismatic, unknowns Z and Q_c per node, Q_f = Q - Q_c, subsection momentum in Bousmar's form
(F7, Eq. 4.6) with each subsection's own velocity head:
  channel:    (1 - Fr_c^2) dZ/dx + (U_c/(g A_c)) dQ_c/dx = -S_fc
  floodplain: (1 - Fr_f^2) dZ/dx + (c_f/(g A_f)) dQ_f/dx = -S_ff,   dQ_f/dx = -dQ_c/dx
with Fr_i^2 = U_i^2 T_i/(g A_i), and c_f set by what momentum the transferred water carries:
(a) c_f = U_f, transferred water arrives at the floodplain velocity (its excess momentum is lost at the
interface; each subsection obeys its own Bernoulli equation); (b) c_f = 2 U_f - U_c, channel water spills
onto the floodplain carrying U_c (Bousmar's inflow term; Proust et al.'s donor interface velocity, F8 Eq. 47).
The system is singular (a critical point) where det[[1-Fr_c^2, U_c/(gA_c)], [1-Fr_f^2, -c_f/(gA_f)]] = 0.
Pasted (det scaled by g A_c/U_c):
```
   y [m]    Fr_c    Fr_f   Uc/Uf |    det (a)    det (b)
  0.0005   0.451   0.147   90.08 |     -1.212     19.607
  0.0020   0.447   0.183   35.83 |     -1.115      4.043
  0.0050   0.436   0.208   19.54 |     -1.068      0.985
  0.0100   0.412   0.220   12.41 |     -1.042     -0.011
  0.0200   0.357   0.213    7.93 |     -1.031     -0.504
  0.1000   0.109   0.083    3.03 |     -1.046     -0.938
```
Bare result: with (a) the determinant stays near -1 at every stage; it can vanish only if a subsection's
own Fr_i exceeds 1 (both terms are negative while Fr_c, Fr_f < 1). With (b) it changes sign between
y = 0.005 and 0.01 m, a critical point while both subsections are subcritical, at the same depth where
the DCM alpha form is most negative (-0.121 at 0.01 m).
Interpretation (hypothesis, to be tested): separating the subsections removes the DCM's instantaneous
redistribution, and with closure (a) criticality is exactly per subsection, as Andy wants. But whether a
compound critical point survives then depends on the INTERFACE closure, not on the DCM: if fast channel
water spilling onto a shallow, slow floodplain keeps its momentum (b), the coupled system has its own
singular point near the onset. That matches the flume observations of local supercritical zones on the
berm near the bank line (Knight and Yuen, F3) and of strong 2-D behavior between the two critical depths
(Blalock and Sturm 1983, via F7), so (b) may be describing something real that a 1-D two-zone model
cannot resolve. In uniform flow dQ_f/dx = 0 and the issue is dormant; it bites in backwater.

## Synthesis

**1. Physical or artifact?** The literature has two different things under one name.
- A real phenomenon: in steep flumes (Blalock and Sturm 1981; Knight and Yuen 1990; Sturm and Sadiq 1996;
  Bousmar 2002), near-critical compound flow exists, with local supercritical zones on the berms near the
  bank line and, at the start of overbanking, supercritical flow on the floodplains while the main channel
  is subcritical (Bousmar's reading of Blalock and Sturm, F7). There the upper "compound critical depth"
  marks a floodplain that is itself supercritical, and the water surface stops being level across the
  section (Sturm and Sadiq; Bousmar 13.5 l/s: channel 37.5-51.6 mm against floodplain 56.0 mm).
- An estimate that fails: every experimental check found the DCM-alpha (Blalock-Sturm) critical depth
  inaccurate above bank level because it omits momentum transfer (Yuen and Knight via Bousmar; Bousmar's
  own 13.5 l/s case, 57.4 mm computed); Lee et al. (2002) find no sharp compound transition at all.
- FluvTree's case (Fr_c 0.44, Fr_f 0.22, both subcritical, compound form supercritical) has no
  experimental counterpart in anything I read. No source reports a flume or field case in which every
  zone was subcritical and the flow behaved as critical. Interpretation: in that regime it is an artifact
  of lumping plus the DCM's instantaneous dQ_c/dh, as Andy says. Ackers (1991, F3), Dey and Lambert
  (2006, F9), and Lee et al. (2002, F5) all recommend per-zone Froude numbers; HEC-RAS (F1) also checks the
  main channel alone. No source said in so many words "the compound critical depth is an artifact".
- Caveat from F13: once the zones are separate, a momentum-conserving exchange can produce its own
  critical point near the onset, so "per-zone Froude numbers" is exact only for the closure without
  exchange momentum.

**2. How 1-D models treat it.**
- HEC-RAS steady: lumped DCM alpha energy; minimum specific energy with up to three local minima; resets
  to critical with a warning; Fr check 0.94 on channel and whole section (F1).
- HEC-RAS unsteady (Fread, Smith, Barkau): two momentum equations, one water surface, split algebraically
  by conveyance; oscillations at in-bank/overbank cell pairs (F11).
- MASCARET: two subsection momentum equations summed into one with beta; split by DCM or Debord
  (continuous at onset, A = 1 at R_M = 0); progressive activation of overbank areas; steady kernel in
  momentum form; REZO damps convection by max(0, 1 - Fr^2) (F6).
- Flood Modeller: panel conveyance, Saint-Venant, Froude-weighted simplification between 0.75 and 0.9 (F12).
- EDM (Bousmar and Zech): per-subsection momentum, but collapsed to a corrected friction slope in a
  single-section standard step (F7). ISM (Proust et al. 2009): three subsection momentum equations, own
  Froude numbers, solved together (F8). Only the ISM is a true two-equation model.
- Momentum-based compound Froude (Chaudhry and Bhallamudi 1988): ABSTRACT ONLY; my check (F10) shows the
  beta form still goes negative (-2.45 at B/b 33, Fr 0.9; alpha form -3.48).
- SOBEK, MIKE 11, Telemac 1-D beyond Mascaret: NOT READ on this point.

**3. Recommended formulation for FluvTree (interpretation; proposals for Andy).**
Per node, unknowns Z and Q_c (or the split fraction phi = Q_c/Q); per reach two equations sharing Z:
  channel:    Z_u - Z_d + [U_c^2/2g]_u - [U_c^2/2g]_d = dx (S_fc-bar + S_x,c)
  floodplain: Z_u - Z_d + [U_f^2/2g]_u - [U_f^2/2g]_d = dx (S_ff-bar + S_x,f)
with S_f,i = Q_i^2/K_i^2 per subsection (each with its own conveyance and no common-slope assumption),
and an exchange loss S_x as a dissipative head loss (closure (a) of F13, e.g. EDM turbulent term
psi_t |U_c - U_f| (H - h_f)(U_c - U_f)/(g A_i), F7 Eq. 4.10) rather than a momentum-conserving spill
term. Then the node criticality is per subsection, the Jacobian block is the 2x2 of F13 (a), and it stays
nonsingular while Fr_c, Fr_f < 1. Boundary conditions: Z downstream as now, plus one split condition (the
DCM split, i.e. equal friction slopes, at the downstream boundary is the natural choice; the ISM
literature claims insensitivity to it, ABSTRACT ONLY).
Onset (h_f -> 0): multiply the floodplain equation by A_f (momentum form) so that it degenerates to
Q_f -> 0 instead of 0/0; or blend the floodplain equation into "phi = DCM split" over a small depth, the
way MASCARET ramps S^eff = [1-(1-alpha)^2] S and Debord ramps A to 1. Published models read handle the
onset only by continuity of conveyance (MASCARET) or report oscillations (HEC-RAS); none read solves a
floodplain momentum equation down to zero depth. Choosing (a) versus (b), psi_t, and the onset ramp
depth are parameters for Andy to decide.

## What I could not read
Blalock and Sturm (1981, 1983), Petryk and Grant (1978), Chaudhry and Bhallamudi (1988), Yuen and Knight
(1990), Sturm and Sadiq (1996), Lee et al. (2002), Dey and Lambert (2006), Kordi/Amini/Zarrati (not even
located), Schoellhamer (not located), Zhang et al. (not located), Proust et al. (2009, WRR), Bousmar and
Zech (1999, JHE), Yang et al., Shiono and Knight SKM papers, Ervine papers: paywalled (ASCE, T&F,
Springer, Wiley return 403 or login) or HAL bot-blocked. The reference library ~/Dropbox/references holds
none of them (searched by author). SOBEK-RE, MIKE 11, Telemac-1D manuals on compound criticality: NOT READ.

## Sources checked
- NOT FOUND in ~/Dropbox/references: Blalock, Sturm, Petryk, Chaudhry, Bhallamudi, Yuen, Knight, Akan,
  Kordi, Zarrati, Schoellhamer, Bousmar, Zech, Proust, Ervine, Shiono, Ackers (grep of 4559 filenames).
- READ: earlier notes docs/analysis-channel-filling-literature/MODELS.md (no compound-criticality content).
- DEAD END: Helmio (2002) J. Hydrol. (Aalto PDF opened; no criticality content).
- DEAD END: HAL hal.science / hal.inrae.fr document downloads for hal-00842409, hal-02609740, hal-04622781
  (Anubis bot check); Springer s10652-024-09988-8 and s12046-014-0299-5 (login redirect, not pursued).
- COMPUTED: scratch scripts mom_check.py, mom_sweep.py, two_eq_det.py (paths in F10, F13).
- READ: HEC-RAS 5.0 Reference Manual Ch. 2 unsteady channel/floodplain equations.
- READ (summary fetch): Flood Modeller River Section help page.
- ABSTRACT ONLY: Dey and Lambert (2006) via IAHR library; Chaudhry and Bhallamudi (1988) via search summary.
- READ: Dordevic (2025) course chapter, real.mtak.hu PDF, pp. 89-94 (EDM, ISM equations).
- DEAD END: hal.science/hal-00842409/document and hal.archives-ouvertes.fr (Anubis bot check);
  agupubs pdfdirect 10.1029/2009WR008202 (403). HAL API metadata read (confirms WRR 2009 bibliographic data).
- READ: Bousmar (2002) UCLouvain thesis, Ch. 4 and Ch. 15 (open repository PDF).
- READ: MASCARET theory guide LaTeX (openTELEMAC GitLab main): 2_1, 2_2 (compound channel, Debord, steady kernel, transcritical); 3_Engine_FV grep only.
- ABSTRACT ONLY via search: Sturm and Sadiq (1996); Lee, Lambert and Simpson (2002). Full texts paywalled
  (ASCE 403; Springer/IAS paywall, not pursued).
- DEAD END: researchgate.net pages (403) for Kordi et al., Lee et al., Multiple-Critical-Depth side-slope paper.
- READ: Ackers (1991) HR Wallingford SR281 Vol. 1, Sec. 7.3, 7.6, Fig. 7.6.
- READ: HEC-RAS 5.0 Hydraulic Reference Manual, Ch. 2 (local txt).
- DEAD END: ascelibrary.com DOI pages (HTTP 403); core.ac.uk/download/14984724.pdf (403 HTML).
- READ: FHWA-RD-99-156 Ch. 2 (web).
- DEAD END: ias.ac.in Sadhana full texts 39(6) 1523-1545 and 41(1) 97-110 (403).
