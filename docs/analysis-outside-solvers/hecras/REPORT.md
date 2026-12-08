# HEC-RAS 1D flow and sediment solvers: lessons for FluvTree

STATUS: COMPLETE (2026-12-03)

## Sources and conventions

Primary sources, downloaded 2026-12-03 from hec.usace.army.mil to `~/models/HEC-RAS/docs/` (PDF and `pdftotext -layout`
text; sha256 in `sources_checked.md`):

- **HRM** = HEC-RAS Hydraulic Reference Manual, Version 5.0, February 2016, CPD-69 (Brunner).
  https://www.hec.usace.army.mil/software/hec-ras/documentation/HEC-RAS%205.0%20Reference%20Manual.pdf
- **UM** = HEC-RAS User's Manual, Version 5.0, February 2016, CPD-68.
  https://www.hec.usace.army.mil/software/hec-ras/documentation/HEC-RAS%205.0%20Users%20Manual.pdf
- **HEC-6** = HEC-6 Scour and Deposition in Rivers and Reservoirs, User's Manual (CPD-6, 1993).
  https://www.hec.usace.army.mil/publications/ComputerProgramDocumentation/HEC-6_UsersManual_(CPD-6).pdf

Page numbers are the printed page labels (e.g. "p. 2-11"). Marks: **[read]** = read in the source named;
**UNVERIFIED** = from memory, not found in a source this session; **[interpretation]** = my inference.
Version caveat: the 5.0 manuals are from 2016. HEC now publishes the 6.x manuals on Confluence; where the 6.x text
was checked it is said so; otherwise a 6.x change is possible and unchecked.

## A. Steady flow

### A1. Standard step: the iteration, friction-slope averaging, contraction and expansion losses

[read] HRM ch. 2, pp. 2-2 to 2-12. Energy equation between sections 1 (downstream) and 2 (upstream):
`Z2 + Y2 + a2 V2^2/2g = Z1 + Y1 + a1 V1^2/2g + he` (Eq. 2-1), with
`he = L Sf_bar + C | a2 V2^2/2g - a1 V1^2/2g |` (Eq. 2-2), where L is the **discharge-weighted reach length**
`L = (Llob Qlob + Lch Qch + Lrob Qrob)/(Qlob + Qch + Qrob)` (Eq. 2-3), the Q's being arithmetic averages of the two
sections' subsection flows.

Section friction slope `Sf = (Q/K)^2` (Eq. 2-12). Reach friction slope, four choices (pp. 2-9, 2-10):
average conveyance `Sf_bar = ((Q1+Q2)/(K1+K2))^2` (Eq. 2-13, **the default**); average friction slope
`(Sf1+Sf2)/2` (Eq. 2-14); geometric mean `sqrt(Sf1 Sf2)` (Eq. 2-15); harmonic mean `2 Sf1 Sf2/(Sf1+Sf2)`
(Eq. 2-16). HRM ch. 4, p. 4-3 ("Optional Friction Loss Equations"): "Any of the above friction loss equations will
produce satisfactory estimates provided that reach lengths are not too long. The advantage sought in alternative
friction loss formulations is to be able to maximize reach lengths without sacrificing profile accuracy." The
average conveyance form "is viewed as giving the best overall results for a range of profile types"; Reed and
Wolfkill (1976): Eq. 2-14 (arithmetic mean of Sf, **FluvTree's choice**) "is the most suitable for M1 profiles",
Eq. 2-16 for M2; Eq. 2-15 is WSPRO's. A fifth option, "HEC-6 Slope Averaging Method", is listed without equation.
An automatic per-section selection (Table 4-1, p. 4-4): M1, S1 (Sf rising downstream to upstream) -> Eq. 2-14;
M2 -> 2-16; S2 -> 2-14; M3, S3 -> 2-15; the manual warns it "does not select the best equation ... in reaches with
significant lateral expansion".

Iteration (p. 2-11, "Computation Procedure"): assume WS at the upstream section; compute K and velocity head;
compute Sf_bar and he; solve Eq. 2-1 for WS2; repeat "until the values agree to within .01 feet (.003 m), or the
user-defined tolerance". Trial 1: project the previous section's depth; trial 2: `WS_assumed + 0.70 (WS_computed -
WS_assumed)`; trial 3 on: secant (Eq. 2-18). "The change from one trial to the next is constrained to a maximum of 50
percent of the assumed depth from the previous trial." If the secant denominator `Err_Diff < 1.0E-2`, the guess is
the average of assumed and computed WS. Maximum iterations default 20 (p. 2-12).

Contraction/expansion (p. 2-10, Eq. 2-17): `hce = C |a1 V1^2/2g - a2 V2^2/2g|`; contraction assumed when the
downstream velocity head is larger. Typical C (HRM ch. 3, Table 3-2, p. 3-21): none 0.0/0.0; gradual
0.1/0.3; bridge 0.3/0.5; abrupt 0.6/0.8; maximum 1.0. For supercritical flow the coefficients "should be lower ...
Using contraction and expansion coefficients that would be typical for subcritical flow can result in over
estimation of the energy losses and oscillations in the computed water surface profile"; suggested ~0.01/0.03 for
gradual supercritical transitions.

Measured earlier (not by me; `../../analysis-hecras-benchmark/REPORT.md` section 7): with a script-written run file
HEC-RAS 6.6 applied **no** contraction/expansion loss; whether the GUI passes the coefficients by another route is
unknown. Not re-tested here.

### A2. Critical depth and what happens when the energy equation has no subcritical answer

[read] HRM pp. 2-12 to 2-15. Critical depth is computed when (p. 2-13): "(1) The supercritical flow regime has been
specified. (2) The calculation of critical depth has been requested by the user. (3) This is an external boundary
cross section ... (4) The Froude number check for a subcritical profile indicates that critical depth needs to be
determined ... (5) The program could not balance the energy equation within the specified tolerance before reaching
the maximum number of iterations."

Froude check (p. 2-12): for a subcritical profile, Fr of the balanced WS is computed for the main channel alone and
for the whole section; "If either of these two Froude numbers are greater than 0.94, then the program will check the
flow regime by calculating a more accurate estimate of critical depth using the minimum specific energy method ... A
Froude number of 0.94 is used instead of 1.0, because the calculation of Froude number in irregular channels is not
accurate." For a supercritical profile critical depth is computed at every section.

Critical WS = minimum of `H = WS + a V^2/2g` (Eq. 2-19). Two methods (pp. 2-14, 2-15): **parabolic** (default;
three WS at equal spacing, minimum of the parabola through them, converged when depth changes < 0.01 ft and H
changes < 0.01 ft; "only able to locate a single minimum energy"; if it fails, the secant method is tried
automatically) and **secant** (tabulate H(WS) on 30 slices, or 25 to bank-full plus 5 above when the section is
more than 1.5x as tall as the channel; find up to three local minima; refine each by secant, 30 iterations max;
take the lowest-energy minimum, skipping minima at breaks caused by levees or ineffective areas; if the minimum is
at the top of the section, extend vertical walls and double the height, up to five times). Multiple minima arise
from "very wide and flat overbanks" (relevant to FluvTree's flat floodplain, [interpretation]).

What the program does when it cannot balance (p. 2-12), verbatim where it matters: it tracks "the minimum error
water surface". If the iteration limit is hit, it computes critical depth; "If the minimum error water surface has
an associated error less than the predefined tolerance [default 0.3 ft or 0.1 m], and this water surface is on the
correct side of critical depth, then the program will use this water surface as the final answer and set a warning
message that it has done so. If the minimum error water surface has an associated error that is greater than the
predefined tolerance, or it is on the wrong side of critical depth, the program will use critical depth as the
final answer for the cross section and set a warning message that it has done so." Then: "Both the minimum error
water surface and critical depth are only used in this situation to allow the program to continue the solution of
the water surface profile. **Neither of these two answers are considered to be valid solutions**, and therefore
warning messages are issued when either is used." Causes named: "an inadequate number of cross sections (cross
sections spaced too far apart) or bad cross section data. Occasionally, this can occur because the program is
attempting to calculate a subcritical water surface when the flow regime is actually supercritical."

And when a balanced WS lands on the wrong side of critical: "critical depth is assumed for the cross section and a
warning message to that effect is displayed ... The program user should be aware of critical depth assumptions and
determine the reasons for their occurrence, because in many cases they result from reach lengths being too long or
from misrepresentation of the effective flow areas of cross sections." HRM ch. 4, p. 4-4: "When cross sections are
spaced too far apart, the program may end up defaulting to critical depth."

So HEC-RAS's critical-depth default in a subcritical run is (1) a device to keep the profile going, (2) explicitly
not a solution, (3) always flagged, and (4) in a mixed-regime run, the seed from which the supercritical pass
starts (A3).

### A3. Mixed flow regime: specific force, jumps

[read] HRM ch. 4, pp. 4-7, 4-8. Specific force `SF = Q^2 beta/(g Am) + At Ybar` (Eq. 4-3; Am = area in motion, At
= total area including ineffective area, Ybar = depth to centroid), from the momentum equation with friction and
weight dropped over a "very short reach". Procedure: (1) a subcritical profile from the downstream boundary, flagging
every section where it defaulted to critical depth; (2) a supercritical profile from the upstream boundary (if the
supercritical boundary has greater SF than the subcritical answer there it controls; otherwise search downstream
for the first flagged critical-depth section and start the supercritical profile there); (3) march the supercritical
profile downstream; at every section with both answers, "Whichever answer has the greater specific force is
considered to be the correct solution"; at the first section where the subcritical answer has the greater SF, "the
program assumes that a hydraulic jump occurred between that section and the previous cross section"; (4) go to the
next flagged critical-depth location and repeat. A jump is therefore located only to within one reach length; there
is no sub-cell jump position.

### A4. Junctions

[read] HRM ch. 4, pp. 4-9 to 4-18. Junction modeling as described is a steady-flow option. Default: **energy**
method, standard step across the junction from the downstream section to each upstream section separately (Eq.
4-4: `WS4 + a4V4^2/2g = WS3 + a3V3^2/2g + L(4-3) Sf(4-3) + C |...|`), tributary angle ignored ("Because most streams
are highly subcritical flow, the influence of the tributary flow angle is often insignificant"). Alternative:
**momentum** method, `SF3 = SF4 cos(theta1) - Ff(4-3) + Wx(4-3) + SF0 cos(theta2) - Ff(0-3) + Wx(0-3)` (Eq. 4-5),
friction and weight split at the junction centroid (Eqs. 4-6 to 4-9). Six cases (sub/super/mixed, combining/split).
Flow splits: the split of discharge is the user's, found by trial and error comparing downstream energies (p. 4-12).
Supercritical combining: the upstream branch of larger specific force controls (p. 4-13). Mixed combining: if a
supercritical answer at the downstream section has lower SF than the subcritical answer, a jump is assumed at the
junction (p. 4-15). Unsteady flow (HRM p. 2-36, "Lateral Influx of Momentum"): tributary momentum is added; omitting
it lowered the computed Mississippi water surface at the Missouri confluence by "over 0.5 feet" in a large flood.

### A5. Conveyance subdivision and alpha

[read] HRM pp. 2-4 to 2-9. Overbank conveyance is computed per n-value subdivision and summed per bank (default;
Fig. 2-2); the main channel is "normally computed as a single conveyance element" (Eq. 2-5, `K = 1.486 A R^(2/3)/n`
in US units). The HEC-2 alternative computes conveyance between every coordinate point. On 97 data sets / 2,048
sections, the two methods differed by <=0.1 ft at 47.5 % of sections, <=1.0 ft at 99.4 %, maximum 2.75 ft; "The
results ... do not show which method is more accurate, they only show differences." Main-channel composite n by
Horton/Einstein (Eq. 2-6) when side slopes are steeper than 5H:1V. Alpha is the discharge-weighted velocity head,
`alpha = At^2 (Klob^3/Alob^2 + Kch^3/Ach^2 + Krob^3/Arob^2)/Kt^3` (Eq. 2-11). Steady flow keeps left and right
overbanks separate; the unsteady engine combines them into one floodplain compartment with reach length
`(LL+LR)/2` (HRM p. 2-32, NOTE).

Known weaknesses (as stated in the manual): the two subdivision methods give different answers on steep-sided
overbanks; Table 4-1's automatic friction-slope selection fails below contractions. [read] HRM p. 2-29, on the
Fread/Smith channel-floodplain formulation: "Numerical oscillations, however, can occur when the flow at one node,
bounding a finite difference cell, is within banks and the flow at the other node is not." UNVERIFIED (memory): the
divided-channel method overpredicts compound-channel conveyance near bankfull because it ignores the momentum
exchange at the channel-floodplain interface (Knight, Ackers); HEC-RAS has no interface-shear correction. The
earlier benchmark found HEC-RAS sides with FluvTree's divided channel, not with MASCARET's Debord form.

## B. Unsteady flow

### B1. Equations, box scheme, linearization, solver

[read] HRM pp. 2-28 to 2-48. Channel/floodplain: Fread (1976) and Smith (1978) wrote continuity and momentum for
channel and floodplain separately, assuming a horizontal water surface across the section and flow split by
conveyance, `Qc = phi Q`, `phi = Kc/(Kc+Kf)` (Eq. 2-68; HEC-RAS uses Eq. 2-104, i.e. Fread's assumption that
the friction slope is the same in channel and floodplain). Barkau (1982) combined them with a velocity distribution
factor `beta = (Vc Qc + Vf Qf)/(Q V)` (Eq. 2-90) and an equivalent flow path `dxe` (Eqs. 2-89, 2-105 to 2-108);
final momentum form Eq. 2-93. The unsteady engine lumps left and right overbanks into one floodplain with reach
length `(LL+LR)/2` (p. 2-32), unlike the steady engine. A sentence that matters for FluvTree (p. 2-29): in the
Fread/Smith formulation "Numerical oscillations, however, can occur when the flow at one node, bounding a finite
difference cell, is within banks and the flow at the other node is not."

Box scheme (pp. 2-29 to 2-31, Eqs. 2-71 to 2-76): time derivative `0.5(dfj+1 + dfj)/dt`, space derivative
`[(fj+1 - fj) + theta (dfj+1 - dfj)]/dx`, function value `0.5(fj+fj+1) + 0.5 theta (dfj + dfj+1)`. Stability (Fread
1974; Liggett and Cunge 1975): "unconditionally stable (theoretically) for 0.5 < theta <= 1.0, conditionally stable
for theta = 0.5, and unstable for theta < 0.5", and numerical damping grows as wavelength/dx falls. But "other
factors often overwhelm any stability considerations associated with theta", so "any model application should be
accompanied by a sensitivity study ... with various time and distance intervals" (p. 2-30).

Linearization (pp. 2-37, 2-38): HEC-RAS does **not** use Newton-Raphson on the nonlinear system, because "Apart from
being relatively slow, that iterative scheme can experience troublesome convergence problems at discontinuities in
the river geometry." It linearizes after Preissmann and Chen: products of increments dropped; `dg = (dg/dQ) dQ +
(dg/dz) dz` for friction slope and area (Eq. 2-100); velocity in the convective term, beta, the equivalent flow path,
and phi are lagged to time n ("If the time step is small, then certain variables can be treated explicitly").
Result: four-term linear equations per reach (Eqs. 2-101, 2-102). [read] UM ch. 8, p. 8-38: iterations are
nevertheless available (default max 20, range 0 to 40; WS tolerance default 0.02 ft); "Maximum Iterations without
improvement" (off by default, suggested 5) stops iterating and "use[s] the previous iteration that had the best
answers"; a run stops when the WS error exceeds 100 ft (default).

Matrix (pp. 2-44 to 2-48): the network gives a banded matrix with sparse terms at junctions and storage areas;
HEC-RAS stores it in **skyline** form (row-wise "inverted L" profiles), with pointers to sparse columns right of the
band, and solves by Gaussian elimination. Recursive (Cunge, Schaffranek) and front solvers were rejected for
adaptability (lateral weirs break the recursion).

### B2. Stability advice; LPI; pilot channel; other devices

[read] HRM ch. 14 (dam-break chapter, but the advice is general), pp. 14-48 to 14-71, and UM ch. 8, ch. 16:
- theta: UM p. 8-38, range 0.6 to 1.0, **default 1.0** ("the most stability"); then "experiment with changing theta
  towards a value of 0.6. If the model remains stable, then a value of 0.6 should be used."
- Courant: HRM p. 14-53, `C = Vw dt/dx <= 1`, `Vw = dQ/dA`, roughly 1.5 x the maximum average velocity. Too large
  a step diffuses the peak (10 min vs 1 min: 10 % lower peak in their example); too small a step steepens the
  leading edge "possibl[y] to the point of oscillating and going unstable".
- Spacing: too far apart gives numerical diffusion and instability when changes in properties are large; too close
  over-steepens the front (example at 5 ft spacing, Fig. 14-14).
- Mixed flow, LPI (UM ch. 16, p. 16-2, Eq. 16-1): the two inertia terms are multiplied by
  `sigma = 1 - (Fr/FT)^m` for `Fr <= FT`, `sigma = 0` for `Fr > FT`; UM gives defaults `FT = 0.8, m = 4`
  (FT range 0 to 2, m 1 to 128). HRM p. 14-66 says "FT = 1.0 ... and m = 4": **the two manuals disagree on the
  default FT** (fact: both read; which the program uses: not checked). With sigma = 0 "the model is essentially
  reduced to a diffusion wave routing procedure" (UM p. 8-30). Larger FT and m: more accurate, less stable.
- Steep streams (HRM pp. 14-65, 14-66): "As Froude number approaches 1.0 ... the inertial terms ... tend to cause
  model instabilities". Remedies offered, in this order: raise Manning's n where the program first goes to critical
  ("This will force the solution to a subcritical answer"; "It is common for people to underestimate" n in steep
  streams); turn on mixed flow (LPI); raise the base flow; route the reach by Modified Puls; use 2D (finite volume,
  "much more robustly" through jumps).
- Drops in the bed (p. 14-67): a significant drop makes flow pass through critical depth; model it as an inline weir
  or use a cross-section rating curve at the top of the drop.
- Low flow (pp. 14-70, 14-71; UM p. 6-171): base flow ~1 % of peak, never above 10 %; **pilot channel**, a
  rectangular notch "often 1 ft" wide and "5 to 10 feet deep" cut into the section bottom, adds depth but little
  area or conveyance, and "when the depth of flow gets higher, the area and conveyance of the pilot channel are
  ignored". Its stated purpose: at low flow "If the depth changes significantly during any time step, the
  derivatives can become very large, and oscillations will occur".

## C. Sediment (1D)

Sources: HRM 5.0 ch. 13 (pp. 13-1 to 13-31), UM 5.0 ch. 17, HEC-6 ch. 2, and the current Confluence 1D Sediment
manuals at https://www.hec.usace.army.mil/confluence/rasdocs/rassed1d (child pages named below by their last path element; full list in `sources_checked.md`).

### C1. Computational sequence and coupling

[read] HRM pp. 13-1 to 13-3 (same text on Confluence `quasi-unsteady-flow`). Three time scales: **Flow Duration**
(flow, stage, temperature held constant); **Computational Increment** ("the primary quasi-unsteady hydraulic and
sediment time step"; "HEC-RAS updates the bed geometry and hydrodynamics after each computational increment"); **Bed
Mixing Time Step** (SPI; default 10 per increment, recommended 1 to 50; Confluence
`sediment-computational-options`), at which only the bed gradation bookkeeping is updated: "HEC-RAS holds hydraulic
parameters and cross section elevation constant over all mixing time step[s]". So the coupling is explicit
(sequential): steady backwater on the current bed -> transport -> Exner -> new bed; nothing is iterated between
hydraulics and bed within a step. HEC-6 p. 18 says the same: "The transport potential of each grain size is
calculated for the hydraulic conditions at the beginning of the time interval and is not recalculated during that
interval."

Stability (HRM p. 13-2; UM p. 17-7): "Model stability can be sensitive to the Computation Increment ... large
computation increments decouple the feedbacks between sediment and hydraulic processes, leading to unreasonable
deposition or erosion, which can cause the model to crash"; "too much material could be eroded or deposited in a time
step, causing the model to over correct in the next time step, generating oscillations and model instabilities";
"re-computing geometry and hydraulics too infrequently (e.g. computation increments that are too large) is the most
common source of model instability." HEC-6 p. 18 gives the classic budget: "Good results have been achieved by using
either 1 ft or 10% of the water depth, whichever is less, as the allowable bed change in a computational time
interval."

Hydraulics are not even recomputed every increment by default: "Minimum Bed Change Before Updating Cross Sections",
default 0.02 ft, and "Minimum Bed Change Before Updating Hydraulics" (same default); the manual now calls these
"legacy features" that "can introduce instabilities, particularly in simplified channels ... consider setting them to
0" (`sediment-computational-options`). Unsteady sediment (new in 5.0) uses the implicit unsteady engine for flow; 6.0
added a "Sediment Computation Time Multiplier" so sediment runs at a multiple of the hydraulic step
(`sediment-computation-run-time-multiplier`). Quasi-unsteady "does not conserve flow or account for storage" but is
"More stable" (`flow-data-and-event-conditions`, Table 1-1).

### C2. Sediment continuity and its discretization; where capacity is computed

[read] HRM p. 13-3: `(1 - lambda_p) B d(eta)/dt = - dQs/dx`. "HEC-RAS solves the sediment continuity equation by
computing a sediment transport capacity for control volume (Qs-out) associated with each cross section, comparing it
to the sediment supply (Qs-in) entering the control volume from the upstream control volume or local sources". UM
p. 17-20: "HEC-RAS sediment control volumes are 'centered' around each cross section ... from the midpoint between
the cross section and the next one upstream to the same midpoint downstream."

HEC-6 pp. 17, 18 (Eqs. 2-33, 2-34, read from the page images): `(Gd - Gu)/(0.5(Ld + Lu)) + Bsp (Y'sp - Ysp)/dt = 0`,
`Y'sp = Ysp - dt/(0.5 Bsp) * (Gd - Gu)/(Ld + Lu)`. Gu is what arrives from the control volume above; "The sediment
leaving the control volume, Gd, becomes the Gu for the next downstream control volume"; "The sediment load, Gd, is
calculated by considering the transport capacity at point P, the sediment inflow, availability of material in the
bed, and armoring." **So the flux leaving a control volume is that volume's own (limited) capacity: a first-order
donor-cell (upwind) scheme, explicit in time, swept from upstream to downstream.** The capacity is computed at the
cross section (the control volume center), not at a face. [interpretation] This is FluvTree's old `"centers"` face
rule with full upwind weight, not its three-cell face.

The hydraulic parameters fed to the capacity (HEC-6 pp. 14, 15, Eqs. 2-18 to 2-29, Table 2-1) are weighted over sections
K-1, K, K+1: "Scheme 1" `0.25/0.5/0.25` ("Most Stable", permits the longest steps) or "Scheme 2" `0/1/0` ("Most
Sensitive"); HEC-6 defaulted to Scheme 2; HEC-RAS before 5.0 defaulted to 0.25/0.5/0.25; since 5.0 the default is
0/1/0 again (C8, D).

Volume to elevation (Confluence `bed-change` and children): the volume change is spread over a "wedge" tapering to
zero at the neighboring sections; conversions: Simpson's rule (3/8 form for three unequally spaced sections:
`dz = dV/((1/8)W3 L32 + (3/8)W2 L32 + (3/8)W2 L21 + (1/8)W1 L21)`, default for new models), end-area, or Single CV
(`dz = dV/(W2 (L32/2 + L21/2))`). The legacy default used Simpson for bed change but a rectangle for bed sorting, and
"in extreme cases, HEC-RAS could compute a positive volume change (deposition) in the control volume but lower the
cross section nodes (erosion) - or the opposite"; fixed in 6.0 by using one rule for both. A "Volume Change Method"
compares the realized area change with the computed mass and "carries remainders over into the next time step"
(`sediment-computational-options`).

### C3. Transport potential, capacity, functions, threshold

[read] HRM pp. 13-4 to 13-8. Potential by grain class "as if it were the only grain class"; capacity
`Tc = sum_j beta_j T_j` with beta_j the active-layer fraction (Einstein 1950); "Total capacity is not used anywhere in
the program." 20 default classes, log2, 0.002 to 2048 mm. Functions (5.0): Ackers-White, Engelund-Hansen ("Application
should be restricted to sand systems"), Laursen-Copeland, Meyer-Peter Mueller (Vanoni/HEC-6 form with form-drag
correction RKR; and the **Wong-Parker** variant `q* = 3.97 (tau* - 0.0495)^1.5`), Toffaleti (and Toffaleti-MPM),
Yang, **Wilcock-Crowe** (surface-based; "Always use this function with the Active Layer bed mixing method").
Threshold (Confluence `computing-transport-capacity`): "HEC-RAS does not compute any transport for that grain class
if it is below the threshold (i.e. the grain class is not 'competent')." No smoothing or tapering of the threshold
is described anywhere I read. [interpretation] With an explicit step and no Jacobian, a kink at threshold costs
HEC-RAS nothing; it does cost FluvTree's Newton.

Slope used in transport (Confluence `sediment-transport-energy-slope`): default **Local** `Sf = (Q/K)^2` at the
section; option **Average (Cell Centered)** `(EGL_US - EGL_DS)/(L_US + L_DS)`; and, since 6.2, **Average (Downwind)**
`(EGL_XS - EGL_DS)/L_DS`, added because "Sometimes the Cell Centered Average Energy Slope ... causes numerical
instabilities (leap-frog errors)". Averaged slopes are for headcuts and dam removals; they "do not mix well with
hydraulic weighting factors" (`modeling-headcuts-with-hec-ras-1d-sediment`).

### C4. Temporal limiters

[read] HRM pp. 13-8 to 13-12. Deposition: `Cd = Vs(i) dt / De(i)`, capped at 1; De from Toffaleti's zones (finer
than fine sand: whole depth; fine sand: lower 40 %; medium sand and coarser: lowest 9 %). Erosion (from HEC-6, based
on "undocumented flume experiments" that "an unarmored reach requires thirty times the water depth for erosion to
fulfill the capacity"): `Ce = 1.368 - exp(-L/(30 D))`, reaching 1 at L = 30 D, minimum 0.368 as L -> 0. Why: the
continuity step would otherwise convert the whole surplus or deficit of one step into bed change; the limiters
encode a finite adaptation length/time (non-equilibrium transport). [interpretation] Both depend on dt and L, so
they are also numerical step-size controls; with FluvTree's steps of years, `Cd` would be 1 for every class and
`Ce` is set by L/D only.

### C5. Sorting and armoring

[read] HRM pp. 13-12 to 13-24; UM p. 17-19. Three methods, all with active and inactive layers, capacity from the
active-layer gradation: **Thomas (Exner 5, default)**: active layer from the equilibrium depth (Manning + Strickler +
Einstein), split into cover and subsurface; armor ratio linear between sum(deq) < 0.8 (no armoring) and > 2 (no
erosion from below); cover destroyed when its stratification weight < 0.5 and reset when buried to 2 ft, which
"causes gradational oscillations" (Fig. 13-11). **Copeland (Exner 7)**: same architecture, active layer max(2 d90,
0.15 depth), polynomial armor ratio, more scour; for sand beds. **Active layer**: two layers, thickness d90 by
default (UM: "only appropriate for gravel beds"); deposition exchange increment 30 % active-layer material and 70 %
deposit (Toro-Escobar et al. 1996). UM: "Sediment transport results can be as sensitive to the mixing method selected
as the transport function."

### C6. Applying bed change to the section; width

[read] HRM pp. 13-28 to 13-31 and Confluence `bed-change-options`, `movable-bed-limits`, `alternate-erosion-method-
cem`, `floodplain-mass-partition-methods`, `rouse-diffusion-method`.
- **Veneer** (default): all wet nodes inside the movable bed limits move by the same vertical distance; no erosion of
  nodes in ineffective flow areas; options to deposit outside the limits (whole wetted width), to deposit
  preferentially in the deepest part, and (6.6) a 2x2 matrix of erosion/deposition by channel/overbank. Movable bed
  limits also set the width used to scale per-unit-width transport, so they affect capacity too.
- **Erosion limit**: control volume depth by Max Depth below the initial invert or a hard Min Elevation ("known bedrock
  control"); a runtime error when it is reached; since recent versions capacity is partitioned by the initial
  gradation once the bottom is reached, because "Previous versions of the Simplified CEM model would oscillate once
  HEC-RAS scoured to the bottom of the sediment control volume, because there was no bed sediment available to compute
  capacity."
- **Width**: no regime/bank law in the sediment core. Width changes come from (1) **BSTEM** (USDA-ARS): toe erosion
  plus geotechnical bank failure with critical failure plane found by "bracket and Brent", failed mass sent to the
  routing; can be evaluated only every N steps; and (2) the **Simplified Channel Evolution Model**: in reservoir
  deposits, erosion cuts a trapezoid that widens to a user Max Width, then incises at that width to the bottom of the
  control volume, then widens again (after Cui et al. 2005, Cantelli et al. 2004). It "removes sediment ... without
  considering physical limits", e.g. it will cut a valley wall. (Global CEM option "not working in Version 6.6".)
- **Floodplain**: by default the channel capacity drives all bed change ("transport capacity is based on the results
  from the hydraulic channel"); the Rouse-Diffusion option removes the suspended fraction above bank height before
  Exner and deposits it by lateral diffusion, so it "decouples floodplain deposition and channel deposition ... avoids
  some of the numerical artifacts that arise from applying the Exner equation to the channel and floodplain
  simultaneously" (suspended in 6.6: "chronically under-predict[s]"). Grain-class partition: classes finer than a
  threshold deposit on the floodplain by veneer, coarser only in the channel.
- Channel filling: runtime stop "No flow in channel at river/station (channel may have overfilled with sediment)";
  fixes offered: deposition outside the movable bed limits, raise or widen bank stations (`common-sediment-transport-
  error-messages`). Cross-section "inversion" (depositing nodes rise above fixed neighbors) is a named artifact.

### C7. Boundary conditions

[read] UM p. 17-32; Confluence `sediment-boundary-conditions` and children; HEC-6 p. 4.
Upstream (required at every upstream boundary): rating curve (flow-load, by grain class; below the lowest flow
interpolated to (0,0); above the highest flow the highest load is used with a red error); load time series (DSS);
**equilibrium load** (capacity at the upstream section, which becomes a pass-through node; "Use Equilibrium Load with
Caution ... extremely sensitive to the bed gradation at the upstream cross section and the selected transport
function"; "users are often better off specifying a speculative rating curve"); **clear water** (6.0+). Lateral loads
at internal sections. Junctions: dendritic junctions "simply combine sediment"; splits by flow (default), by
transport potential, by flow with a grain-class threshold, or by user ratios. Pass-through nodes (capacity = supply)
and "Pool Pass Through Nodes" (borrow the capacity of a neighboring non-pool section) against artificial deposition
in pools. Downstream: no sediment boundary condition is specified in the HEC-RAS pages I read; the last control volume
passes its own capacity out. HEC-6 offered a "transmissive boundary condition ... at each downstream boundary"
forcing all sediment through, "resulting in no scour or deposition at that section". Whether HEC-RAS's last section
is transmissive or a regular control volume: not stated in what I read (UNVERIFIED either way).

### C8. What the manuals warn about and recommend

- Computation increment too large: the most common instability; reduce it, especially at high flow (UM p. 17-7).
  "Unrealistic Vertical Adjustment" is "the most common sediment runtime error", most often at the upstream section
  when load, capacity and gradation are out of quasi-equilibrium (`common-sediment-transport-error-messages`).
- **Bed-change oscillation between neighboring sections**: "Transport capacity fluctuates from cross section to cross
  section ... Sediment scoured from one cross section is often deposited in the next cross section. This numerical
  artifact often generates oscillations, alternating erosion-deposition patterns, particularly early in a simulation."
  HEC-6 introduced 0.25/0.5/0.25 weighting against it; HEC-RAS dropped it as default in 5.0: "these weighting factors
  can also cause model instabilities"; "A 'Saw Tooth' instability often indicates errors propagated by cross section
  weighting factors. Weighting factors are particularly problematic with rectangular, trapezoidal, or other simple
  cross sections. Try setting weighting factors to 0-1-0" (UM pp. 17-61, 17-62; Confluence `cross-section-weighting-
  factors-default-recommended`: "not recommended for most models, particularly simplified cross sections"; warm-up
  and hotstart are offered instead for early adjustment).
- Cell-centered energy slope in transport: "leap-frog errors" (C3).
- Thomas cover-layer resets cause "gradational oscillations"; thresholds in both armoring methods "introduc[e] noise".
- Min-bed-change thresholds: "can introduce instabilities, particularly in simplified channels".
- Supercritical sediment (Confluence `mixed-flow-quasi-unsteady-sediment-simulation`): "Earlier [versions] of
  quasi-unsteady hydraulics would default to critical depth for anything that might be super-critical." Mixed flow
  is now available in the quasi-unsteady engine; the supercritical downstream pass starts at computed critical depth
  at the upstream section, so no extra boundary condition is needed. And: "none of the sediment transport functions in
  HEC-RAS were developed for super-critical flow regimes ... sediment results in super-critical regimes should be
  considered even more uncertain".

## D. Grid-scale oscillation of the bed; spacing; time step

- Oscillation remedies HEC-RAS has used, in historical order [read, C2, C3, C8]: (1) explicit upwind control volumes
  with capacity from the section's own hydraulics (HEC-6 Scheme 2, `0/1/0`); (2) three-point weighting of the
  hydraulics, `0.25/0.5/0.25` (HEC-6 Scheme 1, HEC-RAS default before 5.0), "Most Stable" in HEC-6's words but
  later blamed for "saw tooth" instability over discontinuities and on prismatic sections; (3) back to `0/1/0` as
  default and recommended; (4) for the transport slope, local `(Q/K)^2` by default, because the centered EGL slope
  "causes ... leap-frog errors", with a one-sided downwind EGL slope added in 6.2; (5) the temporal limiters, the
  "wedge" volume distribution, warm-up and hotstart. Nothing like a flux limiter, upwind-biased reconstruction, or
  implicit sediment solve is described.
- Spacing [read] HRM pp. 14-50, 14-51: Samuels (1989) `dx <= 0.15 D / S0` (D = average main-channel bankfull depth,
  S0 = bed slope), derived for slopes of 2 to 50 ft/mi and steady flood studies; Fread (1993) `dx <= c Tr/20`
  for unsteady routing; "rough estimates ... a good place to start". Illustrative arithmetic (not FluvTree's cases):
  D = 3 m, S0 = 0.005 gives 90 m; D = 3 m, S0 = 0.0005 gives 900 m; D = 5 m, S0 = 0.0001 gives 7500 m. HRM p. 4-4:
  sections "spaced too far apart" make the program default to critical depth; p. 2-12: failures to balance are
  "usually caused by an inadequate number of cross sections".
- Time step [read]: unsteady flow, Courant <= 1 with `Vw = dQ/dA` (HRM p. 14-53); sediment, bed change per step
  under min(1 ft, 10 % of depth) (HEC-6 p. 18); SPI `= dt V / L` theoretically (HEC-6 Eq. 2-35); a "Sediment
  Courant Condition close to 1" is called good practice in the Rouse-Diffusion page.

## Lessons for FluvTree

FluvTree state as checked in `~/models/FluvTree-backwater` at 27e092f: `src/fluvtree/solvers/evolving_channel.py`
has no Froude or critical-depth check (grep for froude/critical/supercrit finds only a docstring table entry);
`src/fluvtree/hydraulics.py` (the base step backwater) warns at Fr >= 1 that "supercritical flow is not treated, and
the profile there is not valid" (`check_froude`, lines 343-347). Face rule default `"law"`, `_face_kappa = 0`
(Fromm); option `"centers"` with `_face_upwind` (1 = all from the cell above) exists.

### L1. Supercritical flow: detect always; default to critical depth with a recorded warning; keep an error mode

- **HEC-RAS** (A2, A3, C8): checks Fr > 0.94 (channel or whole section) on every balanced subcritical answer and then
  computes critical depth by minimum specific energy; when the energy equation cannot be balanced, or balances on the
  wrong side of critical, it uses critical depth (or a minimum-error WS within 0.3 ft on the right side) **and issues
  a warning each time**, stating "Neither of these two answers are considered to be valid solutions". It reads a
  critical-depth default as a symptom: sections too far apart, bad geometry, or truly supercritical flow. The
  mixed-regime mode then uses those flagged sections as starting points for a supercritical pass and picks the regime
  by specific force. In sediment runs, older versions simply defaulted to critical depth "for anything that might be
  super-critical", and HEC warns that no transport function was built for supercritical flow.
- **FluvTree**: nothing in the evolving-channel solver; Newton on a system that has no subcritical root stalls
  (FRAME: the 4-m channel at slope 0.005 "short steps do not leave that start").
- **Adopt**: (a) a Froude check on every accepted state (cheap; channel and whole section; HEC-RAS's 0.94 is a
  margin for irregular sections, FluvTree's sections are analytic so 1.0 could serve: a choice for AW); (b) critical
  depth per cell from min E (analytic or a 1D minimization on the compound section; beware multiple minima on a wide
  flat floodplain, A2); (c) in the Newton system, the depth row as a complementarity `h >= h_c` with the energy row,
  the same device FluvTree already uses for its bank-height floor. Each cell-step at h_c is counted and reported, and
  a strict mode raises. Cost: modest (one more complementarity, one function), but the Jacobian at the switch is
  non-smooth, as with the other floors. Buys: the solve returns instead of stalling; the result is labeled. What it
  does not buy: a correct supercritical profile or jump location; that needs a mixed-regime pass (A3), which does not
  fit one global Newton solve without a regime decision per cell [interpretation].
- **Choice among error / warning / critical depth** [interpretation]: HEC-RAS's practice argues against a plain error
  as the only behavior: critical depth is a usable continuation and the warning carries the information. For
  morphodynamics over years, h_c in place of a supercritical normal depth overestimates depth and underestimates
  stress on that cell, which reduces transport there and favors deposition and slope reduction; so the default is
  biased in a direction that tends to remove the condition, rather than amplify it. That is a hypothesis, not tested.
  Recommendation: default to critical depth + warning + counter; option to raise. Confidence: high on what HEC-RAS
  does (read, also in the current online manual), medium on the recommendation.

### L2. Odd-even alternation: HEC-RAS's experience says "local and upwind", not "averaged"

- **HEC-RAS** (C2, C3, C8, D): capacity of a control volume from the hydraulics of its own section, slope
  `(Q/K)^2` at that section, flux out = that capacity (donor cell, first order). It tried three-point averaging
  (0.25/0.5/0.25) and dropped it as default because it produced "saw tooth" instability, "particularly problematic
  with rectangular, trapezoidal, or other simple cross sections"; it tried a centered EGL slope for transport and
  added a one-sided (downwind) one because the centered one "causes numerical instabilities (leap-frog errors)".
- **FluvTree**: lived the same history: the centered energy slope stalled on an alternating energy line; the
  two-cell face section hid an alternating width; now a Fromm three-cell face.
- **Adopt**: no new mechanism needed; two cheap uses. (a) Keep `"centers"` with `_face_upwind = 1` (HEC-6/HEC-RAS's
  scheme) as a named fallback and as a check: a result that changes materially between Fromm and donor-cell is grid-
  dependent. (b) For the slope in the transport law, HEC-RAS's default is the section's own friction slope from
  conveyance, not a difference of the energy line; FluvTree's step form already gives each node its own friction
  slope, so this matches. Cost: none to small. Buys: a robustness baseline and a diagnostic. Confidence: high that
  this is what HEC-RAS does and why; medium that it transfers, because HEC-RAS is explicit and diffusive by
  construction, while FluvTree's implicit Newton needs a well-conditioned Jacobian, which donor cell gives but at
  first-order accuracy [interpretation].
- Related [read, B1]: in Fread/Smith channel-floodplain models "Numerical oscillations ... can occur when the flow at
  one node ... is within banks and the flow at the other node is not." That is FluvTree's bankfull transition between
  neighbors; it is a known failure mode of the divided formulation, not a FluvTree-specific bug.

### L3. Explicit coupling with a bed-change budget vs FluvTree's implicit coupling

- **HEC-RAS**: hydraulics frozen over a computation increment (hours to days), Exner explicit, bed updated after; the
  most common instability is too large an increment; HEC-6's budget: bed change per step <= min(1 ft, 10 % of depth).
- **FluvTree**: one global Newton for bed and flow per backward-Euler step of years.
- **Adopt**: not the explicit coupling (it would need steps of days for the same stability). Adopt the budget as a
  diagnostic and step controller: report max |dz|/h per step, shrink the step when it exceeds a bound (bound for AW
  to choose). Cost: small. Buys: an early signal of the fronts where Newton stalls, and a step size tied to physics,
  not to failed solves. Confidence: medium.

### L4. Channel closure and formation: HEC-RAS stops, or cuts a trapezoid

- **HEC-RAS**: no channel inception or closure in the sediment core. A filled channel stops the run ("channel may
  have overfilled with sediment"); remedies are deposition outside the movable bed limits and wider/higher bank
  stations. The Simplified CEM cuts a trapezoid that widens to a set Max Width, then incises, then widens; BSTEM fails
  banks geotechnically. Deposits outside the channel can be split by grain class or by Rouse-diffusion, the latter
  explicitly to avoid "numerical artifacts that arise from applying the Exner equation to the channel and floodplain
  simultaneously".
- **FluvTree**: erases and nucleates channels between steps (`_march`, `_nucleus`); Newton stalls at closing fronts.
- **Adopt**: little to copy; FluvTree is ahead here. Two points: (a) HEC's own experience is that one Exner balance
  over channel and floodplain produces artifacts, and its fix is to take the floodplain share out of the balance
  first, then apply Exner to the channel; FluvTree's `sediment_partition="capacity"` is the opposite order (balance
  first, then partition), which matches HEC-RAS's "follows the Continuity" class of partition methods
  [interpretation]. (b) The CEM's sequence (widen to a cap, then incise, then widen) is a simple, deterministic
  nucleus rule, comparable with `_nucleus`. Confidence: medium.

### L5. Threshold-of-motion laws: HEC-RAS offers nothing

- **HEC-RAS**: "does not compute any transport for that grain class if it is below the threshold"; no tapering.
  Explicit steps never differentiate the law, so the kink is harmless to it.
- **FluvTree**: Newton differentiates through the threshold; more failed solves with threshold laws (FRAME).
- **Adopt**: nothing from HEC-RAS. [interpretation] FluvTree's difficulty here is a consequence of implicit coupling,
  and its remedies (smoothing, complementarity, semi-smooth Newton) must come from elsewhere. Confidence: high (the
  manuals were searched for threshold handling).

### L6. Confluences: energy method and simple load summation

- **HEC-RAS**: steady junctions by the energy equation across the junction to each upstream branch separately (default;
  angles ignored because subcritical flow makes them "often insignificant"), momentum with angles as an option;
  unsteady adds tributary momentum (Mississippi-Missouri: >0.5 ft). Sediment: dendritic junctions "simply combine
  sediment". Splits by flow, potential, or grain class.
- **FluvTree**: energy at confluences; loads combined; face reconstruction falls back to two cells below a junction.
- **Adopt**: nothing structural; the energy method is HEC-RAS's default. The handoff issue log's Picard divergence at
  a hanging tributary junction has no counterpart in HEC-RAS, which marches the junction sequentially (backwater to
  each upstream branch). Confidence: high on HEC-RAS's method.

### L7. Spacing and step

- Samuels' `dx <= 0.15 D/S0` gives 90 m for D = 3 m, S0 = 0.005, and 7.5 km for D = 5 m, S0 = 1e-4 (arithmetic
  above). [interpretation] FluvTree's 500 m to 2 km cells are within Samuels on a sand river and far outside it on a
  steep gravel river; HEC-RAS says sections too far apart are a main cause of critical-depth defaults. Worth printing
  `0.15 D/S0 / dx` per run as a diagnostic. Cost: trivial. Confidence: medium (Samuels was derived for 2-50 ft/mi
  slopes and steady flood studies, not morphodynamics).

### L8. Smaller items

- Friction-slope average: FluvTree's arithmetic mean of Sf is HEC-RAS's option 2-14, "most suitable for M1
  profiles" (Reed and Wolfkill); HEC-RAS's default is average conveyance (2-13). Differences shrink with spacing
  (HRM p. 4-3). No change suggested; a switch to 2-13 would be a cheap comparison against HEC-RAS defaults
  [interpretation].
- Contraction/expansion losses: HEC-RAS's coefficients 0.1/0.3 are standard; the earlier benchmark found HEC-RAS
  applied none with a script-written run file. FluvTree has none; matches.
- Upstream sediment boundary: HEC warns that an equilibrium-load boundary is "extremely sensitive" and that a
  speculative rating curve is often better; FluvTree's supply at a head is a prescribed load, which matches HEC's
  advice.
- Unsteady flow: not FluvTree's need (quasi-steady); the LPI factor `sigma = 1 - (Fr/FT)^m` is the device HEC-RAS uses
  near Fr = 1 in its unsteady engine, if FluvTree ever adds inertia.
