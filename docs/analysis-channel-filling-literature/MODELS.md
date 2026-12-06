STATUS: COMPLETE (2026-12-06)

# How 1-D mobile-bed river models handle a channel that fills to its banks, sub-threshold reaches fed from upstream, and threshold stiffness

Agent 1 of 2 (the MODELS). Read-only literature and documentation check, started 2026-12-06.
Each finding below names the source actually opened. "Source says" is quotation or close
paraphrase; "Interpretation" is mine.

## Findings

### 1. HEC-6 and HEC-RAS (USACE Hydrologic Engineering Center)

**1a. HEC-RAS names this exact failure and stops the run.**
Source: USACE HEC, *HEC-RAS 1D Sediment Transport User's Manual*, "Trouble Shooting > Common Sediment
Transport Error Messages" (web manual, version 6.6/7.0 era, copyright 2026). Local copy:
`~/models/HEC-RAS/docs/confluence/1d-sediment-transport-user-s-manual__trouble-shooting__common-sediment-transport-error-messages.txt`.
URL family: https://www.hec.usace.army.mil/confluence/rasdocs/rassed1d/1d-sediment-transport-user-s-manual/

Source says (quoted):
- "Unrealistic Vertical Adjustment ... is the most common sediment runtime error. This error indicates
  that the cross section eroded or deposited too much sediment in a time step, potentially
  destabilizing the simulation."
- "If the transport function, load, bed gradation, and load gradation are not in quasi-equilibrium at
  the beginning of the simulation, the upstream cross section will often deposit until it is full."
- Listed causes: load too large, capacity too small, load too coarse, "Large Computational Increment
  ... the most common source of sediment model instability", and "Model Should Deposit Outside the
  Movable Bed Limits: ... an HEC-RAS model that forces all bed change in the channel ... can force too
  much deposition in the channel, causing unrealistic bed change."
- Separate runtime error, "No flow in channel at river/station (channel may have overfilled with
  sediment)": "If the channel fills with sediment - pushing all flow to the overbanks - the model will
  stop." Remedies: same as above; "Bank stations are too narrow or low. Move banks stations up/out.";
  "Switch to allow deposition outside the channel. If the model only deposits in the channel (the
  default) the channel can fill with sediment that should be depositing in the floodplain. Allowing
  floodplain deposition can clear this up."

The older HEC-RAS 5.0 User's Manual (Ch. 17, near line 30466 of
`~/models/HEC-RAS/docs/HEC-RAS_5.0_Users_Manual.txt`) has the Unrealistic Vertical Adjustment error
with three causes (large computation increment, bed too fine, equilibrium load) but not yet the
"channel filled" message or the floodplain-deposition remedy.

Interpretation: HEC-RAS treats a channel filling to zero conveyance as a terminal, user-facing error
(the run stops), not as a state the solver handles. Its remedies are model-setup changes (move
sediment to the floodplain, change load/capacity, shorten the step), not a numerical treatment.
This is the most direct confirmation in an industry code that the phenomenon Andy describes is
generic to the class.

**1b. Bed-change permutations; the default (channel-only deposition) is flagged as the cause.**
Source: same web manual, "Bed Change Options > Four Global Channel-Overbank Mobile Bed Permutations".
Local: `...__bed-change-options__four-global-channel-overbank-mobile-bed-permutations.txt`.
Source says: option (a), the default, deposition and erosion only in the channel: "if the prototype
deposits significant sediment outside of the channel, this method can overpredict channel deposition.
It can even lead to the Unrealistic Vertical Adjustment or 'Channel Filled with Sediment' Errors, that
can crash the sediment model. It can also lead to a perched channel or an inverted channel." Option
(b), channel erosion and deposition plus overbank deposition only, "may, actually, be the appropriate
method in more models than the default." But "Method 2 tends to over-predict overbank deposition
(which can lead to artificial channel erosion)", partly because "if the time step is too large, the
algorithms do not account for the loss of floodplain conveyance quickly enough", and mainly because the
single 1-D gradation puts channel-coarse sediment on the floodplain.

**1c. The veneer method and its variants (how deposition is placed across the section).**
Sources: USACE HEC (2016) *HEC-RAS River Analysis System Hydraulic Reference Manual, Version 5.0*,
CPD-69, Ch. 13 "Bed Change" / "Veneer Method", pp. 13-28 to 13-31
(`~/models/HEC-RAS/docs/HEC-RAS_5.0_Reference_Manual.txt`, lines ~16155-16240); USACE HEC (2016)
*HEC-RAS User's Manual 5.0*, CPD-68, Ch. 17 "Bed Change Option: Deposition", pp. 17-45 to 17-48.
Source says: "The veneer method changes all of the wetted nodes within the movable bed limits the same
vertical distance." Alternate method: erosion confined to movable bed limits, but "HEC-RAS distributes
bed change equally between all of the wetted points regardless of whether they are between the
erodible bed limits or not ... eroding velocities or shears are limited to the channel, but deposition
can occur in the floodplain where slowly moving water allows material to settle out." A third
("reservoir") option deposits in proportion to water depth; "use it with care. Shear is often highest
where the water is deepest, so depth dependent deposition requires low energy-high supply conditions."
Floodplain distribution sub-options (web manual, "Floodplain Distribution Methods"): veneer, linear
decay with distance from the movable-bed limit, and exponential distance-decay (Walling and He 1998);
mass-partition sub-options (web manual, "Floodplain Mass Partition Methods"): a grain-class threshold
(finer classes deposit everywhere wet, coarser only in the channel) and a Rouse-diffusion method,
suspended in 6.6 because "It tends to chronically under-predict floodplain deposition."

Interpretation: none of these is a limiter on channel filling per se. They change WHERE a surplus is
placed. With "deposit at all wetted nodes", a reach that is mostly overbank flow spreads the surplus
over the whole wetted width, so channel bed and floodplain rise by the same increment and the bank
height (floodplain minus thalweg) does not shrink from deposition: the feedback loop is broken
because deposition no longer preferentially fills the channel.

**1d. HEC-6 (the ancestor) deposits on all wetted area by default.**
Source: USACE HEC (1993) *HEC-6 Scour and Deposition in Rivers and Reservoirs, User's Manual*, CPD-6,
Sec. 1.4.3 (p. 4), Sec. 1.5 (p. 5), Sec. 2.3.5 (pp. 28-29), Sec. 3.7.3 (p. 52).
Local: `~/models/HEC-RAS/docs/HEC-6_UsersManual_(CPD-6).txt`.
Source says: "Deposition is allowed to occur in all wetted areas, even if the wetted areas are beyond
the conveyance or movable bed limits. Scour occurs only within the movable bed limits. Sediment
transport potential is based upon the hydraulic and sediment characteristics of the channel alone."
Optional $GR record: "nonuniform deposition is a function of water depth which, over time, will
ultimately result in a horizontal deposition surface."
Interpretation: HEC-6's default was what HEC-RAS now calls option (b). The ultimate horizontal surface
of $GR is the end state Andy's model reaches (bank height zero), but HEC-6 just keeps going since it
does not carry bank height as a state with a closure that depends on it.

**1e. Time-step control is the HEC remedy for rapid bed change; no automatic sub-stepping on bank fill.**
Sources: HEC-6 manual Sec. 2.3.1.3 (p. 18): "Good results have been achieved by using either 1 ft or
10% of the water depth, whichever is less, as the allowable bed change in a computational time
interval." HEC-RAS 5.0 Reference Manual p. 13-2: "Model stability can be sensitive to the Computation
Increment ... If the bed changes rapidly, large computation increments decouple the feedbacks between
sediment and hydraulic processes, leading to unreasonable deposition or erosion, which can cause the
model to crash." HEC-6 Table 2-1 (p. 15): hydraulic-parameter weighting "Scheme 1 ... Most Stable" (0.25/0.5/0.25
averaging of neighbor sections) versus "Scheme 2 ... Most Sensitive", which "requires shorter time steps
to be stable".
Interpretation: HEC codes are explicit (decoupled) and push stability onto the user's time step and
onto spatial smoothing of the hydraulic parameters. The 10%-of-depth rule is a useful
per-step bed-change criterion.

**1f. Continuity limiters (deposition/erosion relaxation).**
Source: HEC-RAS 5.0 Reference Manual Ch. 13 "Continuity Limiters", pp. 13-8 to 13-12.
Source says: temporal deposition limiter Cd = Vs(i) dt / De(i), effective transport depth De = whole
column for silt/clay, lower 40% for fine sand, "the deepest 9% of the water column" for medium sand and
coarser; "If the time and fall velocity are sufficient ... all of the surplus sediment deposits."
Temporal erosion limiter Ce = 1.368 - exp(-L/(30 D)), "based on undocumented flume experiments",
minimum 0.368.
Interpretation: for gravel Cd is ~1 for any practical step, so HEC-RAS deposits a gravel surplus
in the cell where capacity drops: no relaxation length for bedload deposition. The erosion limiter is
an adaptation length of order 30 depths. Neither prevents filling.


### 2. SRH-1D (US Bureau of Reclamation; Greimann and Huang)

Source: Greimann, B., and Huang, J. V. (2018) *SRH-1D 4.0 User's Manual (Sedimentation and River
Hydraulics - One Dimension, Version 4.0)*, Technical Report SRH-2018-07, Bureau of Reclamation TSC,
Denver. Downloaded inside the official package
https://www.usbr.gov/tsc/techreferences/computer%20software/models/srh1d/SRH-1D%20Download%20Package%20V4.0.1.zip
(file `Manual/SRH-1D users manual 4_0 final.pdf`). Text copy in the session scratchpad
(`.../scratchpad/dl/srh1d/srh1d.txt`). Sections read: 3.1.1-3.1.1.1 (pp. 27-30), 5.1-5.3 (pp. 62-63),
6.1 (time step), 6.12 (Erosion and Deposition Limits, p. 71), 6.13.

**2a. Non-equilibrium (adaptation-length) transport.** Source says: "If the cross sections are far
apart relative to the change in sediment transport capacity, it is acceptable to assume that the
bed-material load discharge equals the sediment transport capacity ... However, the spatial-delay
and/or time-delay effects are important in circumstances where there are rapid hydraulic changes in
short reaches." SRH-1D solves dQs/dx = (Ve - Vd C) W analytically between sections,
C_i = C_i* + (C_{i-1} - C_i*) exp(-Vd W dx / Q) (Eq. 3.4), with Ve = Qtot*/(W Ltot), Vd = Q/(W Ltot);
the bedload adaptation length is Lb = bL h (user coefficient times depth; "usually on the order of
large bed features, such as bars or channel width", after Holly and Rahuel 1990). Separate recovery
factors for deposition and erosion (Han and He 1990: 0.25 deposition, 1.0 erosion). Fig. 3.2 is
explicitly "a sudden loss of carrying capacity (C_i* = 0) from an upstream equilibrium condition",
i.e. exactly the sub-threshold-reach case: load decays exponentially over the adaptation length
instead of dropping in one cell. "the non-equilibrium effect is stronger on the finer particles".
Interpretation: this is the one documented code device that directly addresses "capacity drops to zero
while supply arrives": deposition is spread downstream over L = bL h rather than dumped at the first
sub-threshold node. For gravel bedload with bL of order a few to tens of depths it smears the
deposit but does not stop a channel from filling if the sub-threshold condition persists.

**2b. Where deposition goes in the section.** Source says: "A vertical adjustment will move all the
cross section points below the water surface the same vertical distance"; a width adjustment moves
points by dz_i = c h_i, so "the maximum bed geometry change occurs near the bank and the thalweg
elevation remains unchanged"; selection between them can be automatic by Chang's (1988) energy-slope
minimization; "If floodplains are being simulated, channel adjustment in the floodplains is always
assumed to occur in the vertical direction." Note: deposition goes to all points below the water
surface, i.e. floodplain too when it is wet (HEC-6 lineage).

**2c. Hard deposition ceiling.** Sec. 6.12: "No deposition is allowed above the maximum vertical limit
and no erosion is allowed below the minimum vertical limit", plus horizontal erosion and deposition
limits. Interpretation: a user cap on aggradation elevation (a geometric limit, not a physical
closure); the manual does not say what happens to the sediment mass that cannot deposit (NOT stated
in the sections read; possibly passed downstream).

**2d. Time step.** Sec. 6.1: "smaller time steps will produce more stable and more accurate results
... It is recommended that the time step be decreased until further decreases no longer significant
affect the final answer." The manual also notes (p. ~37) a Lax-Wendroff TVD option because results
"oscillate on discontinuities" (for the advection-diffusion concentration solver).

Silent: SRH-1D 4.0 manual has no statement on a channel filled to bank level, nor on stiffness from
a transport threshold (searched "fill", "dry", "bank", "floodplain", "threshold", "stab", "oscillat").


### 3. Deltares: D-Morphology (Delft3D FM suite, 1D/2D/3D) and D-Flow FM 1D2D

Sources: Deltares (2026) *D-Morphology, 1D/2D/3D, User Manual*, Version 2027.01, revision 81402,
3 December 2026 (marked DRAFT), https://content.oss.deltares.nl/delft3dfm1d2d/D-Morphology_User_Manual.pdf;
Deltares (2026) *D-Flow Flexible Mesh 1D2D User Manual*, Version 2027.01, rev. 81465,
https://content.oss.deltares.nl/delft3dfm1d2d/D-Flow_FM_User_Manual_1D2D.pdf. Text copies in the
session scratchpad (`.../scratchpad/dl/delft/dmor.txt`, `fm1d2d.txt`).

**3a. No channel/floodplain deposition partition in the 1D morphology documentation.** The D-Morphology
manual has 1D-only material on nodal point relations at bifurcations (Sec. 8.11) but nothing on how
bed change is spread across a compound 1D cross section, a channel filling to bank level, or a
movable-bed limit (searched "cross-section", "1D", "one-dimensional", "main channel", "floodplain",
"bank"). The D-Flow FM 1D2D manual (Sec. 2.3.2) lists "Coupling to D-Morphology (out of scope)" for
1D2D models and "transport processes (salinity, temperature, sediments, tracers) cannot be simulated
in 1D" (in that product). Negative result.

**3b. State-constraint ramps used as numerical regularizations (analogs, not channel-filling rules).**
- Fixed-layer proximity (Sec. 8.x, Eq. 8.80): bedload is multiplied by fFIXFAC = DPSED/THRESH, limited
  to [0,1], "a gradual reduction of the transport capacity over a certain sediment thickness indicated
  by THRESH". Default example THRESH = 0.05 m (Sec. A, example .mor). Source notes "a finite (although
  always less than the user-defined threshold) thickness of sediment is required at the bed if a
  non-zero magnitude of the bedload transport vector is required."
- Minimum depth for sediment computations SedThr: below it, no sediment computation in that cell.
- Dry-cell erosion ThetSD: erosion at a wet cell next to a dry bank is reassigned to the adjacent dry
  cells by fraction ThetSD, optionally ramped with depth, theta = min((h - SedThr)/(HMaxTH - SedThr), 1)
  ThetSD (Eq. 8.347). This is how a 2-D code lets banks retreat; it acts on erosion only.
- Depth at velocity points: changed from upwind copy to the minimum of adjacent depths because "this may
  introduce instabilities in the flow computation, especially near drying and flooding"; "This change
  significantly improves the smoothness of flooding dry cells."
- Keyword DzMax: "maximum bed level change per time step expressed as percentage of water depth"
  (default 0.05) in the keyword table; the manual body does not say how it is enforced (NOT stated in
  the text I searched).
Interpretation: Deltares' standard move at a state limit (sediment exhausted, depth to zero) is to ramp
the flux linearly to zero over a user thickness instead of switching it off. The same device applied to
bank height (a smooth taper of channel-only routing, or of the exchange, as bank height goes to a small
value) would give the Jacobian a continuous path into the filled state.

**3c. Morphological acceleration.** MorFac multiplies bed fluxes each step; "tests have shown that the
computations remain stable in moderately morphologically active situations even with MorFac-factors in
excess of 1 000." Not relevant to the threshold problem except as a reminder that Delft3D steps are
explicit in bed level and small.

Silent: no statement on threshold-induced stiffness or on channel filling.


### 4. SOBEK-RE / SOBEK-River (WL | Delft Hydraulics, now Deltares)

Source: WL | Delft Hydraulics (2007) *Morfologisch SOBEK model Rijn-Maasmonding*, report Q4239.00,
July 2007, for Rijkswaterstaat RIZA, Appendix F.7 "Routines voor aanpassing dwarsprofielen" (pp. F-3
to F-8, English text quoted from the SOBEK-RE source) and Appendix G "Numerical methods for morphology
in SOBEK-River" (pp. G-1 to G-3). URL: https://repository.tudelft.nl/file/File_a41773e8-2fb7-449d-8f46-f4422e11b630
(text copy `.../scratchpad/dl/sobek/a.txt`). This is a project report that reproduces the SOBEK-RE
module descriptions, not the official SOBEK-RE manual (official technical reference NOT READ; not
found online).

**4a. SOBEK-RE stops the run when a cross section aggrades past its schematized geometry.**
Source says: three user options to distribute bed change: "1. erosion and sedimentation is spread
equally over the sediment transporting width of the cross section; 2. erosion and sedimentation is
distributed proportional to a local reference depth across the cross section" (third option not
listed in the extract). Only levels "below or corresponding with the actual sediment transporting
width" move; the sediment-transporting width is user defined and is reduced to the flow width when
the flow is narrower (subroutine momlev). Then: "SOBEK verifies that all values of zi remain in
ascending order: it may occur that dz > (z_{k+1} - z_k). In that specific case the program terminates
the computation giving a message that the aggradation exceeds the maximum allowable aggradation of the
cross section." (stated for both options).
Interpretation: the same terminal outcome as HEC-RAS "channel filled": when deposition confined to the
transport width brings the channel bed up to the next (bank / floodplain) level of the tabulated
section, SOBEK-RE halts with an error rather than handling the transition. This is the closest
analog in an established code to FluvTree's bank height going to zero.

**4b. Bed-level scheme and the Froude-number switch.** Appendix G: naive central differences with
explicit Euler for Exner are "never stable"; SOBEK-River uses first-order upwinding of the transport
capacity, with the upwind direction set by the sign of the bed celerity from the de Vries (1969)
characteristic analysis: bed celerity positive for Fr < 1, negative for Fr > 1, and near Fr = 1 "the
disturbances in bed and water-surface cannot be separated". A central component is added with a flux
limiter "To prevent oscillations".
Interpretation: relevant to the hydraulic-jump case. Across a jump the direction of bed information
flips; a scheme that does not switch upwinding at Fr = 1 (or a quasi-steady standard-step model that
assumes a single direction) is outside the regime where the coupled problem is well behaved.
Near Fr = 1 the quasi-steady decoupling assumption fails (de Vries 1969, cited, NOT READ).

**4c. Related Deltares report (mixed sediment, tangential).** Chavarrias, V., and Ottevanger, W. (2021)
*Modelling morphodynamics in the presence of immobile sediment*, Deltares 11206793-014-ZWS-0002, v1.0,
https://open.rijkswaterstaat.nl/publish/pages/79174/modelling_morphodynamics_in_the_presence_of_immobile_sediment.pdf
(text copy `.../scratchpad/dl/sobek/immobile.txt`). Says "The active-layer model may be ill-posed
(Ribberink, 1987; Chavarrias et al., 2018). When the model becomes ill-posed, the set of equations does
not properly represent the physical processes and results should not be trusted." This ill-posedness
is about grain-size mixtures with immobile coarse fractions, not about the single-size threshold.
Interpretation: not the FluvTree mechanism (single grain size), but it is the main published case of
an immobility threshold making a 1-D morphodynamic system mathematically ill-posed.


### 5. MASCARET-COURLIS (EDF / openTELEMAC)

Source: openTELEMAC consortium, *COURLIS User Manual* (LaTeX sources on the main branch, read
2026-12-06), files `documentation/courlis/user/latex/theoretical_aspects.tex`, `prof_evol.tex`,
`numerical_parameters.tex`, from https://gitlab.pam-retd.fr/otm/telemac-mascaret (project id 75). Raw
URL pattern: https://gitlab.pam-retd.fr/otm/telemac-mascaret/-/raw/main/documentation/courlis/user/latex/<file>.
Local copies `.../scratchpad/dl/courlis/`. (The official compiled PDFs at opentelemac.org returned HTML
pages, not PDFs: dead end.)

**5a. Hydraulic jump: Courlis sets bed change to zero in a cell with supercritical inflow and
subcritical outflow.** Source says: Exner is solved by finite volumes with "an uncentered scheme
depending on the flow regime (Ung thesis)". The cell volume change is: downstream difference
-(dt/dx)(Qs_{i+1} - Qs_i) if both faces Fr < 1; upstream difference -(dt/dx)(Qs_i - Qs_{i-1}) if both
Fr > 1; centered -(dt/2dx)(Qs_{i+1} - Qs_{i-1}) for subcritical-in, supercritical-out; and
"0 if (Fr)_{i-1/2} > 1 and (Fr)_{i+1/2} < 1" (supercritical input, subcritical output, i.e. a jump).
Interpretation: Courlis deliberately freezes the bed at the jump cell because the bed-wave celerity
changes sign there (the two characteristics converge into the cell), so neither one-sided flux is
consistent. Note the default (subcritical) Courlis flux is downwind in Qs, following the de Vries
celerity sign argument (as SOBEK, 4b). This is a documented, if blunt, treatment of exactly the
"mobile bed below a hydraulic jump" case where FluvTree saw the channel fill within 0.02 yr.

**5b. Profile evolution: default deposition is FLAT (horizontal), which fills the channel first.**
Source says (prof_evol.tex, Option 1, default): "Evolution due to erosion is applied uniformely on all
points of the river bottom located under the free surface; Evolution due to deposition is applied
horizontally (at constant elevation)." Option 2: uniform erosion and uniform deposition within a
user-prescribed "width of erosion" between bank positions x^L, x^R, with the deposit "completed by
horizontal jonctions at x^L and x^R".
Interpretation: flat deposition is the HEC-6 $GR end state taken as the rule: it puts deposit into the
deepest part (the channel) first, so it accelerates channel filling relative to veneer. Courlis has no
bank-height state, so a filled channel is just a flat-bottomed section; the code does not have to
"handle" it. Nothing in the manual addresses the transition.

**5c. Coupling is weak (explicit), with clipping.** "The coupling between Courlis and Mascaret is
weak." Hydraulic and sediment steps alternate with user-chosen iteration counts n, p. Geometry
(planimetrage) is recomputed only when bed change exceeds an absolute clip (default 1e-5 m) or a
fraction of depth ("To start, a clipping value of 1% is recommended"). The local-slope option is
"highly recommended" because energy slope from the computed head "led to high bed instabilities caused
by the hydraulics computed by Mascaret, sometimes locally perturbed"; an upstream-only energy slope
"seems to be less mesh-sensitive".
Interpretation: two more instances of smoothing the hydraulic forcing to keep bedload (a steep power of
slope/stress) from amplifying local perturbations, the same purpose as HEC-6 Table 2-1 Scheme 1.

Silent: no statement on threshold-induced stiffness; no channel-filling handling (searched
"critical", "threshold", "stab", "deposit").


### 6. Parker's e-book (*1D Sediment Transport Morphodynamics with applications to Rivers and Turbidity Currents*) and its spreadsheets

Sources: Parker, G. (2004) e-book lecture files, Ch. 14 "1D Aggradation and Degradation of Rivers:
Normal Flow Assumption", Ch. 15 "Extension of 1D Model to Include Bank Erosion and Floodplain
Deposition", Ch. 20 "Aggradation and Degradation of Rivers: Backwater Formulation".
URLs: http://hydrolab.illinois.edu/people/parkerg/_private/e-bookPowerPoint/RTe-bookCh15AgDegBankFloodplain.ppt
(likewise Ch14AgDegNormal, Ch20AgDegBackwater); index http://hydrolab.illinois.edu/people/parkerg/morphodynamics_e-book.htm.
Converted to text in `.../scratchpad/dl/parker/`.

**6a. Aggradation is spread over the floodplain width, which removes bank height as a degree of
freedom.** Ch. 15, slide 12, "Exner equation for aggradation with channel shift": "Assume that bed
material load is transported within a channel of constant width B, but is deposited across the width
of the floodplain Bf", giving (1 - lambda_p) d(eta)/dt = -(Omega B / Bf) d(q_t)/dx with Omega the
sinuosity, "(e.g. Parker et al., 1998; Cui et al. 1998). The relation applies for d(eta)/dt > 0."
"Floodplain deposition suppresses but does not stop channel aggradation." Physical basis (slides 8-11):
on the Kosi fan and the Missouri above Lake Sakakawea, "Aggradation gradually fills the entire width of
the floodplain through gradual channel migration and sudden channel avulsion"; "In the long term,
then, the depositional width is the width of the fan, not the width of the river bed."
The degradational counterpart (slides 4-7) adds sidewall supply from a bank of slope Ss.
Interpretation: this is the reduced-complexity standard for long-profile models. Channel and floodplain
aggrade together; bank height is fixed by construction. It cannot fill a channel to zero bank height
because the channel bed and floodplain are not separate unknowns during aggradation. The physical
justification (migration and avulsion re-cut a channel while the valley fills) is the process a
held-width, held-position channel omits.

**6b. Explicit stiffness statement near the threshold of motion.** Ch. 20, slides 6-10 (linearized
backwater-Exner problem): the perturbation equations contain a coefficient N_h, "where N_h is an
order-one constant (except right near the threshold of motion)". With load relation
q_t* = alpha_t (phi_s tau* - tau_c*)^n_t (the spreadsheet code, Ch. 20 line `qstarx = alt * (fis * taux - tausc) ^ nt`),
the expression shown is N_h = 2 n_t / (1 - tau_c*/(phi_s tau_o*)) (my reading of a garbled
equation image; the form is consistent with the slide's text). The bed-wave celerity is
c = N_h / (1 - Fr_o^2) (dimensionless), "propagate downstream (c > 0) for subcritical flow and upstream
(c < 0) for supercritical flow".
Interpretation: this is the cleanest documented statement found that the morphodynamic wave speed and
diffusivity scale as 1/(1 - tau_c*/tau*), i.e. diverge as the base state approaches threshold, and
also diverge as Fr -> 1. Both singularities match the two FluvTree failure sites: the sub-threshold
channel (tau* near tau_c* at 1.2 tau_c* set-up) and below the hydraulic jump (Fr near 1). Any
explicit or implicit step sized for the order-one regime is far too long there.

**6c. Practical numerics.** Ch. 14 slide 34: "The calculation becomes unstable, and the program crashes
if the time step dt is too long ... Acceptable values of M and dt can be found by trial and error."
Ch. 20: "With a backwater formulation problem is not purely diffusional and a value of a_u greater than
0.5 (upwinding) may be necessary for numerical stability"; "A value of au > 0.5 is recommended";
"If the downstream water surface elevation is set to a value that is so low that the outflow is
Froude-supercritical the calculation will fail ... such a treatment requires the abandonment of the
quasi-steady approximation of Chapter 13."


### 7. MAST-1D (Lauer, Viparelli and Piegay 2016; MAST-1D-2.0 code): channel-floodplain exchange with an avulsion rule at small bank height

Sources:
- Code (primary, read): MAST-1D-2.0, https://github.com/MAST-1D/MAST-1D-2.0, last commit
  08e65d54ba5fd42aa34471393676b8b14f30a779 (2022-01-21). Files read: `MAST_1D/clsNode.py`
  (`NormalChannelDepthAndDischarge`, `Avulsion`, `ExnerBed`, `UpdateGeometricParameters`),
  `MAST_1D/clsReach.py` (lines ~1185-1200). Copies in `.../scratchpad/dl/mast/`.
- Paper: Lauer, J. W., Viparelli, E., and Piegay, H. (2016) Morphodynamics and sediment tracers in 1-D
  (MAST-1D): 1-D sediment transport that includes exchange with an off-channel sediment reservoir,
  *Advances in Water Resources* 93, 135-149, doi:10.1016/j.advwatres.2016.01.012. NOT READ (HAL copy
  halshs-01279246 blocked by bot protection; publisher paywalled). Bibliographic details from search
  result only.

**7a. Bank height is a state; when it falls below a threshold the code avulses.** Source says (docstring
of `clsNode.Avulsion`, "Katie added this method"): "When the channel elevation approaches that of the
bank (how close is a user-defined threshold), the uppermost substrate layer will be incorporated back
into the floodplain. The active layer will also join the Floodplain reservoir. The bed elevation
(etabav) will be adjusted so that it is lowered by an increment of 1 substrate spacing. If this occurs
repeatedly in a given node, it should simulate valley filling, like that of a delta." Trigger:
`if self.Floodplain.L-self.ActiveLayer.L < threshold:`. Mass is conserved by moving the top substrate
slice into the floodplain reservoir and lowering `etabav` by its thickness; a fraction `exchange` of the
active layer and floodplain grain-size distributions are swapped. Code comment: "It is assumed that no
extra floodplain material enters the load when the avulsion occurs. This is not perfect because the
floodplain height increases more than the bed elevation decreases." Called once per time step, after
the reservoir update, in `clsReach` (`if Node.Canyon == False: Node.Avulsion(AvulsionThreshold,
SubstrateSpacing, AvulsionExchange)`).
In the hydraulics, bank height `Floodplain.L - ActiveLayer.L` is the depth above which flow spills onto
the floodplain (`NormalChannelDepthAndDischarge`: channel-only Manning/Chezy if HcGuess < bank height,
otherwise compound-section Newton iteration).
Interpretation: MAST-1D is the one model found whose state and closure are like FluvTree's (channel bed
and floodplain as separate reservoirs, compound-section flow partition, exchange between them) and it
meets the same terminal state. Its answer is a discrete, mass-conserving reset between time steps: when
the channel has nearly filled, re-cut it by one layer thickness and put that sediment on the floodplain.
Physically this stands for avulsion or channel relocation. It is explicit and event-like, not part of
a Newton system.

**7b. Bedload Exner in the channel only, width Bc.** `ExnerBed`: DeltaEtaB = NetQsIn / dxc / Bc /
(1 - lambdap). Floodplain gains sediment by point-bar deposition from lateral migration (rate cbank)
and overbank deposition of suspended load (Rouse fraction above floodplain level), not by spreading
channel bedload.


### 8. DHI MIKE+ Rivers sediment transport (successor documentation to MIKE 11 ST)

Source: DHI (2026) *MIKE+ Documentation (2026)*, Rivers > Sediment Transport > "Bed Parameters" and
"General Parameters", https://docs.mike-plus.dhigroup.com/en/2026/Rivers/SedimentTransport/Bed_parameters/
and .../General_Parameters/ (text copies `.../scratchpad/dl/mike/`). The classic MIKE 11 Reference
Manual (ST module) itself: NOT READ (no public copy found; only Scribd mirrors).

**8a. Three bed-update distributions.** Source says: "Horizontal distribution: sediments rest on the
cross-section's bottom with a flat sediment surface. Primarily for use in cross sections with a fixed
underlying bed"; "Uniform distribution: erosion and deposition are evenly distributed along the cross
section"; "Proportional to depth: erosion and deposition are proportional to water depth. This method
uses the Floodplain level definition, specified in the cross sections ... Primarily for use in cross
sections with floodplain to exclude the floodplain from sediment transport calculation."
Note: "The morphological update affects the flow area, flow width and hydraulic radius values used in
the hydrodynamic simulation, but it does not directly update the geometry of the physical cross
sections."

**8b. Erosion limiter for stability.** "Maximum concentration allowed due to erosion ... limits the
erosion that can take place during a morphological time-step ... The maximum concentration allowed due
to erosion parameter is critical for morphological stability, but should be used with caution, as very
low limits will suppress physics." Also: transport "is a highly non-linear function of the flow
velocity ... proportional to the velocity raised to the power from 3 to 5."

Silent: nothing on channel filling or on the threshold of motion as a numerical issue.


### 9. CAESAR / CAESAR-Lisflood (reduced-complexity; for the time-step rule only)

Source: Van De Wiel, M. J., Coulthard, T. J., Macklin, M. G., and Lewin, J. (2007) Embedding reach-scale
fluvial dynamics within the CAESAR cellular automaton landscape evolution model, *Geomorphology* 90,
283-301, Sec. 2.3, Eq. 4 (local PDF `~/Dropbox/references/Van De Wiel et al. - 2007 - Embedding
reach-scale fluvial dynamics within the CAESAR cellular automaton landscape evolution model.pdf`).
Source says: "The model uses variable length time steps for each iteration, such that the maximal
calculated rate of entrainment, qmax, results in a maximal allowed elevation change, dZmax (default:
dZmax = 0.1 Lh, where Lh denotes the thickness of the sediment layers)", dt = dZmax dx^2 / qmax; "This
measure assures that the model operates at high temporal resolution (i.e. sub-second) during periods
of intense geomorphological change". Interpretation: the same adaptive rule FluvTree's sub-stepping
implements; CAESAR has no channel/floodplain split, so it never meets a filled-channel terminal state.
Coulthard et al. (2013, local PDF) checked for channel-filling statements: none found.

### 10. HEC-RAS bed-change tolerances (addendum to 1e)

Source: HEC-RAS 1D Sediment User's Manual (web), "Sediment Computational Options" (local
`...__sediment-computation-options-and-tolerances__sediment-computational-options.txt`). "Minimum Bed
Change Before Updating Cross Sections ... The default is 0.02 feet"; "Modeling Note: Min Bed Change and
Stability. The hydraulic and bed change thresholds are legacy features. They do not often improve run
times dramatically and can introduce instabilities, particularly in simplified channels." Volume Change
Method: mass remainders "carries ... over into the next time step".

## Synthesis

### Which codes face the filled-channel state, and what they do

| Code | Channel and floodplain separate? | What happens when the channel fills | Source status |
|---|---|---|---|
| HEC-RAS (6.x/7.0) | Yes (movable bed limits, bank stations) | Runtime error "No flow in channel ... (channel may have overfilled with sediment)": "the model will stop"; also "Unrealistic Vertical Adjustment". Remedies: allow deposition outside movable-bed limits, smaller computation increment, change load or capacity, move bank stations | Read |
| HEC-6 | Yes | Default deposits on all wetted area, so filling is slowed; no explicit handling | Read |
| SOBEK-RE | Yes (sediment-transporting width inside tabulated section) | "the program terminates the computation giving a message that the aggradation exceeds the maximum allowable aggradation of the cross section" | Read (via 2007 WL report quoting source) |
| SRH-1D 4.0 | Partly (floodplain points move vertically) | Deposits on all wetted points; user ceiling "No deposition is allowed above the maximum vertical limit"; no statement on filling | Read |
| MASCARET-COURLIS | No bank state | Default flat deposition fills the low part first; filled channel is just a flat section; nothing documented | Read |
| MIKE+ (MIKE 11 lineage) | Optional floodplain level | "Proportional to depth" excludes the floodplain; nothing on filling | Read (MIKE 11 manual NOT READ) |
| D-Morphology 1D | No compound-section partition documented | Nothing documented | Read |
| MAST-1D | Yes (floodplain reservoir, bank height = Floodplain.L - ActiveLayer.L) | Avulsion: when bank height < user threshold, re-cut channel by one substrate layer, move that sediment to the floodplain | Code read (paper NOT READ) |
| Parker e-book models | Channel width B, depositional width Bf | Aggradation spread over Bf (with sinuosity); bank height fixed by construction | Read |

Interpretation: every code that carries the channel and the floodplain as separate geometry and confines
bedload deposition to the channel meets this state, and the two that say what happens (HEC-RAS and
SOBEK-RE) stop with an error. None documents a numerical treatment that carries a run through the
transition. This supports Andy's view that the infill feedback is generic to the class rather than a
FluvTree bug.

### Threshold stiffness: what the codes and texts say

Only one source read states it: Parker's e-book Ch. 20 (6b): the linearized morphodynamic coefficient
N_h is "an order-one constant (except right near the threshold of motion)", with the form
2 n_t / (1 - tau_c*/(phi_s tau*)), and the bed celerity carries an additional 1/(1 - Fr^2). The
industrial manuals treat the related symptoms only as time-step and smoothing advice (HEC-6 10% depth
rule and Scheme 1 smoothing; HEC-RAS computation increment; Deltares DzMax and THRESH ramps; Courlis
local-slope and upstream energy slope; MIKE erosion-concentration cap). No manual read recommends
smoothing the threshold of motion itself. The mixed-sediment ill-posedness literature (Chavarrias et al.
2018, via the Deltares 2021 report) is a different mechanism.

### Approaches ranked for transfer to an implicit, coupled, held-width solver (my assessment)

1. **Send the sub-threshold surplus to the floodplain (deposit across the wetted or valley width).**
   HEC-6 default, HEC-RAS option (b) and its documented remedy for "channel filled", Parker's
   (Omega B / Bf) aggradation. In FluvTree terms, an exchange term that moves deposition from channel to
   floodplain as overbank flow grows, so channel and floodplain aggrade together and bank height stops
   shrinking. Reason for rank: it removes the positive feedback at its cause, it is a smooth algebraic
   change to the Exner and exchange equations (no events, Jacobian stays continuous), and it has the
   best documentary support. Cost: HEC warns it over-predicts floodplain deposition of coarse sediment.
2. **A smooth taper as bank height approaches zero (Deltares fixed-layer-style ramp).** Multiply
   channel-only deposition (or the channel share of the exchange) by min(1, bank height / h_ramp) and
   let the remainder go to the common veneer. Reason: it keeps the filled state admissible and
   differentiable, which is what Newton needs; Deltares uses this exact device for exhausted sediment
   (THRESH) and wet/dry (ThetSD ramp). Cost: h_ramp is a new parameter (Andy's call).
3. **Non-equilibrium (adaptation-length) transport, SRH-1D style.** dQs/dx = (Qcap - Qs) / L with
   L = b_L h. Reason: replaces the step drop of capacity at the threshold with an exponential decay over
   L, removing the discontinuity that makes deposition pile into one node; implicit-friendly (one more
   unknown or an analytic relation per node). Cost: it spreads, but does not stop, filling when the
   reach stays sub-threshold; b_L is a calibration constant.
4. **Regime-aware Exner flux at a hydraulic jump (Courlis, SOBEK).** Switch the Exner upwinding with
   the sign of the bed celerity (Fr < 1 vs Fr > 1) and, as Courlis does, freeze or treat specially the
   cell with supercritical inflow and subcritical outflow. Reason: directly targets the 0.02-yr fill
   below the jump; Parker notes supercritical outflow "requires the abandonment of the quasi-steady
   approximation". Cost: Courlis's zero-change rule is blunt and non-conservative in spirit.
5. **Discrete avulsion / re-cut event (MAST-1D).** When bank height < threshold, reset between steps:
   lower the channel bed by a set depth and put that sediment on the floodplain. Reason: physically
   motivated and mass conserving, and it stops the infinite sub-stepping. Ranked lower because it is an
   event outside the Newton system (a discontinuity in time) and introduces two parameters.
6. **Detect and stop with a clear message (HEC-RAS, SOBEK-RE).** The established default. Better than
   thousands of sub-steps, but it is not a treatment.
7. **Step-size limits alone (10% of depth, DzMax 5%, CAESAR dZmax).** Universal, but they do not
   change the terminal state; they are what FluvTree already does.

## What I could not find or read

- BASEMENT / BASEchain manuals: documentation page requires login; NOT READ.
- CCHE1D technical manual (Wu and Vieira 2002) and Wu (2007) *Computational River Dynamics*: candidate
  PDFs returned HTML; NOT READ.
- GSTARS3/4 manuals (Yang and Simoes): no public copy found at USBR; NOT READ.
- FLUVIAL-12 (Chang) and BRI-STARS (Molinas): not searched beyond the GSTARS search; NOT READ.
- MIKE 11 Reference Manual (ST): NOT READ (MIKE+ 2026 docs read instead).
- Official SOBEK-RE technical reference: NOT FOUND (quoted routines via the 2007 WL report).
- Telemac GAIA/Sisyphe (2-D): not checked; Courlis (the 1-D Telemac-Mascaret sediment code) read.
- Lauer, Viparelli and Piegay (2016) paper: NOT READ (code read instead).
- de Vries (1969), Jansen et al. (1979), Holly and Rahuel (1990), Cui et al. (1998): cited by sources
  read, themselves NOT READ.

## Sources checked (including dead ends)

- OPENED: HEC-RAS 5.0 Hydraulic Reference Manual (local txt), Ch. 13 bed change, limiters, time steps.
- OPENED: HEC-RAS 5.0 User's Manual (local txt), Ch. 17 bed-change options and runtime errors.
- OPENED: HEC-6 User's Manual CPD-6 (local txt), Secs. 1.4-1.6, 2.1-2.3.5, 3.7.3.
- OPENED: HEC-RAS 1D Sediment web manual pages (local confluence txt): common error messages,
  four bed-change permutations, floodplain distribution and mass-partition methods.
- OPENED: SRH-1D 4.0 User's Manual (Greimann and Huang 2018), from the official v4.0.1 package zip.
- OPENED: Deltares D-Morphology User Manual v2027.01 draft; D-Flow FM 1D2D User Manual v2027.01 (scope sections, compound section hydraulics).
- DEAD END: content.oss.deltares.nl/delft3d/manuals/Delft3D-FLOW_User_Manual.pdf returned an HTML stub (196 bytes).
- OPENED: WL Delft Hydraulics (2007) Q4239.00 SOBEK Rijn-Maasmonding report, App. F.7 and G (SOBEK-RE cross-section update routines quoted from source).
- OPENED: Chavarrias and Ottevanger (2021) Deltares immobile-sediment report (ill-posedness section).
- NOT FOUND: official SOBEK-RE technical reference manual online.
- OPENED: COURLIS user manual LaTeX sources (openTELEMAC GitLab main): theoretical_aspects, prof_evol, numerical_parameters.
- DEAD END: opentelemac.org/downloads/MANUALS/COURLIS/*.pdf (HTML pages returned).
- NOT READ: BASEMENT/BASEchain manuals: basement.ethz.ch documentation page requires login; no public PDF found by search.
- OPENED: Parker (2004) e-book lecture files Ch. 14, 15, 20 (converted .ppt).
- NOT FOUND locally: Parker e-book other chapters (only Ch. 5 in ~/Dropbox/Courses).
- DEAD END: DTIC ADA582752 and core.ac.uk 76945765 (CCHE1D/Wu candidates) returned HTML, not PDFs.
- OPENED: MAST-1D-2.0 source on GitHub (clsNode.py, clsReach.py).
- NOT READ: Lauer, Viparelli and Piegay (2016) paper itself (HAL blocked by bot check, publisher paywall).
- OPENED: MIKE+ 2026 online docs, Rivers Sediment Transport Bed Parameters and General Parameters.
- NOT READ: MIKE 11 Reference Manual (ST); only Scribd copies surfaced.
- OPENED: Van De Wiel et al. (2007) and Coulthard et al. (2013) local PDFs (CAESAR time-step rule; no channel-filling text).
- OPENED: HEC-RAS web manual, Sediment Computational Options.
- DEAD END: USBR GSTARS pages (no manual links); HAL halshs-01279246 (bot protection).

