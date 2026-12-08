STATUS: COMPLETE

# Sediment in a backwater reach: Delft3D / D-Flow FM / SOBEK and HEC-RAS / HEC-6

Question: how do the Deltares codes and the HEC codes move sediment through a backwater reach (M1 profile, river
entering standing water, prograding delta front)? Builds on morphodynamic-codes.md, grid-arrangement.md,
gvf-numerics.md and docs/analysis-existing-codes/{hec-ras.md, delft3d-sobek.md}; those are cited as [EC: file, item]
and not redone.

Tags: READ = read in the source itself; SECONDARY = abstract or another's account; UNVERIFIED = my own knowledge,
not checked. Source tags (D3D4-UM, DMOR-UM, FM-TRM, F1D-TRM, HEC TR/UM, HEC6-UM, ...) are defined in
backwater-sediment-delft-hecras-sources.md.

## Findings log (appended in the order found)

### Part A. Delft3D 4 and D-Flow FM / D-Morphology (shared morphology library)

Printed page numbers. D3D4-UM is version 4.07.03 (Ch. 11 "Sediment transport and morphology"); DMOR-UM is
version 2027.01 (Ch. 8, same text renumbered). Where the two agree only D3D4-UM is cited.

**A1. Flux at a face (point 1). READ.** Already in [EC: delft3d-sobek.md, F2, F3]; restated with the section
numbers of D3D4-UM. Sect. 11.4 opening (p. 333): "first, the magnitude and direction of the bedload transport at
the cell centres is computed using the transport formula selected [...], subsequently the transport rates at the
cell interfaces are determined, corrected for bed-slope effect and upwind bed composition and sediment
availability." Sect. 11.4.6 (p. 337): "By default, we use a simple "upwind" numerical scheme to set the bedload
transport components at the velocity points as this ensures that the bed will remain stable. [...] It is possible
to switch from upwind to central approach by setting the UpwindBedload keyword in the morphology input file to
false; although the central approach is more accurate, it is less stable (less damping)." So capacity, depth,
velocity and shear stress all belong to the upwind CELL; nothing is evaluated at the face for transport. In
D-Flow FM 1-D, a link where the two neighbors' transports point opposite ways takes the mean [EC: F3,
`fm_upwbed.f90`].

**A2. Engelund-Hansen in Delft is a "total transport" formula that can be split into a bed part and a relaxed
suspended part (points 1, 2, 4). READ.** D3D4-UM Sect. 11.5.4 (p. 355), Eq. 11.214:
S = Sb + Ss,eq = 0.05 alpha q^5 / (sqrt(g) C^3 Delta^2 D50), "q magnitude of flow velocity", "C Chezy friction
coefficient". "The transport rate is imposed as bedload transport due to currents Sbc. The following formula
specific parameters have to be specified [...]: calibration coefficient alpha and suspended load fraction rsus.
The latter parameter splits the total transport capacity S into a bedload transport capacity Sb and a suspended
load transport capacity Ss,eq as Sb = (1 - rss) S, Ss,eq = rss S" (Eqs. 11.215, 11.216; DMOR-UM Sect. 8.5.4,
p. 74, identical). Table 8.1 of DMOR-UM (p. 60) lists Engelund-Hansen as "Total transport", waves "No". The
driver is the cell-center depth-averaged velocity magnitude and Chezy C (the tau = rho g U^2/C^2 style), not an
energy slope. [Whether rsus has an effect only for a "sand" fraction (advection-diffusion solved) and not for a
"bedload" fraction: UNVERIFIED; DMOR-UM Ch. 2 (p. 3) says "The advection-diffusion equation is solved to determine
the suspended transport due to currents for "sand" and "mud" fractions" and is "not solved" for "bedload"
fractions.]

**A3. Non-equilibrium suspended load: Galappatti relaxation (point 2). READ.** D3D4-UM Sect. 11.3.5 (p. 332), "In 2D
the entrainment and deposition terms [...] change into a relaxation towards an equilibrium concentration",
Eq. 11.70: S = (c_eq - c)/T, with "T relaxation time scale [s] given by the ratio of the settling velocity ws over
the water depth h, times a dimensionless time scale T~", Eq. 11.71: T = (h/ws) T~. "Unless noted otherwise, the
dimensionless relaxation time scale T~ is based on the work of Galappatti (1983)", Eq. 11.72, a polynomial in
u~ = u*/U and x~ = ws/u*. (A transcription of Eq. 11.72 from the pdf text is uncertain; take it from the manual
page if needed.) In 3-D, entrainment and deposition are fluxes at the Van Rijn reference height a (Sect. 11.3.4).
Bed load, in contrast: DMOR-UM Sect. 8.1.2 "Assumptions" (pp. 27-28): "Bedload adjusts instantaneously to the
local transport capacity conditions." So in Delft a pure bed-load or total-load run (EH with rsus = 0, or a
"bedload" fraction) has NO adaptation length: like FluvTree it is at capacity everywhere, and the backwater
deposit is set by the face divergence of upwinded cell capacities. Only the suspended part lags, over a distance
of order U T = U h T~/ws (my reading of Eq. 11.71; not stated as a length in the manual).

**A4. Bed-slope effect on bed-load magnitude and direction (point 3). READ.** D3D4-UM Sect. 11.4.7 (pp. 337-339).
"The longitudinal bed slope results in a change in the sediment transport rate", S'b = alpha_s S''b (Eq. 11.81).
Option 2, "Bagnold (1966) for longitudinal slope and Ikeda (1982, 1988) as presented by Van Rijn (1993) for
transverse slopes. This is the default option for the bedload transport of all sediment transport formulae",
Eq. 11.84: alpha_s = 1 + alpha_bs ( tan(phi) / ( cos(atan(dz/ds)) (tan(phi) + dz/ds) ) - 1 ), "where alpha_bs is a
user-defined tuning parameter, ALFABS keyword in the morphology input file (default = 1.0)". Transverse:
Sb,n = |S'b| alpha_bn (ub,cr/|ub|) dzb/dn, "ALFABN (default = 1.5)" (Eq. 11.85). Option 3, "Koch and Flokstra
(1980) as extended by Talmon et al. (1995)": alpha_s = 1 - alpha_bs dz/ds (Eq. 11.90), direction by f(theta) =
Ash theta^Bsh (Di/H)^Csh (Di/Dm)^Dsh (Eq. 11.92). Option 4, Parker and Andrews (1985). Longitudinal slope
(Eq. 11.94) is built from the slopes at the velocity points dz(u)/dx, dz(v)/dy, and capped,
(dzb/ds)max = 0.9 tan(phi), "phi internal angle of friction of bed material (assumed to be 30 deg)" (Eq. 11.95).
Sign: "zb is the depth down to the bed [...] (positive down), a downward bed slope returns a positive value", so a
downslope bed increases bed load. Because the transport is a total-load "bedload" Sbc for EH, the slope factor
acts on the whole EH load in a 1-D/2-D bed-load run (by Sect. 11.4.7: "default option for the bedload transport
of all sediment transport formulae"). The manual does NOT state a purpose such as damping bed oscillations or
smoothing fronts in these sections (searched Sect. 11.4.7 and 8.4.7; not found). The physical effect of the
longitudinal term is a diffusion of bed elevation (my interpretation, see Part D).

**A5. Morphological update, coupling, MorFac (point 3). READ.** D3D4-UM Sect. 11.7 (pp. 374-379): "The elevation of
the bed is updated at each computational time-step"; "the equations for the hydrodynamics [...], the suspended
sediment [...] and the bed updating are decoupled into three separate solve steps [...] As the celerities of the
equations become closer, the interactions become stronger and the errors due to decoupling increase." Exner,
Eq. 11.345: dzb/dt + (alpha_MF/(1-p)) sum_i (1/rho_s,i)(d sb,c,x,i/dx + d sb,c,y,i/dy) = 0. "The new bed levels
are initially updated at the cell centres; the effective bed level at the cell interfaces [...] are derived from
the cell centre levels as specified by DpuOpt." MorFac: "simply multiplying the erosion and deposition fluxes from
the bed to the flow and vice-versa by the MorFac-factor"; "tests have shown that the computations remain stable in
moderately morphologically active situations even with MorFac-factors in excess of 1 000"; "Verify [...] by
varying it (e.g. reducing it by a factor of 2)". For rivers, "the morphological factor should be interpreted as a
speed-up factor [...] Effectively, it means that the morphological development is simulated using a, for instance
10 times, larger time step than the hydrodynamics". No explicit stability criterion (bed Courant number) is given
in Sect. 11.7. D-Flow FM caps the bed change per step by `DzbDtMax` (default 0.1 m) [EC: delft3d-sobek.md, F3, F4].

**A6. Explicit bed smoothing (point 3). READ.** D3D4-UM Sect. 11.8.1 (p. 380), ThetSD: redistribution of a wet
cell's erosion to adjacent dry cells (quoted in [EC: F2]); relevant only to banks and beaches. Sect. 11.8.3
(p. 381) wet-slope avalanching: "applied exclusively to submerged (wet) bed slopes", "the user must specify the
parameters wetslope and avaltime"; the flux is that of the dune-slumping scheme, Eq. 11.349,
Phi* = (A1 A2/(A1 + A2)) (zb,2 - zb,1 + Smax (dz/dn)/S) dx, relaxed Phi = Phi*/(Taval max(morfac,1)) (Eq. 11.350):
when the slope between two cells exceeds `wetslope`, a bed-load flux is added to bring it back to the critical
slope. This is the only device in the manual that acts on a steep foreset as such; it is a slope limiter, active
only above a user critical slope. No general numerical diffusion of the bed was found in Ch. 11.

**A7. Stated limit of the split (point 3). READ.** DMOR-UM Sect. 8.1.2 "Assumptions" (p. 27): "The flow and
morphology equations are solved sequentially per time-step. Such a decoupled approach is acceptable if the
morphological celerities (bed and composition) are much smaller than the flow celerities. This is invalid for
transcritical regime (Fr >~ 0.7). When using a morphological factor, you bring these celerities effectively closer
to each other; this puts an upper bound on the morphological factor that can be used." (No numeric bound given.)

**A8. Numerical-aspects chapter (point 1). READ.** D3D4-UM Ch. 12 ("Numerical aspects", pp. 405 on) has no
morphology section (search of the chapter for "sediment", "morpho", "bed level": one hit, a list item). Suspended
sediment is advected with the scalar transport solver, Sect. 12.6: conservative finite volume, demands include
"monotonicity (positive solution)"; options "Van Leer-2" (Sect. 12.6.1.1) and "Implicit upwind" (Sect. 12.6.1.2,
Eq. 12.22: "It is a first order upwind scheme").

**A9. SOBEK lineage, where it differs (points 1, 2, 4, 6).**
- SOBEK-RE (1990s, source in the Deltares repository, `src/utils_gpl/flow1d_implicit/morpho/src/`): transport is
  computed "in every gridpoint of the main section"; the half-point flux is upwind plus a flux-limited
  Lax-Wendroff correction that falls back to upwind at extrema; per-grid-point "sediment transporting width";
  bed change spread equally over the transport width or proportional to local depth; floodplain levels do not
  move [EC: delft3d-sobek.md, F6, F7]. READ (EC). New here: Engelund-Hansen routine `SETFEH.f90` header, "Calculate
  the sediment transport according to Engelund & Hansen [Doc. S-FO-002.2KV / Eq. 2.8]", inputs "chezy", "d50",
  "velo velocity (without sign)": velocity and Chezy at the grid point drive it, not an energy slope. READ (code
  header). A grep of the 74 `morpho` files for "adapt", "relax", "lag" found only cross-section "adapt" routines
  and a relaxation of discharge: no non-equilibrium (adaptation-length) transport in SOBEK-RE. READ (grep;
  absence, not a statement).
- SOBEK 3 / D-Flow 1D flow module (F1D-TRM Sect. 1.2.3 "Sediment transport capacity", p. 97): an indicator
  capacity by Frijlink or Van Rijn, with Frijlink driven by an energy slope over a branch segment,
  "SE = (Delta(h + u^2/2g))/Delta x" (Eq. 1.221, reconstructed from the extracted text; check on the page). "The
  sediment transport capacity computed with these formulas is always positive. To give an indication of the
  direction [...] the result is multiplied by the sign of the velocity." "the parameters [...] like grain
  diameters, are constant over the whole network". This is a diagnostic in the flow module; morphology in SOBEK 3
  runs through the Delft3D library [EC: F8]. READ.
- SOBEK 2 cross-section input has a "sw sediment transport width [...] Only important for module
  sediment/morphology" beside main and floodplain widths (SOBEK2-UM Sect. D.6.3 "Tabulated cross section", p. 756 of 911).
  READ.

### Part B. HEC-RAS 1-D sediment and HEC-6

HEC-RAS pages are the Confluence pages of the 1D Sediment Transport Technical Reference Manual (TR) and User's
Manual (UM), base URL `https://www.hec.usace.army.mil/confluence/rasdocs/rassed1d/`, cached 2026-11-28; the path
after the manual name is given.

**B1. Control volume and flux (point 1). READ.** Restated from [EC: hec-ras.md, Problem 2]: one control volume per
cross section, "from the midpoint between the cross section and the next one upstream to the same midpoint
downstream"; capacity of the section is the load that leaves it; supply is the load leaving the upstream control
volume (first-order upwind; capacity, depth, velocity and shear all of the section itself). TR
`sediment-continuity`: "If capacity is greater than supply, HEC-RAS satisfies the deficit by eroding bed sediments.
If supply exceeds capacity, HEC-RAS deposits the sediment surplus." The surplus or deficit then passes three
limiters (B2) before it becomes bed change: TR `continuity-limiters`: "HEC-RAS applies some physical constraints to
the continuity equation, checking if computed deficit or surplus can actually erode or deposit. HEC-RAS models
these constraints with three basic limiters: a temporal deposition limiter, a temporal erosion limiter, and the
sorting and armoring algorithms".

**B2. Temporal limiters: HEC-RAS's only non-equilibrium device (point 2). READ.**
- Deposition, TR `continuity-limiters/temporal-deposition-limiter`: "By comparing the vertical distance a particle
  has to travel to reach the bed surface and the vertical distance a particle can travels in a time step (fall
  velocity * time), HEC-RAS computes the percentage of a sediment surplus can actually deposit in a given control
  volume in a given time step", C_d = V_s(i) Delta t / D_e(i), "If the time and fall velocity are sufficient for the
  grain class to fall the entire effective depth [...] all of the surplus sediment deposits." The effective depth
  (TR `.../effective-transporting-depth`), after Toffaleti's zones: grain classes finer than fine sand over the
  whole column; "fine sand over the middle, lower, and bed zone which compose the lower 40% of the water column.
  All coarser particles (>=Medium Sand) transport relatively close to the bed, in the lower zone and bed zone, the
  deepest 9% of the water column." Stated limits: the algorithm "mixes the transporting zone fully at the
  beginning of each time step, retaining no memory of how far material settled in the previous time step".
  Note that the limiter is a fraction per TIME step, not per length: the surplus not deposited stays in the load
  and passes on to the next control volume.
- Erosion, TR `continuity-limiters/temporal-erosion-limiter`: "HEC-RAS adopted its erosion limitation equation from
  HEC 6. It is similar to 'Characteristic Flow Length' principles, but predates them. The governing assumption,
  based on undocumented flume experiments, is that an unarmored reach requires thirty times the water depth for
  erosion to fulfill the capacity." C_e = 1.368 - exp(-L/(30 D)), "D is flow depth, and L is length of control
  volume", "HEC-RAS multiplies the sediment deficit by this entrainment coefficient"; "If the length exceeds the
  flow depth by thirty times or more, the entrainment coefficient goes to one [...] the program will always allow at
  least 36.8% of the deficit to erode."
- Neither limiter is described as a stability device; both are described as physical. No adaptation-length
  (Wu-type) non-equilibrium transport was found in the 1-D TR pages (search of the cached TR for "adaptation",
  "non-equilibrium": see source log). [The 2-D HEC-RAS sediment model's non-equilibrium formulation: not read.]

**B3. Sorting and armoring (point 1, as a third limiter). READ.** TR `continuity-limiters/sorting-and-armoring`:
"All three algorithms divide the bed into an active layer and an inactive layer [...] HEC-RAS computes transport
capacity based on the gradation of the active layer, not the entire bed." Thomas (Exner 5), TR
`.../thomas-mixing-method-exner-5`: "the default sorting and armoring method in HEC-RAS. This is a three-layer bed
mixing algorithm, which was designed to account for the influences of static armoring", "the default method in
HEC-6"; the active layer is set each step from an equilibrium depth, combining Manning, Strickler
(n = d^(1/6)/29.3) and Einstein's transport intensity Psi = ((rho_s - rho_w)/rho_w) d/(D S_f), "particle erosion
when the transportability >= 30" (sic; the page's text). Active Layer method, TR `.../active-layer-mixing-method`:
depositional exchange to the inactive layer "30% active layer material and 70% depositional material" after
Toro-Escobar et al. (1996). For a single-size sand these limit nothing (my reading: with one grain class the
prorating factor is 1).

**B4. Time stepping and coupling (point 3). READ.** TR `quasi-unsteady-flow`: Flow Duration, Computational
Increment ("the primary quasi-unsteady hydraulic and sediment time step"), Bed Mixing Time Step. "Model stability
can be sensitive to the Computation Increment, because HEC-RAS assumes that hydraulics and bed geometry are
constant. If the bed changes rapidly, large computation increments decouple the feedbacks between sediment and
hydraulic processes, leading to unreasonable deposition or erosion, which can cause the model to crash." UM
`.../sediment-computational-options`: hydraulics and sections are re-computed only after a "Minimum Bed Change"
(default "0.02 feet"); "The hydraulic and bed change thresholds are legacy features. They do not often improve run
times dramatically and can introduce instabilities, particularly in simplified channels." UM
`.../sediment-computation-run-time-multiplier`: in unsteady mode, sediment may be stepped at a multiple of the
hydraulic time step. No morphological acceleration factor of the MorFac kind was found in the 1-D manuals.

**B5. Converting a control-volume mass change into bed change: the "wedge" (point 3). READ.** TR
`bed-change/volume-change-and-area-change-conversions`: "The other bed changes methods in HEC-RAS follow HEC6,
assuming that the volume change is not equally distributed over the control volume. In order to compute a smooth
transition between cross sections, HEC-RAS assumes the mass is distributed in a "wedge", tapering out between the
maximum volume change at the central cross section, to zero at the upstream and downstream cross sections".
Single CV: Delta z = Delta V / (W2 (L32/2 + L21/2)). End area: Delta z = Delta V / ((W3+W2)/2 L32/2 + (W2+W1)/2
L21/2). Simpson (default for new models, after Thomas, HEC-6): Delta z = Delta V / ((1/8) W3 L32 + (3/8) W2 L32 +
(3/8) W2 L21 + (1/8) W1 L21). "Combining Area-Volume Methods": the legacy combination "sometimes generated volume
errors and numerical artifacts, which could include cross section deposition (up A) while the Exner routines
computed negative mass." [Interpretation: the wedge does not move the neighbors' beds; with equal widths and
spacings the end-area and Simpson forms give twice the Single-CV Delta z at the node. It is a volume-to-elevation
conversion, not a smoother.]

**B6. What the hydraulics pass to the transport function (point 4). READ.**
- Transport slope: the "Sediment Transport Energy Slope" options (local Manning back-calculated Sf, default;
  cell-centered average EGL slope; downwind EGL slope, added because the centered one "causes numerical
  instabilities (leap-frog errors)") [EC: hec-ras.md, Problem 1]. New here, UM `.../sediment-transport-energy-slope/
  modeling-headcuts-with-hec-ras-1d-sediment`: "Because the Local Energy Slope method only uses the conveyance at
  each cross section to back-calculate the energy slope, the transport equation does not "see" the sharp change in
  the friction slope downstream. But the Average Energy Slope method computes the actual slope in the energy grade
  line over the discontinuity and passes the transport function a much steeper friction slope." "HEC-RAS has moved
  away from these hydraulic weighting factors for most models because they can cause instabilities and the "leap
  frog" or "saw tooth" error. But because the Average Energy Slope method also uses upstream and downstream
  hydraulics to compute the transport friction slope, which can exacerbate weighting instabilities."
- Engelund-Hansen in HEC-RAS, TR `.../sediment-transport-potential-functions/engelund-hansen`: "a total load transport
  equation [...] an explicit function of stream power (V^2 tau^(3/2)) and the d50", g_s = V^2 (tau_b/((gamma_s -
  gamma) d50))^(3/2) sqrt(d50/(g(gamma_s/gamma - 1))), "V = Average channel velocity", "tau_b = Bed shear stress".
  So EH in HEC-RAS uses BOTH the channel velocity and a bed shear stress; tau_b = gamma R S_f with S_f from the
  energy-slope option (UNVERIFIED: the page does not write tau_b = gamma R S_f; the sample calculation page is an
  image).
- Channel only: "transport capacity is based on the results from the hydraulic channel (the portion of the model
  between the hydraulic bank stations)" (UM `.../bed-change-options`); HEC-6: "Sediment transport potential is based
  upon the hydraulic and sediment characteristics of the channel alone" (HEC6-UM Sect. 1.4, p. 3) [EC: hec-ras.md,
  Problem 2]. Width multiplying the unit rate: "the wetted top width between the Movable Bed Limits".

**B7. HEC-6 (1993 User's Manual), the origin of the above (points 1-4). READ** (HEC6-UM, from the pdf text;
equations whose layout was garbled are marked).
- Sect. 2.2.4 "Representative Hydraulic Parameters Used in Sediment Calculations" (pp. 14-15): "Hydraulic
  parameters are converted into representative (weighted) values for each reach prior to calculating transport
  capacity." Interior point: VEL = XID VEL(K-1) + XIN VEL(K) + XIU VEL(K+1) (Eq. 2-18), the same for effective depth
  EFD and width EFW (2-19, 2-20), and SLO = 0.5 [SLO(K) + SLO(K+1)] (Eq. 2-21), "K-1, K, K+1 downstream, midpoint,
  and upstream locations". Table 2-1: "Scheme 1" 0.25/0.5/0.25 "Most Stable", "Scheme 2" 0/1/0 "Most Sensitive".
  "Scheme 1 [...] appeared to give the most stable calculation and thereby permits the longest time steps [...]
  Scheme 1 is often the best choice because the computed energy slope may vary drastically from section-to-section
  whereas the actual river's behavior may be dependent upon reach properties. HEC-6 defaults to Scheme 2". So in
  HEC-6 the friction slope fed to transport was always the mean of the section's and the upstream section's
  (Eq. 2-21), whichever scheme. HEC-RAS later reversed the stability claim for the weights ("Saw Tooth",
  [EC: hec-ras.md, Problem 1]).
- Sect. 2.3.1.3 (p. 18): "The transport potential of each grain size is calculated for the hydraulic conditions at
  the beginning of the time interval and is not recalculated during that interval. Therefore, it is important that
  each time interval be short enough so that changes in bed elevation due to scour or deposition during that time
  interval do not significantly influence the transport potential by the end of the time interval. Fractions of a
  day are typical time steps for large water discharges and several days or even months may be satisfactory for low
  flows. [...] Good results have been achieved by using either 1 ft or 10% of the water depth, whichever is less, as
  the allowable bed change in a computational time interval." This is the only quantitative time-step guidance found
  in either code family's manuals for a 1-D bed.
- Sect. 2.3.4.2 "Characteristic Rate of Entrainment" (p. 28): "Since sediment entrainment is not instantaneous, a
  characteristic "flow-distance" was created to approximate a finite rate of entrainment. Using the distance one
  would need to sample equilibrium concentrations in a flume as a guide, the characteristic distance for entrainment
  was set at 30 times the flow depth." ENTRLR = REACH LENGTH/(30 DEPTH) (Eq. 2-53); ETCON = 1.368 - exp(-ENTRLR)
  (Eq. 2-54), "maximum of 1.0". "Research is needed to substantiate this entrainment hypothesis as well as the
  appropriate equation and coefficients."
- Sect. 2.3.4.3 "Characteristic Rate for Deposition" (p. 28): "The rate at which sediment deposits from the flow
  field is controlled by particle settling velocity as follows:" (Eq. 2-55, an image in the pdf text; variables
  "Ds(i) effective depth occupied by sediment size i", "at duration of time step", "Vs(i) settling velocity").
- Sect. 1.1 (p. 1): "Separation of sediment deposition from the hydraulics of flow is valid in some circumstances;
  for example, deposition in deep reservoirs can usually be characterized as a progressive reduction in storage
  capacity if the material is rarely entrained once it is deposited. Prediction of sediment behavior in shallow
  reservoirs and most rivers, however, requires that the interactions [...] be considered."
- Sect. 6.5, Example Problem 5 "Reservoirs" (p. 109 on): two reservoirs simulated by imposed pool-elevation
  histories; output reports trap efficiency ("The downstream reservoir has a trap efficiency of 99%"). No guidance on
  delta fronts or section spacing for a delta was found in the example text (grep "delta": only in the title of
  another document; not found).

**B8. HEC-RAS 2-D sediment: Wu's non-equilibrium total load, sourced (points 2, 3). READ** (HEC-RAS 2D Sediment
Technical Reference Manual, Confluence `https://www.hec.usace.army.mil/confluence/rasdocs/d2sd/ras2dsedtr/latest/`,
version list on the page "6.7_beta (latest)", fetched 2026-12-02).
- `model-description/sediment-transport/total-load`: one total-load advection-diffusion equation per grain class,
  d/dt(h C_tk/beta_tk) + div(h U C_tk) = div(eps h grad C_tk) + E_tk - D_tk. "Experience has shown that when
  simulating bedload dominate transport, the advection coefficient can have sharp spatial variations which may not be
  consistent with the transport capacity leading to unrealistic results. The load correction factor in the temporal
  on the other hand is extremely well behaved".
- `model-description/deposition`: noncohesive, "The concentrated flow erosion and deposition formulation by Wu et
  al. (2007) and others", D = alpha_tk omega_sk C_tk, with "C*_tk = q*_tk/(hU): sediment concentration potential".
- `model-description/adaptation-parameters`: "The simplest option is to utilize a constant adaptation length
  calibrate the parameter using field measurements. Experience has shown that for most field applications, this
  approach is sufficient." With a constant total-load adaptation length L_t, alpha_t = hU/(L_t omega_s) (Eq. 1); "A
  more realistic approach to use a transport weighted average of the bed- and suspended-load adaptation lengths (Wu
  2007)", alpha_t = r_s alpha_s + (1 - r_s) hU/(L_b omega_s) (Eq. 2). Bed-load adaptation length: constant, or
  "Depth-dependent method", L_b = f_bL h (Eq. 3; the range of f_bL is missing from the page text: "approximately
  between [-]"). Suspended-load adaptation coefficient: constant, Zhou and Lin (1998), or Armanini and Di Silvio
  (1986); for Zhou and Lin, "The adaptation coefficients for erosion and deposition can be very different [...] In
  practice, a weighted average of the erosion and deposition values is used in order to avoid stability issues."
- `numerical-methods/transport-equation`: implicit finite volume, theta-weighted, "An implicit discretization is
  utilized for robustness."
- `model-description/bed-change-equation`: rho_s (1 - phi) dz_b/dt = D - E + div(kappa_bk |q_bk| grad z_b), and
  "The bed-slope term has the effect of moving sediment downslope and thus smoothing the bathymetry. Therefore, it
  improves stability. Another advantage of the term is that it is independent of the transport formula".
  kappa_bk = kappa_b0 sqrt(tau_crk0/max(tau'_b, tau_crk0)), "kappa_b0 = empirical parameter approximately equal to 0.1
  to 0.5" (after Koch and Flokstra 1981, Kovacs and Parker 1994, Parker et al. 2003); "It is important to include a
  lower limit for the skin shear stress because not all transport formulas include a critical shear stress (e.g.
  Engelund-Hansen (1967) formula)." This is the only explicit statement found, in either code family, that the
  bed-slope term is there for stability.
- `model-description/avalanching`: "enforcing |phi_b| <= phi_R while maintaining mass conservation between adjacent
  cells (Sanchez and Wu 2011a)".
So Wu's adaptation length is now sourced for HEC-RAS 2-D, not 1-D. Wu (2007) itself not read.

### Part C. Delta fronts and foresets in Delft3D studies (point 5)

**C1. Geleynse et al. (2011), EPSL 302, 217-226, "Controls on river delta formation; insights from numerical
modelling". READ** (local PDF, Sects. 2.1-2.5, pp. 218-219). Delft3D (Lesser et al., 2004), depth-averaged flow
on "a staggered uniform finite-difference grid", ADI; "A constant time step of 15 s is chosen, for reasons of
accuracy and stability"; "Cartesian grid cells (50 by 50 m)"; river 1200 m long, 550 m wide, 2.5 m deep into a
linearly sloping basin 8000 m by 10,000 m. "Sand transport is modelled according to the algebraic formulation of
Engelund and Hansen (1967), whereby effects of longitudinal and transverse bed slopes are accounted for, following
the Bagnold-Ikeda expressions"; silt "through a depth-averaged advection-diffusion formula" with Krone-Mehta-
Partheniades erosion and deposition. "The sand influx is given by a Neumann condition, a zero-condition on the
derivative of the flux at the inflow boundary [...] a well-adapted flow enters the spatial domain." "Bed level
changes are linearly upscaled (60), to decrease computational time" (MorFac = 60). "A numerical substitute for
erosion of inactive, dry bank and bar cells is used; sediment [...] eroded from an active, wet grid cell is
(uniformly) replenished from its neighboring inactive cells" (the ThetSD mechanism, A6). Cells per backwater
length or per foreset: not stated. Artifacts at the delta front: not discussed in the sections read.

**C2. Gibson and Boyd (2016), RiverFlow 2016, "Monitoring, Measuring, and Modeling a Reservoir Flush on the
Niobrara River in the Sandhills of Nebraska" (HEC). READ** (PDF from the UNT web archive of
rsm.usace.army.mil). A sand reservoir delta (Spencer Dam), but during a drawdown flush (erosion, not
progradation). "26 cross sections in reservoir and within the first kilometer downstream of the dam, for an average
cross section spacing of 75 m." "HEC-RAS 5.0 solves the Exner equation over control volumes centered on each cross
section based on the hydraulic parameters computed for each unsteady flow time step." "Draw-down conditions
introduced steep friction slopes, translating to very high shear stresses. At coarse time steps these shear
conditions made the bed unstable, over-predicting erosion during time steps as the flush gate opened, and
introducing bed and hydraulic instabilities. At six second time steps, the model ran without instabilities." "In
the reservoir delta, the 1D model under-predicted scour by approximately 43%", attributed to lateral processes. No
statement on depositional delta-front behavior.

**C3. Baar, Boechat Albernaz, van Dijk and Kleinhans (2019), Nature Communications 10:4903, "Critical dependence of
morphodynamic models of fluvial and tidal systems on empirical downslope sediment transport". READ** (open-access
PDF, Introduction, Discussion, Methods). Delft3D runs including a delta model; the bed-slope parameters at issue
are the TRANSVERSE ones (Ikeda alpha_I, Koch-Flokstra alpha_K). "morphodynamic models show severe and unrealistic
channel incision and require artificially and seemingly arbitrarily transverse bed slope parameters up to a 100
times higher than physically correct to counteract this incision"; "a physically realistic value for the slope
parameter is in the order of one and a realistic calibration range is within a factor of two". "Studies with, for
example, the Regional Ocean Modeling System or Telemac report the need of a bed slope diffusion term or a coarsening
of the bed to prevent unrealistic bed erosion and sharp morphodynamic features." "the predictor of VR [...] assumes
that the bed slope effect only acts on the bed load part. As a result, the predictor of EH will deflect more
sediment downslope than the predictor of VR". On grid size: incision "is highly depended on grid size, suggesting
strong numerical effects". On deltas: "depositional models like the delta model will show more natural looking bars
with default slope parameters [...] since deposition does not depend on the non-linearity of sediment transport that
carves out channels. In this case, increasing the slope effect would quickly lead to a diffuse morphology." "In
depositional environments where lateral dynamics are initially less important, the use of the predictor of EH is
difficult due to the diffusive nature of this predictor." Some suspended-load-only models get realistic channels,
explained possibly "by large numerical diffusion". Nothing on the longitudinal Bagnold factor or on a 1-D front.

### Part D. Floodplain and overbank deposition in a backwater (point 6)

- **Delft3D 4 and D-Flow FM in 2-D: by the grid. READ (by construction of the method, D3D4-UM Sect. 11.4, 11.3.5).**
  There is no channel/floodplain split: every wet cell has its own capacity from its own depth and velocity; bed load
  crosses faces by upwinding and suspended load by advection-diffusion with the Galappatti relaxation, so a floodplain
  cell receives suspended sand by advection and loses it to the bed at the rate (c_eq - c)/T with its own small
  c_eq. Cells shallower than `SedThr` exchange nothing (DMOR-UM Sect. 8.12, p. 123)
  [EC: delft3d-sobek.md, F2]. Geleynse et al. (2011) model silt deposition on the delta plain this way (C1).
- **D-Flow FM in 1-D and SOBEK 3: none. READ (EC).** Transport is driven by the main-channel velocity and Chezy and
  spread over the main-channel width; floodplain sub-sections carry water only; the deposit squeezes the part of the
  table below the main-channel top; floodplain levels move only once the channel is buried past them
  [EC: delft3d-sobek.md, F3].
- **SOBEK-RE: a user "sediment transporting width"; floodplain levels do not move. READ (EC, F6).**
- **HEC-RAS 1-D: deposition can be put outside the movable bed limits. READ (EC).** Capacity from channel hydraulics
  only; the computed surplus is placed on the section by the bed-change option: veneer within the movable bed limits
  (default), "allow deposition outside the movable bed limits" (deposition on all wetted nodes, erosion confined to
  the limits; HEC-6: "Deposition is allowed to occur in all wetted areas, even if the wetted areas are beyond the
  conveyance or movable bed limits. Scour occurs only within the movable bed limits."), the depth-proportional
  "Reservoir" option, and, from 6.6, Floodplain Partition (None, Veneer, Reservoir, Grain Class threshold) times
  Floodplain Distribution (Veneer, Linear, Distance Decay); Rouse-Diffusion (not in 6.6). The default can fill the
  channel and stop the run ("No flow in channel ... (channel may have overfilled with sediment)")
  [EC: hec-ras.md, Problems 3, 4]. No HEC text found that ties the choice to backwater reaches specifically, beyond
  the reservoir option's "performs best in settings of monotonic channel deposition".
- **HEC-RAS 2-D: by the grid**, with deposition "only over the hydraulically wet portion of cells" (TR 2-D
  `model-description/deposition`). READ.

## (i) Side by side

| Point | Delft3D 4 / D-Flow FM (+ SOBEK) | HEC-RAS 1-D / HEC-6 (+ HEC-RAS 2-D) |
|---|---|---|
| 1. Face flux | capacity at cell centers from the center's depth-averaged velocity and Chezy; face takes the UPWIND center's value (`UpwindBedload`, default true; central "more accurate, [...] less stable (less damping)"); mean where the two disagree in 1-D FM; SOBEK-RE upwind + limited Lax-Wendroff (A1, A9) | control volume per section; outflow = the section's own capacity, inflow = upstream section's outflow (upwind); surplus or deficit passed through limiters; HEC-6 averaged velocity, depth, width (weights 0.25/0.5/0.25 or 0/1/0) and always averaged slope with the upstream section (B1, B7) |
| 2. Non-equilibrium | bed load: none ("adjusts instantaneously"); suspended part: advection-diffusion with relaxation T = (h/ws) T~ (Galappatti); EH can be split by `rsus` (A2, A3) | 1-D: deposition efficiency C_d = Vs dt/De per time step; entrainment C_e = 1.368 - exp(-L/30D) ("thirty times the water depth", "undocumented flume experiments"); no adaptation length. 2-D: Wu total-load equation, alpha_t = hU/(L_t ws), L_b = f_bL h (B2, B7, B8) |
| 3. Slope effects, smoothing, MorFac | longitudinal Bagnold alpha_s (AlfaBs, default 1.0) on all bed/total load; transverse Ikeda (AlfaBn, default 1.5) or Koch-Flokstra; wet-slope avalanching above `wetslope`; ThetSD for dry cells; MorFac (stable "in excess of 1 000" in moderate cases; bounded by Fr >~ 0.7 statement); `DzbDtMax`; no stated damping role for AlfaBs (A4-A7) | 1-D: no slope effect, no smoothing (weighting factors now "not recommended"); "wedge" volume conversion; HEC-6 time-step rule "1 ft or 10% of the water depth"; computation-increment instability warning. 2-D: div(kappa |q_b| grad z_b), "smoothing the bathymetry. Therefore, it improves stability"; avalanching (B4, B5, B7, B8) |
| 4. Driver of transport | local cell-center velocity magnitude and Chezy (EH: 0.05 alpha q^5/(sqrt(g) C^3 Delta^2 D50)); 1-D FM: main-channel velocity and main-channel Chezy; no energy slope (A2, EC F3) | channel velocity AND tau_b with Sf from the energy-slope option (local Manning, default; centered EGL slope "leap-frog"; downwind EGL slope); channel only, width between movable bed limits (B6) |
| 5. Delta fronts | 2-D studies at 25-50 m cells, 15 s steps, MorFac 60, EH + Bagnold-Ikeda (Geleynse 2011); slope parameters matter for channels, "diffuse morphology" if raised on deltas (Baar 2019); no front-resolution rule found (C1, C3) | reservoir deltas routine; Spencer Dam flush at 75 m spacing, 6 s steps for stability (Gibson and Boyd 2016); no delta-front spacing rule found (C2, B7) |
| 6. Floodplain | 2-D: by grid, suspended sand reaches floodplain cells by advection; 1-D FM/SOBEK: no floodplain sediment (D) | channel capacity only; deposit placed by veneer / overbank / reservoir / partition options; floodplain is a sink (D) |

## (ii) What bears on the FluvTree stall (INTERPRETATION, not from the sources)

1. **Neither code family evaluates transport on a face section.** Both compute capacity at the place that owns the
   bed (Delft cell center, HEC cross section) from that place's own hydraulics and move it to the face by first-order
   upwinding. Delft's manual states the reason: upwinding "ensures that the bed will remain stable" and central is
   "less stable (less damping)". FluvTree's face capacity from a mean two-cell section is a central-type scheme, which
   is the variant both families avoid, and the one that HEC-6's weighting history (0.25/0.5/0.25 first "most stable",
   later the cause of "Saw Tooth") warns about. A node-to-node sawtooth at a delta front is what an undamped central
   flux divergence permits where the capacity collapses over one or two cells.
2. **Non-equilibrium transport would not save a 2-km grid.** HEC-RAS 1-D limiters are inactive at our scales:
   computed here with an ASSUMED fall velocity of 0.015 m/s (UNVERIFIED, about 0.15 mm sand), ws dt = 1296 m for one
   day against an effective depth of 0.4 x 7.6 = 3.04 m, so C_d = 1; L/(30 D) = 14.81 at D = 4.5 m and 8.77 at
   D = 7.6 m for L = 2 km, so C_e caps at 1. A Galappatti or Wu adaptation length of order hU/ws is about 300 m
   (h = 4.5 m, U = 1.0 m/s gives 300.0 m; h = 7.6 m, U = 0.6 m/s gives 304.0 m), a sixth of one cell. Any honest
   lag is sub-cell; using one to spread the backwater deposit over several cells would be numerical diffusion with a
   physical name.
3. **The longitudinal Bagnold factor is too weak to matter on a 1.5e-4 slope.** It scales the load by roughly
   1 + alpha_bs (dz/ds)/tan(phi); with tan(30 deg) = 0.577 the correction is about 2.6e-4 of the load per 1.5e-4 of
   slope (rough arithmetic). As a bed diffusivity it is about q_s/tan(phi), against an Exner diffusivity of order
   q_s/S for a graded river, smaller by about tan(phi)/S = 3850. It damps grid-scale modes only where the foreset
   is steep. HEC-RAS 2-D's explicit div(kappa |q_b| grad z_b) with kappa_b0 = 0.1 to 0.5 is the same order. Neither
   would hide a sawtooth born in the face flux; both are stated or used as stabilizers only for steep beds.
4. **Resolution.** The 2-D delta studies resolve the front with tens of meters; the HEC flush case used 75 m sections
   and 6 s steps. FluvTree's 2-km cells put the whole front into one or two cells, which matches HEC-RAS's own advice
   that a section that will not behave usually needs closer sections. HEC-6's rule of a bed change per step of at
   most "1 ft or 10% of the water depth" is a cheap diagnostic for the month-to-century steps at the front cell.
5. **What the sources suggest testing, in order of how directly they speak to it:** (a) upwind (Delft default) or
   upwind-biased face capacity in place of the mean-section capacity, at the front only or everywhere; (b) a
   limited (SOBEK-RE style) correction to recover accuracy away from extrema; (c) finer cells near the expected
   front; (d) a slope-diffusion term only as a last resort, with its coefficient reported.

## (iii) Not verified

- Whether Delft's `rsus` split of Engelund-Hansen has any effect for a "bedload" (as opposed to "sand") fraction.
- The exact layout of Galappatti Eq. 11.72 (text extraction); take from the manual page if it is used.
- The SOBEK 3 Frijlink energy-slope expression, Eq. 1.221 (text extraction).
- That HEC-RAS 1-D computes tau_b for Engelund-Hansen as gamma R Sf with Sf from the energy-slope option (the
  sample calculation page is an image).
- HEC-6 Eq. 2-55 (deposition rate; image in the pdf text).
- The range of f_bL in HEC-RAS 2-D's L_b = f_bL h (missing from the page text).
- Grid, time step and slope parameters of Edmonds and Slingerland (2007, 2010), Caldwell and Edmonds (2014),
  Geleynse et al. (2010), van der Vegt et al.: not read (paywalled or host certificate mismatch); a search snippet
  gives 25 m cells for Caldwell's thesis (SECONDARY only).
- Lesser et al. (2004), Galappatti (1983), Wu (2007), van Rijn (2007, parts II-III): not read.
- Any published HEC guidance on cross-section spacing for a prograding reservoir delta: not found.
- Any statement in the Deltares manuals that AlfaBs damps oscillations or smooths fronts: not found (searched).
- The fall velocity 0.015 m/s used in (ii).2 is assumed, not taken from FluvTree's inputs.

