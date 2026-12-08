STATUS: COMPLETE

# Where quantities live in 1-D morphodynamic codes, and how flow couples to bed

Literature study for FluvTree (branch feature/dynamic-width), started 2026-12-02.
Builds on docs/analysis-existing-codes/ (not redone here).

Provenance tags used throughout:
- READ: read in the source itself (page/section given, short quotation where possible).
- SECONDARY: from an abstract or another author's account.
- UNVERIFIED: my own knowledge, not checked against a source.

## Findings, appended as confirmed

### A. Where each quantity lives: codes already read by the 2026-11-28 survey

Source key: [EC: file] = docs/analysis-existing-codes/<file>, whose authors read the manual or source and give
page or line there; I re-read their reports on 2026-12-02, not the manuals. "node" = cross-section.

| Code | Level/depth | Discharge | Bed | Geometry | Reach friction slope | Sediment flux and bed control volume | Coupling | Wiggles reported and remedy | Floodplain | Junction |
|---|---|---|---|---|---|---|---|---|---|---|
| HEC-RAS / HEC-6 | node | node (steady) | node | node | average conveyance ((Q1+Q2)/(K1+K2))^2 (default) or arithmetic, geometric, harmonic mean of node slopes; HEC-6 averages the two sections' geometry [EC: hec-ras.md, P1] | capacity at node, flux leaving the node's control volume = node capacity (upwind); CV "centered around each cross section ... from the midpoint ... upstream to the same midpoint downstream" [EC: hec-ras.md, P2] | quasi-steady, split, explicit; "large computation increments decouple the feedbacks ... can cause the model to crash" | "Cell Centered" energy slope across two reaches "causes numerical instabilities (leap-frog errors)", downwind two-node slope offered; 0.25-0.5-0.25 weighting causes "Saw Tooth" instability, 0-1-0 recommended [EC: hec-ras.md, P1] | conveyance subdivided, capacity from channel only | energy step through junction per tributary, or momentum; sediment summed |
| Delft3D 4, D-Flow FM 1D, SOBEK 2/3 | cell center | face | center (also at corners in 2-D, UNVERIFIED here) | interpolated to face for momentum | at the face, from the face's section at an upwind depth; nothing averaged [EC: delft3d-sobek.md, F8, F3] | capacity at centers, upwinded to faces; central "more accurate ... less stable (less damping)" [EC: F2] | split, explicit bed, MorFac; "not treated as a fully coupled system ... As the celerities ... become closer ... errors due to decoupling increase" [EC: F2] | staggering "prevent[s] spatial oscillations in the water levels; see e.g. Stelling (1984)" [EC: F9] | water only, no sediment | shared water-level node |
| SOBEK-RE | node (Preissmann, collocated) | node | node | node | (1-psi) Sf_up + psi Sf_down [EC: F7] | upwind plus limited Lax-Wendroff correction [EC: F7] | split | Deltares moved to the staggered scheme, naming robustness [EC: F8] | water only | |
| MIKE 11 | h-point = cross-section | Q-point midway | h-point | h-point | unsteady: friction at Q-point with its own Q; steady option: Froude-weighted blend of two sections, centered at low Fr, 0.9 upstream near Fr=1 [EC: mike-anuga.md, item 1] | transport and bed both at h-points, Preissmann box in the Exner equation, linearized implicit in bed using du/dz from a local backwater [EC: item 8] | split, bed linearized-implicit | Exner box "may generate short wave oscillations (wave length 2 dx)", damped by space-forward centering psi [EC: item 1, REF 3.5.4 p. 222] | channel only for sediment | equal water level |
| MASCARET SARAP + COURLIS | node | node | node | node | harmonic mean; option upstream section only, "less mesh-sensitive" with bed load [EC: other-packages.md, Sect. 1] | capacity at profile, face flux = capacity of upwind profile (centered flux commented out) | weak coupling, explicit Exner | head-difference energy slope "led to high bed instabilities"; local Strickler slope "highly recommended" | channel only | equal water level |
| SRH-1D (GSTAR-1D) | node | node; unsteady staggered | node | node | min(geometric mean, average conveyance) | CV centered on node; load relaxed from upstream by adaptation length (upwind) [EC: other-packages.md, Sect. 2] | uncoupled; implicit factor THETA in sediment | none stated | three sub-channels | energy junction, whole network one Newton system (flow only) |
| BASEMENT BASEchain | cell = cross-section | cell (finite volume, Riemann) | cell | cell | local Q|Q|/K^2 at cell | edge flux = theta Q_B,i-1 + (1-theta) Q_B,i, with edge-mean discharge | uncoupled, explicit; implicit hydraulics option | all at cross-section "tend to generate jags" [EC: other-packages.md, Sect. 4] | bed load on channel only | not found |
| CONCEPTS | node (Preissmann) | node | node | node | psi Sf_j+1 + (1-psi) Sf_j | non-equilibrium total load | split | not stated | bed only moves | |
| BRI-STARS (GSTARS sibling) | node | node | node | node | not stated in manual read | upwind difference, storage perimeter 1-2-1 over three stations | quasi-steady | 1-2-1 is a smoother (reading of EC) | stream tubes | |
| MAST-1D 2.0 | node | node | node | node | average conveyance | capacity at node from node's own Sf, feed = upstream node's load (upwind), explicit | split, explicit | none stated | two stores | single reach |
| AgDegBW (Parker, C) | node | (qw constant) | node | node | mean of RHS of dH/dx at both ends (predictor-corrector) | load at node from node's own depth; Exner with blend alphau of upwind and downwind differences; ghost node for feed [EC: morphodynamics-codes.md] | split, explicit | see Sect. B | none | none |
| Elv (Chavarrias) | node | node | node | node | explicit Euler march, friction at downstream (known) section | UpwFac blend as Parker | split, explicit | | compound flow section only | |
| SedFlow | cell | cell | cell | cell | (kinematic) | user choice of two- or three-cell gradient of head; weighted at confluences | | | | weighted gradient to each upstream cell |

Reading (mine): among the codes that move the bed, exactly one family (Delft3D/D-Flow FM/SOBEK 2-3, and MIKE 11
for its flow) is staggered, and even there the sediment capacity is evaluated at the centers from center
hydraulics and upwinded to the faces. No code read computes the transport capacity of a face section built from
the two neighboring cells, as FluvTree does.

### B. Parker, 1D Sediment Transport Morphodynamics e-book: Chapters 14 (normal flow) and 20 (backwater)

READ in the source: Parker's companion documents "RTe-bookAgDegNormalFormul.doc" (Ch. 14) and
"RTe-bookAgDegBWFormul.doc" (Ch. 20), both last saved 2004-11-23, from
https://hydrolab.illinois.edu/people/parkerg/_private/e-bookWord/ ; equations read from the rendered pages.

- **Grid.** M+1 nodes, x_i = (i - 1) Dx, plus a ghost node i = 0 a distance Dx upstream "at which q_t,0 = q_tf"
  (Ch. 20, Fig. 2 and text after Eq. 22). All quantities (eta, H, tau*, q_t) are at nodes. No faces.
- **Flow (Ch. 20).** Depth equation (1a) integrated upstream from H_M+1 = xi_d - eta_M+1 (Eq. 22) by a
  predictor-corrector: H_pred = H_i+1 - F_back(H_i+1) Dx; H_i = H_i+1 - (1/2)[F_back(H_pred) + F_back(H_i+1)] Dx
  (Eq. 23). In F_back (Eq. 20b) the bed-slope term is the one-reach difference printed as (eta_i+1 - eta_i)/Dx
  and the friction term is (1/alpha_r^2)(H/k_c)^(-1/3) q_w^2/(g H^3) at the depth H being evaluated. So the reach
  friction is the arithmetic mean of the two ends' friction terms (trapezoid / Heun). (The printed sign of the
  slope term reads opposite to S = -d eta/dx; I report it as printed.)
- **Shear stress and load.** "Once H is known at all nodes the Shields number tau* can be computed at all nodes
  from (7)" (tau_b = rho C_f U^2, from the node's own depth): the node's own friction slope, never a difference of
  the energy line.
- **Exner (Eqs. 21, 22).** eta_i(t + Dt) = eta_i(t) - (1/(1 - lambda_p)) (Delta q_t,i / Dx) I_f Dt for i = 1..M+1
  (Ch. 20; in Ch. 14 i = 1..M with eta_M+1 fixed), with
  Delta q_t,i / Dx = a_u (q_t,i - q_t,i-1)/Dx + (1 - a_u)(q_t,i+1 - q_t,i)/Dx for i = 1..M and pure upwind at
  i = M+1. The bed control volume is centered on the node; the "flux" is the node's load, blended.
- **Normal-flow case (Ch. 14, Eq. 20).** The slope at a node is the CENTERED two-reach difference
  S_i = (eta_i-1 - eta_i+1)/(2 Dx) for i = 2..M, one-sided at the ends. Quoted: "In (22) a_u is a coefficient that
  can be set between 0 and 1. The setting a_u = 1 yields a pure upwinding scheme, which gives stability at the
  cost of accuracy. The setting a_u = 0.5 yields a central difference scheme, which gives accuracy at the cost of
  stability. There is no reason to choose a value of a_u less than 0.5. In fact, in a simple normal flow
  formulation, the value of 0.5 is usually the best choice."
- **Backwater case (Ch. 20), same paragraph changed.** Quoted: "Schemes using a backwater formulation are prone
  to numerical instability in the absence of at least some upwinding, so that a_u should be greater than 0.5."
  No reason or analysis is given in the document.
- Coupling: "The numerical implementation proceeds in two steps. First (1a) is solved over a known bed ... Then
  (16) is solved to find the new bed one time step later." Split, explicit (forward Euler) in the bed.

Reading (mine, hypothesis): Parker's two documents state, without analysis, the same contrast FluvTree met: a
centered two-cell slope with a centered divergence is fine under normal flow and needs upwinding once a
backwater couples the depth to the bed. FluvTree's form 3 is Parker's Ch. 14 slope carried into a backwater.

### C. Coupling of flow and bed: the stability literature (appended as found)

- **Cao, Day and Egashira (2002)**, J. Hydraul. Eng. 128(3), 306-321, doi:10.1061/(ASCE)0733-9429(2002)128:3(306).
  ABSTRACT READ (LSBU research portal; paper paywalled): "The asynchronous solution procedure is found to entail
  appreciable inaccuracy for both aggradation and degradation processes. Further, the asynchronous solution
  procedure can render the physical problem mathematically ill posed by invoking an extra upstream boundary
  condition in the supercritical flow regime." "It is concluded that the coupled system of complete governing
  equations needs to be synchronously solved for refined modeling of alluvial rivers." Their model is unsteady
  (shallow-water plus mixture continuity), not steady backwater; grid arrangement not in the abstract.
- **Kassem and Chaudhry (1998)**, J. Hydraul. Eng. 124(8), 794-802. SECONDARY (search-engine rendering of the
  ASCE abstract; ASCE page returned 403): "Contrary to general statements in the literature, the investigations
  reported in this paper show that semicoupled models are not necessarily unstable and give results comparable
  to those of coupled models." 2-D, Beam and Warming ADI, flume validation.
- **Lyn (1987)**, "Unsteady sediment-transport modeling", J. Hydraul. Eng. 113(1), 1-15. SECONDARY (search
  summaries only): identifies multiple time and length scales in the 1-D equations and singular-perturbation
  behavior; test problem deposition upstream of a dam; models reducing three equations to two cannot satisfy a
  general boundary or initial condition exactly. Not read; abstract elided in Crossref and Semantic Scholar.
- **Lyn and Altinakar (2002)**, J. Hydraul. Eng. 128(6), 579-587. SECONDARY (search summaries): the quasi-steady
  model "becomes singular" as the Froude number approaches unity; linearized analysis of a bed wave near uniform
  flow; Preissmann-scheme simulations of the full unsteady problem. Not read.

- **Cui, Paola and Parker (1996)**, J. Hydraul. Res. 34(2), 185-204, doi:10.1080/00221689609498496. ABSTRACT READ
  (IAHR library page and Experts@Minnesota): "In all of the experiments the Froude number was close to unity, a
  condition which would suggest that a decoupled model might break down. Coupled and decoupled models for uniform
  sediment are thus compared for a case with Froude number very close to unity. ... The surprisingly good
  agreement between the two models suggests that concerns in the literature about the use of decoupled models
  may have been overstated." Numerics (grid, upwinding) not in the abstract; paper not obtained.

### D. Landscape-evolution and delta long-profile models with backwater (closest to FluvTree's use)

**Moodie et al. (2019)**, JGR Earth Surface 124, 2438-2462, doi:10.1029/2019JF005220, Yellow River delta. READ in
the paper (PDF from lamb.caltech.edu, Sect. 3.2, pp. 2442-2443) and in the code it cites
(github.com/amoodie/paper_resources, folder Moodie_deltaiclobebuilding, MIT license, clone at 2891c7c, 2025-11-21):
- The paper: "The model is a combination of an existing one-dimensional (1-D) numerical framework (e.g.,
  Chatanantavet et al., 2012; Moran et al., 2017; Parker, 2004; Parker et al., 2008a, 2008b; Snyder et al., 2006)".
  Backwater ODE (3), dH/dx = (S - C_f Fr^2)/(1 - Fr^2) + Fr^2 H dB/((1 - Fr^2) B dx); C_f = 0.001; Exner (5) with an
  effective deposition width B_e (channel + floodplain, or channel + lobe). "The model uses a grid spacing of
  0.6 km over a 400-km domain and variable time stepping routine to maximize computational efficiency and
  numerical stability; the range of time steps is approximately 10 s to one quarter of a day."
- Code, `water_funcs/calculate_backwater_dBdx.m`: nodes only; predictor-corrector marched upstream, predictor
  with the bed slope S(i+1) and depth H(i+1), corrector with S(i) and the predicted depth, "convolution of
  prediction and correction, trapezoidal rule": `H(i) = H(i+1) - ( (0.5) * (dHdxp + dHdxc) * dx )`.
- Code, `calculate_bed_slope.m`: the node bed slope is the CENTERED two-reach difference,
  `S(2:nx) = (eta(1:nx-1) - eta(3:nx+1)) ./ (2*dx)`, one-sided at both ends. Same as Parker Ch. 14 Eq. 20, and
  the analog of FluvTree's form 3 (but on the bed, not the energy line).
- Code, `calculate_velocity.m` and `calculate_qs_GEH.m`: U = Q/(H B) and tau* = C_f U^2/(R g D) at each node:
  the node's own friction slope.
- Code, `bed_funcs/calculate_new_bed_exner.m`: Parker's blend,
  `dQsdx(2:nx) = au*(Qs(2:nx)-Qs(1:nx-1))/dx + (1-au)*(Qs(3:nx+1)-Qs(2:nx))/dx`, upwind at the last node; config
  `cfg.au = 0.8; % winding coefficient` (`yellowriver_configuration.m` line 24). Explicit Euler; time step from a
  Courant-like rule `dtsec = CFLc * ( (1-con.phi) * Be * (dx / -dQs) )` with `cfg.CFLc = 0.00005`.
- Grid: `cfg.L = 400e3; cfg.nx = 600` gives dx = 666.7 m. Backwater length L_b = H/S with H_bf = 4.5 m and
  S_0 = 6.4e-5 (paper): computed here, L_b = 70312 m, L_b/dx = 105 cells per backwater length.
- Paper on smoothing: an "interpolation across 21 model nodes centered at the avulsion location (~7 km in each
  direction) smooths the step in bed elevation (Ganti et al., 2019) and is necessary for numerical stability"
  (p. 2446; this is for the avulsion step, not the routine time step).

**Chadwick, Lamb, Moodie, Parker and Nittrouer (2019)**, GRL 46, 4267-4277, doi:10.1029/2019GL082491. READ in
the paper (PDF from lamb.caltech.edu, p. 4269) and the code it cites
(github.com/achadwick2323/Origin-of-a-preferential-avulsion-node-on-lowland-river-deltas, clone at 38119a5,
2019-03-19; no license file seen in the listing):
- Paper: "We routed water using a quasi-2-D backwater equation for water mass and momentum conservation under
  quasi-steady flow conditions (Chatanantavet et al., 2012)"; Exner over a floodplain width B_f; "solved using
  finite differences (Text S2)"; moving-boundary delta front after Swenson et al. (2000).
- Code `Dimless.m`, `Backwater_fun` (line 511 on): nodes; bed slope for the backwater "upstream of foreset, use
  3-pt central difference central (this is more stable when exner causes numerical diffusion)" (comment, verbatim),
  `S(ind) = SlopeCalc_3pt_fun(x(ind),eta(ind))`, which is `S = -1/2 * 1/dx * A*eta` with a [-1 0 1] stencil;
  depth by predictor-corrector, `h(i) = h(i+1) - 0.5*dx*(f_fun(i+1,h(i+1)) + f_fun(i,h_pred) )` (comment in the
  code calls the loop "upwind-scheme backward euler"); Shields number from the node's own depth,
  `tau = taun_bf * h .* Fr2/Frn2`.
- `SolveExnerClosed_fun` (line 584 on): "exner @ interior nodes use a weighted central diff scheme" with
  `au.*(w(i).*qs(i) - w(i-1).*qs(i-1))./dsig + (1-au).*(w(i+1).*qs(i+1) - w(i).*qs(i))./dsig`; first node uses
  the feed (ghost value `qs_feed`, from `EngelundHansen_fun`), last node "pure upwind in space". Explicit.
- `MultiDimless.m` lines 128-131: `N = 200; % number of topset nodes`, `nu_CFL = 0.001; % CFL parameter. If this is
  too big, then errors in mass balance go up and instabilities may occur.`, `au = 0.75; % [-] upwind coefficient
  (1 for pure upwind, 0 for forward, 0.5 for central)`. Initial foreset at x = 6 (line 179, dimensionless); the
  paper reports positions in units of L_b ("reach of 3-5Lb", p. 4271), so I infer x is scaled by L_b: then
  dx/L_b = 6/199 = 0.030, about 33 nodes per backwater length at the start, on a grid that stretches as the delta
  progrades (inference, not stated as such in the code).

- **Olesen (1981)**, "A numerical model for morphological computations in rivers with non-uniform sediment",
  TU Delft report R/1981/6/H (M.Sc. thesis; supervised by J. Ribberink, with thanks to M. de Vries), PDF from
  repository.tudelft.nl (File_297671e9...). READ in part (OCR text, imperfect). Sect. 1.1: comparing the three
  characteristic celerities, the time derivatives of the flow equations are dropped, giving "the equations for
  quasi steady flow"; "The physical interpretation of the neglecting of the time derivatives is that the flow is
  changing instantaneous to the new flow situation due to a change in the bed level." The resulting system is
  "of a mixed hyperbolic-parabolic character, because there are two characteristic directions with infinite
  velocity and one with the velocity given by eq. (1.1.13)" (the bed celerity). Sect. 3.1 analyzes the bed
  equation as a linear advection equation under Modified Lax, upstream (Lelievre), Lax-Wendroff,
  predictor-corrector and implicit schemes by their modified equations: "If the third order term is neglected
  in the modified equation, it is a convective diffusion equation, which explains why this sometimes is called a
  pseudo-viscosity approach"; the upstream and Lax schemes "are very bad concerning the amplitude"; one
  predictor-corrector pair "has a negative diffusion coefficient for low Courant number, which will cause
  exponential growing solutions". Around Eqs. 3.1.38-3.1.46: for the steady advection-diffusion equation, "it is
  known that oscillations can be expected for too large space steps" (central differences oscillate when the
  cell Peclet number exceeds 2; the OCR of the bound itself is unreadable), and Lax-Wendroff type schemes give
  "short wave oscillation around the shock front".
  Reading (mine): this is the Delft line (de Vries; Vreugdenhil and de Vries 1967 "pseudo-viscosity") in which
  the quasi-steady flow plus Exner system is reduced to one hyperbolic equation for the bed, and the choice of
  scheme is a choice of numerical diffusion. A centered bed scheme without added diffusion is the
  zero-diffusion limit of that analysis.

**Chatanantavet, Lamb and Nittrouer (2012)**, GRL 39, L01402. READ (main text; Caltech AUTHORS PDF): "we solve
the 1-D non-uniform shallow-water flow equations for conservation of fluid mass and momentum [Chow, 1959]
(auxiliary material (Text S1, section S2))"; plume with spreading angle 5.7 degrees beyond the shoreline; lower
700 km of the Mississippi, "the backwater zone (x < 500 km)"; six discharge bins cycled over 30 years for 1500
years; with constant discharge "the time to aggrade one channel depth ... shows no preferential avulsion
location". Grid spacing, node arrangement and Exner scheme: in Text S1, NOT obtained. Moodie et al. (2019) and
Chadwick et al. (2019) state that their 1-D framework follows this model, and both codes are nodal,
predictor-corrector on the depth ODE, with a_u blend in Exner (Sect. D above); that Chatanantavet's own code
is the same is UNVERIFIED.

**Lamb, Nittrouer, Mohrig and Shaw (2012)**, JGR 117, F01002, "Backwater and river plume controls on scour upstream
of river mouths". READ in part (PDF lamb.caltech.edu/documents/19617). Para. [19], p. 4 of 15: "The calculation
for flow depth proceeds in an upstream direction from this boundary condition using a second-order finite
difference scheme applied to equation (1)"; Exner (2) with the load divergence over the channel width. Para.
[31]-[32], p. 7: real cross-sections "spaced every 250 to 400 m" were interpolated "at each spatial node in the
model"; C_f from Wright and Parker (2004) "at each model node", "nested within the iterative scheme used in the
backwater hydraulic calculation"; and "it is necessary to average out much of the topographic variability
before running the model". Node spacing of the model itself and the Exner scheme: not found in the pages read.

**DREAM-1 and DREAM-2 (Cui, Parker, Braudrick, Dietrich and Cluer 2006a, b, J. Hydraul. Res. 44(3))**, as
described by **Cui and Wilcox (2008)**, Ch. 23 of ASCE Manual 110 "Sedimentation Engineering" (PDF from
umt.edu, read pp. 996-998). The papers themselves were not obtained.
- Flow: "the standard backwater equation is applied for low Froude-number flow conditions and a quasi-normal
  flow assumption is applied for higher Froude-number flow conditions"; switch at a user Froude number F_t,
  "In the Marmot Dam removal simulation, F_t was set equal to 0.75"; the same principle as HEC-6, "flow
  parameters are calculated with the standard energy conservation equation for subcritical flow conditions,
  and a quasi-normal assumption is applied for supercritical flow conditions (USACE 1993)".
- Grid: "Cui et al. (2006a; 2006b) applied a relatively coarse grid system so as to be compatible with the
  general resolution of one-dimensional sediment-transport modeling, although they applied an adaptive and much
  finer subgrid system for flow simulation whenever the channel bed is very steep."
- On fully coupled unsteady models near a dam: "Even with the introduction of artificial viscosity terms, there
  will still be high-frequency oscillation in the solution for water depth and flow velocity, which, in turn,
  may result in instability in the solution for bed elevation. Thus, an artificial viscosity term will likely
  have to be introduced into the Exner equation as well. Cui et al. (2006b) found that applying a viscous term
  to the Exner equation may introduce artificial waves in bed elevation that can be on the same order of
  magnitude as the disturbance itself, resulting in an unacceptable solution."
- Node arrangement and Exner differencing in DREAM: not found in the chapter.

**Wu and Nittrouer (2019/2020)**, Basin Research, doi:10.1111/bre.12385, "Impacts of backwater hydrodynamics on
fluvial-deltaic stratigraphy". READ (author's PDF from sedimentology.geo.ttu.edu, Sect. 3 and 3.1, pp. 4-5):
"The 1D numerical model of this study adopted the equations of conservation for the flow and the sediment
transport from the morphodynamic models of Wright and Parker (2005) and Parker et al. (2008b)"; backwater
ODE (1) for H_bf; Exner after Paola and Voller with floodplain-width ratio r_B, mud ratio, sinuosity and
intermittency (Parker 2004); "The moving boundaries are tracked using a deforming grid with a constant number
of computational nodes. Discretization and flow of the calculation of the numerical model follow the method of
Parker et al. (2008b)"; "5,000 years with a 1-year time step". Node count and Exner differencing are not given
in the paper (deferred to Parker et al. 2008b, not read).

### E. Width-changing 1-D codes (FLUVIAL-12; Wu's book; CCHE1D)

- **FLUVIAL-12 (Chang).** SECONDARY (search-engine excerpts of "Generalized Computer Program Fluvial-12
  Mathematical Model for Erodible Channels Users Manual", 1986, catalog record in the Colorado Water
  Conservation Board WebLink, dnrweblink.state.co.us doc 55830; pages not opened by me): five components "water
  routing, sediment routing, changes in channel width, changes in channel-bed profile, and lateral migration";
  width is changed by comparing a section's energy gradient with a weighted average of its neighbors' (the
  same rule SRH-1D Sect. 5.2 adopts, quoted verbatim in [EC: other-packages.md, Sect. 2]), toward uniform power
  expenditure. Grid arrangement and coupling: not found.
- **Wu (2007), Computational River Dynamics (Taylor and Francis).** SECONDARY (Routledge listing and table of
  contents as summarized by search): a 1-D chapter with "formulation of 1-D decoupled flow and sediment
  transport model", "1-D coupled flow and sediment transport" and "justification of decoupled and coupled
  models". Content NOT read. (A PDF found on an unofficial site was not opened.)
- **CCHE1D (Wu and Vieira 2002; Wu, Vieira and Wang 2004, J. Hydraul. Eng. 130(9), 914).** SECONDARY: "non-
  equilibrium transport of nonuniform total load" on dendritic networks; manual and paper not obtained.

### F. Staggered grids and odd-even decoupling (general numerics, read because it names our failure)

**Zijlema (2019 preprint, "submitted to Computers and Fluids", dated August 14, 2019)**, "The role of the
Rankine-Hugoniot relations in staggered finite difference schemes for the shallow water equations" (TU Delft;
PDF from the SWASH documentation site, swash.sourceforge.io/online_doc/rh.pdf). READ, Sects. 1-4:
- On the arrangement (line 130-132 of the text): "These methods all have in common that they employ staggered
  grids: the primitive variables are stored at alternate locations; the water level is stored at a cell centre,
  and the velocity is stored at a cell face. Using this variable storage arrangement is an effective way to avoid
  odd-even decoupling between the surface elevation and flow velocity." And for steady flow, "the continuity
  equation (4) degenerates to a constraint ... This constraint can be dealt with effectively by the use of
  staggered grids."
- On a scalar carried through faces in steady flow (Eqs. 7-10): with the face value as the arithmetic mean of the
  two centers, "This scheme can give rise to a spurious checkerboard mode for density c. Indeed, if the flow
  velocity is divergence free or uniform ... we obtain c_m+1 = c_m-1 which involves alternate c values only,
  allowing unwanted oscillations with a wave length of 2 Dx ... This odd-even decoupling is not detected by the
  scheme and, as a consequence, the checkerboard mode can be unbounded. To prevent spurious oscillations, a first
  order upwind scheme is chosen ... which clearly cured the odd-even decoupling problem."
- The depth at a face that converts velocity to discharge (Eq. 21) is the UPWIND cell's depth ("Alternatively, the
  surface elevation zeta can be taken upwind instead of the water depth h, while the bed level d is determined
  by means of a min operator"); the depth multiplying the surface gradient in momentum (Eq. 25) is the mean of
  the two cells, h_m+1/2 = (h_m + h_m+1)/2, with the gradient a compact two-point difference (zeta_m+1 - zeta_m)/Dx.
- Conclusion of the abstract: "these results support strong evidence on the link between not fulfilling the jump
  conditions and the appearance of odd-even oscillations."

Reading (mine, hypothesis): Zijlema's Eq. 8 is, in structure, FluvTree's form 1 (trapezoid): a face quantity
formed as the mean of the two centers lets a (-1)^m pattern pass unseen. Form 3 (centered, i-1 to i+1) is the
collocated counterpart, with the same blind spot. A staggered arrangement with compact two-point differences
at faces (Delft, MIKE flow) removes the blind spot for the flow; the sediment flux still needs an upwind-biased
face value.

- **Siviglia, Vanzo and Toro (2022)**, Adv. Water Resour. 159, 104062 (open access, CC BY-NC-ND). READ
  (Introduction, p. 1, as a review of the coupling question): "In the decoupled approach the solution is
  obtained assuming a fixed bed configuration. First are solved the hydrodynamic equations and then the Exner
  equation by using the new hydrodynamic variables (Cunge and Perdreau, 1973; Defina, 2003; Krishnappan, 1985;
  Wu et al., 2004)." "Cordier et al. (2011) conducted numerical experiments demonstrating that the decoupled
  approach may fail, producing unphysical instabilities, even using a robust and well-balanced numerical scheme
  for shallow-water system. From a physical point of view the decoupled approach is justified when the bed
  weakly interacts with the hydrodynamic waves, a condition that holds only for situations far from critical
  conditions Carraro et al. (2018); De Vries (1965); Lyn and Altinakar (2002), i.e. when the Froude number
  (Fr) << 1 or >> 1." The ratio psi = dq_b/dq "is a measure of the intensity of total bedload in the flow usually
  in the range 0 < psi < xi of order O(10^-2) (De Vries 1965; Lyn and Altinakar 2002)" (p. 2). This is the
  secondary source for de Vries (1965) here; de Vries (1965) itself NOT read.

- **Johnson and Zyserman (2002)**, Coastal Eng. 46(2), 109-126, doi:10.1016/S0378-3839(02)00054-6 (DHI).
  SECONDARY (abstract as rendered by search; publisher page not opened): high-wave-number spatial oscillations in
  simulated bed levels arise because the bed celerity depends on the bed level (nonlinear transport-bed link),
  generating higher harmonics; remedy is a Lax-Wendroff bed update plus a filter that dissipates high wave
  numbers and leaves features resolved by seven or more grid points unaffected.

- **Correia, Krishnappan and Graf (1992)**, J. Hydraul. Eng. 118(3), 476-494. SECONDARY (catalog abstracts via
  search): fully coupled 1-D unsteady model (FCM); mass and momentum equations solved together by a Preissmann
  four-point implicit scheme, with the bed-change rate included in the coupled system; test of deposition
  upstream of a dam. Not read.
- **Holly and Rahuel (1990); Saiedi (1997); Jansen et al. (1979); Vreugdenhil (1982); de Vries (1965); Sieben
  (1999); Hudson and Sweby (2003)**: not read (see the list of what could not be verified).

## G. What the sources say, taken together (each point traced to Sects. A to F)

1. **Arrangement of the bed.** Every code read that moves the bed keeps the bed, the section geometry and the
   transport capacity at the same point, the cross-section or cell center, and balances sediment on a control
   volume around it: HEC-RAS "from the midpoint between the cross section and the next one upstream to the same
   midpoint downstream"; SRH-1D "a control volume centered on each cross section"; BASEMENT cells with edges
   midway; Delft cells; Parker, Moodie and Chadwick nodes with Dx control volumes (A, B, D). None stores the
   bed at faces.
2. **Arrangement of the flow.** Two families. Collocated (HEC-RAS, HEC-6, SRH-1D steady, MASCARET, MAST-1D,
   Parker's AgDegBW, Moodie, Chadwick, Lamb et al. 2012, SOBEK-RE, CONCEPTS): level and depth at nodes, the reach
   friction an average of the two nodes (arithmetic, geometric, harmonic, average conveyance, a psi or Froude
   weight, or the trapezoid/predictor-corrector of the depth ODE). Staggered (Delft3D, D-Flow FM, SOBEK 2/3,
   MIKE 11 flow, SRH-1D unsteady): level at centers, discharge and the momentum balance at faces, the face
   friction at the face (Delft: the face's own section at an upwind depth; MIKE 11: at the Q-point with its own
   Q), no two node slopes averaged; the stated reason is to prevent
   2 Dx oscillations of the water level (Delft, citing Stelling 1984; Zijlema 2019: "an effective way to avoid
   odd-even decoupling").
3. **Where the transport slope comes from.** Almost everywhere the node's own friction slope (Q/K)^2, or
   equivalently the stress from the node's own depth and velocity. The two codes that tried energy-line
   differences for transport report trouble with them: HEC-RAS (the two-reach "cell centered" slope "causes
   numerical instabilities (leap-frog errors)", replaced by the one-reach downwind slope) and COURLIS (head
   differences "led to high bed instabilities"; local slope "highly recommended"). Moodie and Chadwick use the
   centered two-reach BED slope inside the depth ODE (Chadwick: "more stable when exner causes numerical
   diffusion"), with stress from the local depth.
4. **Where the sediment flux is formed.** At the faces of the node's control volume, from node capacities,
   upwinded or upwind-biased: pure upwind (HEC-RAS, COURLIS, MAST-1D, Delft default, BRI-STARS); a blend a_u
   (Parker, with the explicit advice that a_u = 0.5 is best under normal flow and a_u > 0.5 is needed with a
   backwater; Moodie a_u = 0.8; Chadwick 0.75; Elv; BASEMENT theta); an upwind relaxation (SRH-1D adaptation
   length); MIKE 11's Preissmann box with psi > 0.5 against "short wave oscillations (wave length 2 dx)". The
   central option is offered and described as "more accurate ... less stable (less damping)" (Delft). **On
   this the consensus is clear: cell-centered bed, face flux, upwind-biased.** No code computes the capacity of
   a face section built from the two neighboring cells, as FluvTree does.
5. **Coupling.** Every code read is split (flow, then bed), the bed explicit or linearized-implicit (MIKE 11).
   The papers disagree in emphasis: Cao et al. (2002) find the asynchronous procedure inaccurate and call for a
   synchronous solve; Cui et al. (1996) and Kassem and Chaudhry (1998) find decoupled results close to coupled
   ones, even near Fr = 1; Siviglia et al. (2022) summarize that decoupling is justified for Fr << 1 or >> 1.
   The wiggles the codes report are spatial (2 Dx), not a splitting instability, and the remedies are spatial
   (upwinding, staggering, filtering, three-point smoothing): Johnson and Zyserman (2002) trace bed oscillations
   to the dependence of bed celerity on bed level and filter them; Olesen (1981) treats the choice of bed
   scheme as a choice of numerical diffusion ("pseudo-viscosity"). Cui and Wilcox (2008) warn that artificial
   viscosity in Exner "may introduce artificial waves in bed elevation".
6. **Channel and floodplain.** Conveyance split between channel and floodplain everywhere; bed-material
   capacity from the channel alone everywhere; a floodplain store only in MAST-1D (A). Not changed by this study.
7. **Junctions.** Collocated steady codes: energy balance per tributary (HEC-RAS, SRH-1D) or equal water level
   (MASCARET, MIKE); staggered codes: a shared water-level node; sediment summed. Not changed by this study.
8. **Cell size against the backwater length** (computed here from the sources' parameters): Moodie et al.
   (2019) 105 cells per L_b = H/S; Chadwick et al. (2019) about 33 nodes per L_b at the start (inferred
   scaling). Both are explicit, nodal, a_u-blended.

## H. Recommendation for FluvTree (mine; not a statement of any source)

The question the sources answer is narrower than ours: none couples a steady backwater and the bed in one
implicit solve, and none has faces carrying their own section. What carries over is the arrangement and the
location of the bias.

1. **Keep thalweg, floodplain, width and the flow state at cell centers; keep the sediment balance on the
   cell.** This is the consensus (G1, G4) and is what FluvTree has.
2. **Put the energy (momentum) balance on the faces, one equation per face, as the staggered codes do**:
   E[i] - E[i+1] = L S_face, with S_face the friction slope of the face section. This is AW's 2026-11-28
   proposal and the Delft/MIKE arrangement. Do not add a separate face depth as a free unknown: in every
   staggered code read, the face depth is derived from the centers (Delft: upwind depth; Zijlema Eq. 21
   upwind, Eq. 25 mean).
3. **The derivation of the face depth decides whether the 2 Dx mode is seen.** If the face depth and geometry
   are the means of the two centers, the face equation is blind to the alternation of form 1 (thalweg down,
   depth up, same water surface), exactly as Zijlema's Eq. 8 is blind to c_m = (-1)^m c~. If the face depth is
   the upwind center's, the mode is seen, but the scheme is first order (this is form 2, with its 4 m error on
   1-km gravel cells). The sources' compromise is a biased blend: MIKE 11's steady option (phi = 1/2 at low
   Froude number, rising to 0.9 on the upstream section near Fr = 1), SOBEK-RE and CONCEPTS (psi), Parker's
   a_u. My suggestion, to test: S_face = a S(upstream center) + (1 - a) S(downstream center), or the face depth
   by a limited upwind reconstruction (h_face = h_up + (1/2) phi(r) (h_up - h_upup), minmod or van Leer
   phi), which is second order where the profile is smooth and falls to upwind at a 2 Dx extremum. The blend
   with a = 0.5 is form 1 and a = 1 is form 2; the experiment is the Jacobian's condition number and the 1-km
   gravel error as a function of a (Parker's and Moodie's working values 0.75 to 0.8 are a starting range,
   not a recommendation from them for this equation).
4. **Sediment at faces.** FluvTree's face-section capacity has no precedent (G4). If it is kept, its face
   geometry is a mean of two cells and carries the same potential blindness as item 3; the precedent everywhere
   is capacity at the center, upwinded or a_u-blended to the face. A switch between the two, with the same a,
   would let the two be compared on the sand backwater that stalls.
5. **Keep the coupled solve.** The literature gives no reason to split; the stall is spatial, and splitting
   would only move it (G5). Cao et al. (2002) support the synchronous solve.
6. **Resolution.** Report cells per backwater length H/S for the sand runs that stall, beside Moodie's 105 and
   Chadwick's ~33; the drop of energy per cell in a backwater is what brought a face to zero (checklist,
   2026-12-01).

## I. What I could not verify

- Not read at all (paywalled or not found): Lyn (1987) and Lyn and Altinakar (2002) beyond search fragments;
  Kassem and Chaudhry (1998) beyond the abstract fragment; Cao et al. (2002) beyond the abstract; Cui et al.
  (1996) beyond the abstract; Correia et al. (1992); Holly and Rahuel (1990); Saiedi (1997); Sieben (1999) and
  the "4.1.7 Wiggles" thesis section; de Vries (1965); Vreugdenhil and de Vries (1967); Vreugdenhil (1982);
  Jansen et al. (1979); Stelling and Duinmeijer (2003) and Stelling (1984); Hudson and Sweby (2003); Johnson and
  Zyserman (2002); Wu (2007) book; CCHE1D manual and Wu et al. (2004); GSTARS 2.1/3 manuals; FLUVIAL-12 manual
  (pages blocked); DREAM papers (Cui et al. 2006a, b); Parker et al. (2008b); Chatanantavet et al. (2012) Text
  S1; Nittrouer et al. (2012); Ganti et al. (2016, 2019); Lauer and Parker (2008); Viparelli papers;
  RVR Meander papers; BASEMENT confluences.
- Grid and Exner scheme of Chatanantavet et al. (2012) and Lamb et al. (2012): not found; that they match the
  Moodie and Chadwick codes is UNVERIFIED.
- Chadwick et al. (2019): that x is scaled by L_b is my inference from the paper's use of L_b units.
- Rows of Sect. A rest on the 2026-11-28 reports, which read the manuals; I did not re-read those manuals.
- No computation was run beyond the two cell-count ratios in Sect. D; the recommendation in Sect. H is untested.

---

**Summary.** The codes agree on the bed and disagree on the flow. Every 1-D morphodynamic code read keeps bed,
section and transport capacity at the cell center and forms the sediment flux at the faces from center
capacities with an upwind bias: pure upwind in HEC-RAS, COURLIS, MAST-1D and Delft, or Parker's blend a_u, which
his own Chapter 20 notes require above 0.5 once a backwater is present (0.75 to 0.8 in the Lamb-group delta
codes, which resolve the backwater length with about 33 to 105 cells). For the flow, collocated codes average
two node friction slopes and staggered codes (Delft, MIKE) put the momentum balance on faces at an upwind
depth, explicitly to avoid 2 Dx modes; codes that took transport slopes from energy-line differences (HEC-RAS,
COURLIS) report leap-frog or bed instabilities. All are split in time; the coupling literature is divided and
does not explain the stall, which is spatial. My recommendation, untested: energy balance on faces with an
upwind-biased or limited face depth, centers holding the state, and a switch to compare FluvTree's face-section
capacity against an upwind-biased center capacity.

STATUS: COMPLETE
