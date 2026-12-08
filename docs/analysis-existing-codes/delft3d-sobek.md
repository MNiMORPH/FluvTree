STATUS: COMPLETE

# Deltares codes: Delft3D 4, D-Flow FM (Delft3D FM, 1D network and D-Morphology), SOBEK / SOBEK-RE / D-Flow 1D

Survey for the brief in `BRIEF.md` (2026-11-28). The report comes first; the findings log, in the order found, follows the list of sources.
Every claim carries its source; anything not read in a manual or in source is marked UNVERIFIED.
Quotations are verbatim, so the British spellings and the typographical errors of the Deltares manuals and
source comments (for example "centre", "modelling", "feauture", "algoritm") are kept inside quotation marks.

## Report

Section numbers F1 to F11 refer to the findings log below, which holds the quotations, equations, pages, files
and line numbers. Nothing was built or run; everything here was read in the manuals (nightly drafts dated
28 November 2026) and in the source at commit `77a8f23` of `github.com/Deltares/Delft3D`.

### The codes

| | Delft3D 4 (Delft3D-FLOW with morphology) | D-Flow FM (Delft3D FM), with 1-D networks and D-Morphology | SOBEK-RE | SOBEK 2 / SOBEK 3 (D-Flow 1D) |
|---|---|---|---|---|
| Maintainer | Deltares | Deltares | Deltares (legacy; from Rijkswaterstaat/RIZA and Delft Hydraulics) | Deltares |
| URL | `github.com/Deltares/Delft3D`, `src/engines_gpl/flow2d3d` | same repository, `src/engines_gpl/dflowfm`, `src/utils_gpl/flow1d`, `src/utils_gpl/morphology` | same repository, `src/utils_gpl/flow1d_implicit` (F6) | `deltares.nl`; manuals at `content.oss.deltares.nl/sobek2`, `/sobek3` |
| Language | Fortran | Fortran (C++ for DIMR) | Fortran (1990s, converted to free form) | closed (SOBEK 3 has a .NET shell and Python scripting inside its GUI) |
| Open source | yes | yes | source is in the open repository | no; the morphology of SOBEK 3 uses the open Delft3D library |
| License | GPL version 3 (header has no "or later") (F5) | AGPL version 3 (kernel and `flow1d`); morphology library GPL version 3 (F5) | no license text in the files; under `utils_gpl`; UNVERIFIED which license | proprietary |
| Compatible with GPL-3.0-or-later | to adapt: yes, and the result is then GPL-3.0 only; my reading (F5) | to adapt: only by keeping those parts AGPL (GPL v3 Sect. 13); as a separate program: no issue | ask Deltares | no source |
| Alive | yes (same repository, commit of 2026-11-27; manual 4.07.03 of 28 Nov 2026) | yes (version 2027.01 manuals) | kept as the "SRE" implicit 1-D solver option of D-Flow FM (F3, F6) | manuals rebuilt nightly; SOBEK 3 morphology "limited support" (F8) |
| Install | compile (CMake, Intel compilers, containers) or Deltares service package | same; no pip, no conda (F11) | compiled with D-Flow FM | Windows installers from Deltares |
| Python | BMI through DIMR (named as a component, F11); UNVERIFIED in practice | BMI shared library `libdflowfm.so`, driven by `bmi-python` (`bmi.wrapper`); input files by `hydrolib-core` (F11) | none of its own | SOBEK 3 internal scripting only |
| Solves | 2-D and 3-D shallow water on a structured staggered grid; bed load, suspended load, bed update with MorFac | the same on unstructured grids, plus 1-D networks with tabulated cross-sections (main, floodplain 1, floodplain 2) | 1-D unsteady flow (Preissmann box), sediment transport, morphology, graded sediment, on networks | 1-D unsteady flow on a staggered grid; SOBEK 3 adds 1-D morphology through the Delft3D library |

### How they handle the ten problems

**1. Where the friction slope lives; staggering; odd-even modes.**
Delft3D 4, D-Flow FM and SOBEK 2/3 are staggered: water level at cell centers, velocity (discharge) at faces
(F9, F2, F8). The momentum equation is written at the face only. Its pressure term is the drop of the water
level between the two adjacent centers; its friction term uses the face's own section: in 1-D the cross-section
interpolated to the face from the two bracketing definitions, at an **upwind** water depth (F8, Eq. 2.12; F3,
`getprof_1d`), with conveyance summed over the sub-sections. No friction slope is ever averaged between two
sections, and no friction slope is computed at a center. Delft3D's manual gives the reason for staggering in
one line: "Staggered grids for shallow water solvers prevent spatial oscillations in the water levels; see e.g.
Stelling (1984)" (F9). (Advection of momentum, and so the kinetic part of the energy line, is a separate
upwind or momentum-conserving term; the "Flooding scheme" switches to a Bernoulli-consistent form in
contractions, F9.)
SOBEK-RE is the counter-example: collocated water level and discharge in a Preissmann box, with the friction
term of a reach equal to `(1 - psi)` times the friction slope of its upstream section plus `psi` times that of
its downstream section (F7). With `psi = 0.5` that is the rule that gave FluvTree its odd-even mode. Deltares
left this scheme for the staggered one in SOBEK 2, SOBEK 3 and D-Flow FM, and names robustness as the reason
(F8).
Sediment: transport capacity is computed at the centers, from the center's own depth and a center velocity
(in 1-D, discharge over area, main-channel part), not from a slope. It is carried to the faces by first-order
upwinding: the face takes the capacity of the center on the upstream side (F2, F3). The manual: the central
alternative "is more accurate, it is less stable (less damping)" (F2). SOBEK-RE used upwind plus a limited
second-order (Lax-Wendroff type) correction that falls back to pure upwind at extrema (F7).
Bearing on FluvTree (my interpretation, marked as hypothesis): FluvTree's face slope, the drop of the energy
line between centers, is the staggered rule. Its center slope across two cells has no counterpart in these
codes: they take the center's transport state from its own depth and from the discharge, both of which see a
cell-to-cell alternation directly, and they rely on the upwind face flux to damp it. The remaining 3.5 %
alternation of width in FluvTree sits in the quantity (the center's two-cell slope) that these codes do not
have.

**2. Depth and capacity at a face between unlike sections.**
They do not compute a capacity at the face. The face takes the upstream center's capacity (upwind), times a
morphological width of the face (F3: `wu_mor`, the main-channel width interpolated between section
definitions). For the flow, the face has the interpolated section at the upwind depth (F8); Delft3D's bank
overtopping example argues for the upwind (not the mean) water level at such a face (F9). A cell or neighbor
with depth below `SedThr` passes no bed load (F2, F3).

**3. Sediment partition between channel and floodplain; overbank deposition.**
In 1-D (D-Flow FM and SOBEK-RE) the floodplain carries water and no bed-material transport. Transport is
driven by the main-channel velocity `u_main = u (K_main/K_total)(A_total/A_main)` with the main channel's
Chezy value, over the main-channel width (F3); SOBEK-RE computes transport "in every gridpoint of the main
section" over a user-given "sediment transporting width" (F6). There is no exchange between channel and
floodplain stores, and no overbank deposition of bed material, in the 1-D codes. Suspended (fine) sediment
with an advection-diffusion equation exists in 2-D and 3-D; the released 1-D suite states that "transport
processes (salinity, temperature, sediments, tracers) cannot be simulated in 1D" (F10). Floodplain deposition
is a 2-D result in this family, obtained by resolving the floodplain with cells.

**4. A channel that fills; a channel as wide as its valley; minimum depth.**
D-Flow FM 1-D (F3, `fm_update_crosssections`): the deposit (mean bed change times main width) fills the part
of the tabulated section below the top of the main channel, each level moved "proportional to the depth
relative to reference level"; when the deposit exceeds the area below that level, the code goes on to "fill
uniformly above reference level" and deletes the buried levels from the table, so a filled channel becomes the
next wider level of the same table (the floodplain becomes the bed), with widths unchanged. SOBEK-RE offered
two user options for the same step: "erosion/sedimentation spread equally over transport width" or
"proportional to local depth" (F6). Minimum depth: `SedThr` (default 0.5 m in the keyword table; 0.1 m in the
manual's example file), below which a cell has no transport and no exchange with the bed (F2); if one bed step
raises the bed above the water surface, the water level is set to the bed and the cell is set dry (F2). A
bedrock floor is a linear taper of capacity over the last `Thresh` of sediment thickness, applied upwind (F2);
SOBEK-RE had two "reduction functions" for a non-alluvial layer (F6).

**5. Evolving channel width; bank erosion and accretion laws in 1-D.**
None. The 1-D section keeps its tabulated widths; only levels move (F3, F6). The only "bank erosion" in the
standard code is the 2-D dry-cell erosion factor `ThetSD`: a fraction of a wet cell's erosion is taken from its
dry neighbor cells, optionally scaled by `(h - SedThr)/(HMaxTH - SedThr)` (F2, F9). It has no accretion
counterpart and no physical bank law. Width change in this family is what a 2-D grid resolves, plus slope
limits (wet-slope avalanching, F2). SOBEK-RE's "sedredge" branch (two parallel channels with separate beds,
F6) is the nearest 1-D relative, and it is not a width law.

**6. Sediment boundary conditions.**
Bed (keyword `IBedCond`, F4): 0 free; 1 bed level fixed; 2 and 6 depth or bed level as a function of time; 3
and 7 rate of change of depth or bed level; 4 and 5 bed-load transport rate imposed, with or without pores.
"Free" at an inflow is an equilibrium condition: the boundary link carries the capacity of the boundary cell,
which mirrors the first inner cell, and the boundary bed copies the inner neighbor (F4). An outflow boundary is
always treated as free. The bed level condition sits one cell outside the domain, so "the bed level at the
first grid cell inside the model domain will not exactly behave as you imposed" (F2). Suspended load:
Dirichlet concentration, or zero-gradient Neumann (`NeuBcSand`, formerly `EqmBc`, "equilibrium concentration
at inflow boundaries") (F4). SOBEK-RE: `S = f(t)`, `S = f(Q)`, or `z = f(t)` at inflow (F6). Flow boundaries
are the usual water level, discharge and Q-h relations; D-Flow 1D has no normal-depth option that I found
(UNVERIFIED; not searched for).

**7. Confluences and bifurcations.**
Flow: a junction is one water-level point shared by its branches (F8: "Connection Nodes and Boundary Nodes are
zeta-calculation points"; in D-Flow FM "A junction in a 1D model is not different than a 2D triangular cell
connected to three cells", F2). So the water level is common and each branch's momentum equation at its first
face supplies its own velocity head and friction; there is no energy-versus-momentum junction option of the
HEC-RAS kind. Sediment at a confluence: the plain mass balance of the junction cell (all inflowing transport
goes to the one outflowing branch; SOBEK-RE says so explicitly, F6). At a bifurcation, a nodal point relation
overwrites the computed link transports (F2): a power function of discharge and width ratios (after Wang et
al., 1995), a table of sediment ratio against discharge ratio, or Bolla Pittaluga et al. (2003). SOBEK-RE:
proportional to discharge (default), linear, or a ratio table (F6). The bed level at a D-Flow FM junction node
is the lowest of the attached sections (F3).

**8. Coupling of flow and bed; time stepping.**
Split and explicit in the bed. Each time step: unsteady flow step (semi-implicit in the water level,
theta-scheme; ADI in Delft3D 4); transport from the new flow; bed updated by the flux divergence times MorFac;
bed levels handed back to the flow for the next step (F2, F4, F9). The manual is frank: the system "is still
not treated as a fully coupled system of equations. The decoupling assumes a weak interaction between the
processes. As the celerities of the equations become closer, the interactions become stronger and the errors
due to decoupling increase" (F2). Time-step control: the flow's advective Courant number (`CFLMax` 0.7), and
for the bed a cap on bed level change per step, `DzbDtMax` (default 0.1 m), which cuts the step (F3, F4);
SOBEK-RE subdivided the morphological step by a bed-celerity Courant number (F6). No quasi-steady backwater
option, no Newton iteration on flow and bed together.

**9. Run speed.**
The morphological factor (F10), with the hydrograph compressed in time by the same factor for rivers, and a
time-varying factor for quiet periods; an explicit, cheap bed step; a semi-implicit flow step that is free of
the gravity-wave limit; MPI. Nothing in these codes resembles FluvTree's implicit steps of years to centuries:
they take flow-scale steps (minutes) and multiply the bed change.

**10. Supercritical and transcritical flow.**
Delft3D 4: the Flooding scheme (Stelling and Duinmeijer, 2003), momentum-conserving in expansions and
Bernoulli-consistent in contractions, "effective and accurate for rapidly varying flows [...] hydraulic jumps
or [...] bores" (F9). D-Flow 1D: the staggered "Delft-scheme [...] can deal with phenomena such as
drying/flooding, super-critical flow and it guarantees a solution for every time step" (F8). D-Flow FM lists
"hydraulic jumps, bores and flood waves" among its capabilities (FM-UM-1D2D Sect. 2.2, pdf p. 32). These are
all shock-capturing unsteady solvers on a staggered grid with upwind face depths; a jump appears as a smeared
front. SOBEK-RE (Preissmann box) only flags high Froude numbers (F7). None of this transfers to a steady
step-backwater solve.

### Recommendation

- **Dependency: no.** Fortran under AGPL or GPL version 3 with no pip or conda package, built in containers
  with Intel compilers; and it lacks what FluvTree is building (two stores, exchange, width as a state,
  implicit long steps).
- **Source to adapt: ideas, not code.** Worth taking as designs, each small enough to re-implement:
  (a) capacity at centers from the center's own depth and discharge, upwinded to faces, with the central form
  as an option (F2, F3): the tested answer in this family to problem 1; (b) the main-channel velocity from the
  conveyance split, `u_main = u (K_main/K_total)(A_total/A_main)` (F3); (c) the rule for a channel that fills:
  fill below the bank top in proportion to depth, then become the next level (F3), and SOBEK-RE's two options
  (F6); (d) nodal point relations for a later bifurcation (F2); (e) a cap on bed change per step as a step
  controller (`DzbDtMax`, F3, F4); (f) the linear taper of capacity over a threshold thickness above bedrock
  (F2), which FluvTree's queued "non-erodible bed with a taper" could be compared with. If any code is copied,
  take it from the GPL-version-3 morphology library, not from the AGPL kernel, and accept that FluvTree as
  distributed becomes GPL-3.0 only (my reading; F5).
- **Independent check: possible, limited, and not cheap.** D-Flow FM 1-D with a tabulated main-plus-floodplain
  section, Engelund and Hansen or Meyer-Peter and Mueller (both in the library, DMOR-UM Sect. 8.5.4 and 8.5.5),
  an imposed load upstream (`IBedCond` 4) and a water level downstream, can be driven from Python through BMI
  (`bmi-python`; F11) or simply run and read from its NetCDF output. It would check a fixed-width channel with
  a floodplain that carries water: backwater profile, aggradation and incision of the channel bed, the
  filling of a backwater. It cannot check width change, exchange, or floodplain deposition, since it has none.
  Costs: obtain or build the executable (container build; or ask Deltares), write the 1-D network, section and
  morphology files, and note that 1-D morphology is not a supported feature of the released 1D2D suite (F10).
  Delft3D 4 could run the same reach as a strip of cells one wide, without a compound section.
  Not attempted here.

## Sources checked

(every source opened, dead ends included)

All opened 2026-11-28. "pdf p" is the page index of the PDF file, not the printed page number.

| Tag | Source | Result |
|---|---|---|
| SRC | `https://github.com/Deltares/Delft3D`, shallow sparse clone, HEAD `77a8f2306e0e94533d3b6eb78b8e20dddf84ca11` (commit dated 2026-11-27, "UNST-10106 Fixed several tests ...") | obtained; holds Delft3D 4 (`src/engines_gpl/flow2d3d`), D-Flow FM (`src/engines_gpl/dflowfm`), the shared morphology library (`src/utils_gpl/morphology`) and the 1-D library (`src/utils_gpl/flow1d`) |
| SRC-README | `README.md` and `LICENSE` of that repository | read |
| D3D4-UM | Delft3D-FLOW User Manual, version 4.07.03, revision 81439, 28 November 2026, 782 pdf pages, `https://content.oss.deltares.nl/delft3d4/Delft3D-FLOW_User_Manual.pdf` | obtained |
| FM-UM | D-Flow Flexible Mesh User Manual (2D3D), version 2027.01, revision 81458, 654 pdf pages, `https://content.oss.deltares.nl/delft3dfm2d3d/D-Flow_FM_User_Manual.pdf` | obtained |
| FM-UM-1D2D | D-Flow Flexible Mesh User Manual (1D2D suite), version 2027.01, revision 81458, 634 pdf pages, `https://content.oss.deltares.nl/delft3dfm1d2d/D-Flow_FM_User_Manual_1D2D.pdf` | obtained |
| FM-TRM | D-Flow Flexible Mesh Technical Reference Manual, version 2027.01, revision 81397, 214 pdf pages, `https://content.oss.deltares.nl/delft3dfm2d3d/D-Flow_FM_Technical_Reference_Manual.pdf` | obtained |
| DMOR-UM | D-Morphology User Manual, version 2027.01, revision 81402, 210 pdf pages, `https://content.oss.deltares.nl/delft3dfm2d3d/D-Morphology_User_Manual.pdf` | obtained |
| F1D-TRM | D-Flow 1D Technical Reference Manual (SOBEK 3), version 3.8.0, revision 80735, 221 pdf pages, `https://content.oss.deltares.nl/sobek3/D-Flow1D_Technical_Reference_Manual.pdf` | obtained |
| F1D-UM | D-Flow1D User Manual (SOBEK 3), version 3.8.1, revision 81337, 166 pdf pages, `https://content.oss.deltares.nl/sobek3/D-Flow1D_User_Manual.pdf` | obtained |
| SOBEK2-UM | SOBEK (2) User Manual, version 1.00, revision 80288, 940 pdf pages, `https://content.oss.deltares.nl/sobek2/SOBEK_User_Manual.pdf` | obtained |
| dead | `https://content.oss.deltares.nl/sobek3/D-Morphology_1D_User_Manual.pdf` | HTTP 404 (file name was a guess) |
| dup | `https://content.oss.deltares.nl/delft3d/D-Flow_FM_User_Manual.pdf`, `.../delft3d/D-Morphology_User_Manual.pdf`, `.../delft3d/D-Flow_FM_Technical_Reference_Manual.pdf` | byte sizes identical to the `delft3dfm2d3d` copies; not read separately |

| SRC-SRE | `src/utils_gpl/flow1d_implicit/` of SRC (SOBEK-RE flow, sediment, morphology source): `flow1d_implicit/src/flnorm.f90`; `morpho/src/` module descriptions of MORPH, MOADCS, MOEQTW, MOPRLD, MOITIP, MOCOUR, MOIBOU, MOITNO, SENORB, SENODE, SEDSPR, SEDSLI, SEDSRA, SEBOUN, SECSED, SENLAY, MOMLEV; code of MOMLEV, MOEQDZ, MOPRDZ, MOITIP | read |
| SRC-FM | D-Flow FM kernel files read: `compute_sediment/` `m_fm_update_crosssections.f90`, `fm_upwbed.f90`, `fm_mor_maxtimestep.f90`, `setucxqucyq_mor.f90`, `m_fm_bott3d.f90` (driver and boundary routines), `fm_erosed.f90` (parts); `compute/getprof_1d.f90` (lines 100 to 240); `dflowfm_lib/src/unstruc_bmi.F90` (entry points) | read in part; `fm_erosed.f90` and `m_fm_bott3d.f90` not read in full |
| SRC-D3D4 | `src/engines_gpl/flow2d3d/packages/flow2d3d_kernel/src/compute_sediment/bott3d.f90` (grep only), file list of that directory | skimmed, not read in full |
| SRC-DOC | `doc/compiling_Linux.md`, `doc/development.md`, `src/engines_gpl/dimr/docs/source/DIMRAndBMIDesign.md` (opening) | read |
| web | `https://github.com/openearth/bmi-python` | fetched (summary by the fetch tool; README usage line quoted) |
| web | `https://github.com/Deltares/HYDROLIB-core` | fetched; page does not list file formats or release date |
| web | `https://ecomomo-lab.github.io/dycove-model/_modules/dycove/sim/engines/DFM_hydro.html` | fetched; shows `bmi.wrapper` driving `libdflowfm.so` and `libdimr.so` |
| web search | "Delft3D FM dimr BMI python bmi.wrapper xmipy ..." | found DyCoVe; no official Deltares Python example found; nothing on `xmipy` |
| web search | "Delft3D FM Linux container image ... containers.deltares.nl ..." | leads only (a registry path in a user issue, a community Docker Hub image); none verified |
| not found | SOBEK-RE technical reference and the functional designs S-FO-001.5KV, S-FO-002.2KV, S-FO-002.3KV cited in the source headers | not on `content.oss.deltares.nl` under the names tried; not searched further |
| not done | `oss.deltares.nl` svn (the older hosting) | not opened: the GitHub README states that the repository holds the engines of both suites |
| not read | FM-UM (2D3D) beyond what FM-UM-1D2D and FM-TRM gave; SOBEK2-UM beyond a keyword search | noted so that a restart knows |

## Findings log (in the order found)

### F1. The repository and its licenses (SRC-README)

- One repository now holds both generations: "This Delft3D repository contains the source code of the simulation
  engines of the Delft3D 4 and Delft3D Flexible Mesh Suites" (`README.md`). Delft3D 4 "supports only structured
  grids. Its successor, the Delft3D FM Suite, allows for unstructured grids including 1D networks."
- License sentence, `README.md`: "Most simulation engines are licensed under AGPL-3.0 or GPL-3.0, several utility
  libraries are licensed under LGPL-2.1, and several third-party packages under their original license. Details
  are listed in the respective subdirectories or source files." The top-level `LICENSE` names AGPL, GPL and LGPL
  for Deltares-owned code and ships `agpl-3.0.txt`, `gpl-3.0.txt`, `lgpl-2.1.txt`.
- Alive: HEAD commit dated 2026-11-27; the manuals on `content.oss.deltares.nl` are nightly builds dated
  28 November 2026 and are stamped DRAFT.

### F2. D-Morphology manual (DMOR-UM): transport at faces, Exner, MORFAC, dry cells, thresholds, nodal points

Printed page = pdf page minus 9.

- **Where transport is computed and how it reaches the faces** (Sect. 8.4.6, printed p. 56): "As the control
  volume for bed level change calculations is centred on the water level points, see Figure 8.5, the bedload
  transport vector components are actually required at the velocity points, rather than at the water level points
  where Sx and Sy are calculated. By default, we use a simple "upwind" numerical scheme to set the bedload
  transport components at the velocity points as this ensures that the bed will remain stable. For each active
  velocity point the upwind direction is determined by summing the bedload transport components at the water
  level points on either side of the velocity point and taking the upwind direction relative to the resulting net
  transport direction. The bedload transport component at the velocity point is then set equal to the component
  computed at the water level point immediately "upwind" [...] It is possible to switch from upwind to central
  approach by setting the UpwindBedload keyword in the morphology input file to false; although the central
  approach is more accurate, it is less stable (less damping)."
  So: transport capacity is computed at cell centers (water level points) from cell-center flow, and the face
  flux is the upwind cell's capacity (first-order upwind in the direction of transport), with a central option.
- **Exner and coupling** (Sect. 8.7, printed p. 94 to 96): bed mass balance Eq. (8.339); with constant porosity
  it reduces to Eq. (8.345), `dz_b/dt + alpha_MF/(1-p) sum_i (1/rho_s,i)(d s_b,c,x,i/dx + d s_b,c,y,i/dy) = 0`.
  "The elevation of the bed is updated at each computational time-step." And, on coupling (printed p. 94):
  "Although the bed level and composition are updated every computational time-step, still the equations for
  the hydrodynamics (fluid mass and momentum conservation), the suspended sediment (suspended sediment
  conservation) and the bed updating are decoupled into three separate solve steps. The mathematical system is
  still not treated as a fully coupled system of equations. The decoupling assumes a weak interaction between
  the processes. As the celerities of the equations become closer, the interactions become stronger and the
  errors due to decoupling increase."
- **MORFAC** (Sect. 8.7, printed p. 98): "The implementation of the morphological time scale factor is achieved by
  simply multiplying the erosion and deposition fluxes from the bed to the flow and vice-versa by the
  MorFac-factor, at each computational time-step." "tests have shown that the computations remain stable in
  moderately morphologically active situations even with MorFac-factors in excess of 1 000." The manual tells
  the user to verify by halving it. `MorFac` may vary in time (App. A.8).
- **New bed level to faces** (printed p. 96): "The new bed levels are initially updated at the cell centres; the
  effective bed level at the cell interfaces (used for computing the throughflow areas for the momentum
  equation) are derived from the cell centre levels as specified by DpuOpt." Sect. 8.12 (printed p. 123 to 124):
  the depth at velocity points was once copied upwind from the water level point; "As this may introduce
  instabilities in the flow computation [...] this method has been replaced by setting the depth at U and V
  points equal to the minimum of the adjacent depths in water level points."
- **Dry-cell erosion, ThetSD** (Sect. 8.8.1, printed p. 100): "a scheme has been implemented that allows the
  (partial) redistribution of an erosion flux from a wet cell to the adjacent dry cells. The distribution is
  governed by a user-defined factor ThetSD, which determines the fraction of the erosion to assign (evenly) to
  the adjacent cells. If ThetSD equals zero the standard scheme is used, i.e. all erosion occurs at the wet cell.
  If ThetSD equals 1 all erosion that would occur in the wet cell is assigned to the adjacent dry cells. The
  'wet' and 'dry' cells are in the context of the paragraph above defined as those cells at which the local
  water depth is larger respectively smaller than the threshold depth SedThr for computing sediment transport."
  With `HMaxTH > SedThr`, Eq. (8.347): `theta = min((h - SedThr)/(HMaxTH - SedThr), 1) ThetSD`. This is the only
  "bank erosion" in the standard code path: it is a redistribution of a wet cell's erosion to dry neighbor cells
  of a 2-D grid, not a bank-retreat law, and it has no counterpart for accretion. Other entries of Sect. 8.8:
  dune front slumping, wet-slope avalanching (critical slope `wetslope`, relaxation `avaltime`), immersed
  boundary method.
- **SedThr** (Sect. 8.12, printed p. 123): "If the water depth in a cell is less than SedThr, specified in the
  morphology input file, then the sediment source and sink terms for the suspended sediment fractions [...] will
  be set to zero [...] Furthermore, the bedload transport into (and out of) these cells for 'sand' and 'bedload'
  sediment fractions will be set to zero".
- **Negative depth after a bed step** (Sect. 8.12, printed p. 123): "In rare situations (with high morphological
  acceleration factors) it is possible that, in one time-step, the bed accretes more than the water depth. [...]
  the water surface level for the cell is set equal to the new bed level. The cell will then be set dry."
- **Fixed (non-erodible) layer** (Sect. 8.4.4, printed p. 55): transport out of a cell is multiplied by the
  upwind `f_FIXFAC = DPSED/THRESH`, limited to 0 to 1. This is their bedrock-floor treatment (a linear taper of
  capacity over a thickness `Thresh`).
- **Open boundaries for the bed** (Sect. 8.4.5, printed p. 55 to 56): "At open boundaries the user may either
  prescribe the bed level development or the bedload transport rates." "The bed level boundary condition is
  imposed at the same location where a water level boundary condition is imposed, that is at the grid cell just
  outside the model domain. A consequence of this approach is that the bed level at the first grid cell inside
  the model domain will not exactly behave as you imposed".
- **Nodal point relations, 1-D only** (Sect. 8.11, printed p. 118 to 121): "This feauture is only applicable to
  one-dimensional models in D-Flow FM". Three: (a) Function, generalizing Wang et al. (1995), Eq. (8.431):
  `s_b,j = (S_b,in / B_j) (Q_j / sum Q_j)^k (B_j / sum B_j)^m`; (b) Table, sediment split ratio as a tabulated
  function of the discharge ratio of two outgoing branches, Eqs. (8.432) to (8.435); (c) Bolla Pittaluga et al.
  (2003), one incoming and two outgoing branches, with a transverse transport over a length `alpha_BP B_a` of
  the incoming branch driven by the transverse discharge and the bed step between the two branches,
  Eqs. (8.436) to (8.455). Mechanism (printed p. 119): "A junction in a 1D model is not different than a 2D
  triangular cell connected to three cells (one upstream and two downstream). The morphodynamic module computes
  the sediment transport rate at the flow links as in the 2D case based on the flow conditions at the cell
  centres. Subsequently, the nodal point relation is applied to overwrite the values previously computed."
  Nothing special is said for confluences: the default finite-volume balance of the junction cell applies.
- The D-Morphology manual says nothing about how a 1-D cross-section with floodplains is treated in morphology
  (search of the text for "main channel", "floodplain", "cross-section": no morphological hits). Read from
  source below.

### F3. D-Flow FM source: how a 1-D cross-section with floodplains is treated in morphology

Paths are relative to `src/engines_gpl/dflowfm/packages/dflowfm_kernel/src/dflowfm_kernel/` of SRC at HEAD
`77a8f23`. Line numbers are of that commit.

- **Conveyance by sub-section and the main-channel velocity** (`compute/getprof_1d.f90`, lines 161 to 227):
  `GetCSParsFlow(...)` returns flow area, perimeter and width of the three sub-sections (`af_sub`, `perim_sub`,
  `width_sub`: main, floodplain 1, floodplain 2); `getconveyance(...)` returns the total conveyance `conv` and a
  Chezy value per sub-section `cz_sub`. Then, verbatim (lines 205 to 215):
  ```
  ! For sediment transport the discharge in the main channel is required:
  ! Qmain/ QT = Kmain/KT -> u_main = Kmain/KT * (AT/Amain)
  if (conv > 0.0_dp) then
     u_to_umain(L) = area * cz_sub(1) * sqrt(af_sub(1) / perim_sub(1)) / conv
     cfuhi(L) = ag / (conv / area)**2
     frcu(L) = cz
     frcu_mor(L) = cz_sub(1)
     call getCrossDischarge(perim_sub, af_sub, cz_sub, q1(L), q_sub)
     q1_main(L) = q_sub(1)
     q1_floodplain1(L) = q_sub(2)
     q1_floodplain2(L) = q_sub(3)
  ```
  So the flow solver sees one velocity per link with a friction term built from the total conveyance (divided
  channel: `K = sum_i C_i A_i sqrt(A_i/P_i)`), and sediment transport is driven by the main-channel velocity
  `u_main = u (K_main/K_total)(A_total/A_main)` with the main channel's own Chezy value (`frcu_mor`).
  `fm_erosed.f90` line 306: `u1_tmp = u1 * u_to_umain`. The floodplains carry water and no sediment.
- **Transport width** (`compute_sediment/m_fm_update_crosssections.f90`, `fm_update_mor_width_area`, lines 296
  to 351). Comment and code, verbatim: "Replace morphologically active 1d widths by main channel width from
  cross-section. This could also be chosen as the minimum of the main channel width and the flow width (this is
  apparently how it was implemented in Sobek-RE)." `wu_mor(L) = (1 - factor) * cdef1%plains(1) + factor *
  cdef2%plains(1)`: the morphological width of a link is the main-section width (`plains(1)`), interpolated
  between the two cross-section definitions that bracket the link, and it does not depend on the water level.
  The morphological cell area is `ba_mor(k) = sum over links of dx(L) * wu_mor(L) * acl(L)` (or `1 - acl`).
  Only tabulated ("ZW", width against level) cross-sections are supported: other types give the error "Bed
  level updating has not yet implemented for cross section type" (line 171).
- **Which part of the section moves** (`fm_update_crosssections`, lines 80 to 175). The mean bed level change of
  the cell, `blchg`, is converted to an area per unit length `da = blchg * plains(1)` (main width). The
  reference level `href` is the highest tabulated level whose width is still within the main width
  (`flowWidth(i+1) > plains(1)` ends the search); `aref` is the cross-sectional area below it. Then
  (a) a section of one level is shifted bodily, `height(1) = href + da/w_active`; (b) if `da < aref`, every
  level below `href` is moved "proportional to the depth relative to reference level":
  `height(i) = href - (href - height(i)) * (1 - da/aref)`; (c) if the deposit exceeds the area below `href`,
  "fill uniformly above reference level": levels are removed from the bottom of the table as they are buried.
  The widths of the table are never changed. Consequences: the channel keeps its tabulated widths; deposition
  makes it shallower by squeezing the part below the main-channel top; the floodplain levels never move unless
  the main channel is buried past them; erosion deepens the part below `href` in proportion. There is no bank
  erosion, no width change and no floodplain deposition in 1-D.
- **What the flow solver gets back**: `blchg` is replaced by the change of the deepest point
  (`blchg(nm) = cdef%height(1) - bedLevel`, line 166), which updates `bl`; at a connection node `bl` becomes the
  lowest bed of the attached branches' sections (lines 180 to 210).
- **Face flux, 1-D** (`compute_sediment/fm_upwbed.f90`, lines 82 to 96 with `Pure1D`; lines 99 to 115 otherwise):
  transport capacity is computed at flow nodes (cell centers) by `eqtran`; for a link, if the total transports
  of both adjacent nodes point the same way, the link takes the upstream node's value; if they disagree, the
  link takes the mean (`0.5*(sx(k1)+sx(k2))` in pure 1-D, distance-weighted with `acl` otherwise). With
  `UpwindBedload = false` the mean is used on interior links always. A link is dry for transport if `hu <= epshu`
  or if either node has `kfsed = 0` (depth below `SedThr`, `fm_erosed.f90` line 410:
  `if ((s1(nm) - bl(nm)) > sedthr)`).
- **Node velocity for transport, `Pure1D`** (`compute_sediment/setucxqucyq_mor.f90`, lines 96 to 148, and
  `init_1dinfo.f90`): with the morphology-file keyword `[Numerics] Pure1D` (default `.false.`,
  `morphology_data_module.f90` line 1668, commented "temporary switch for 1D treatment in FM"; read in
  `rdmor.f90` line 826) the node's velocity is the sum of the signed link discharges divided by the sum of the
  flow areas, instead of the 2-D style vector reconstruction. UNVERIFIED whether the main-channel factor
  survives in that branch: the branch reads `q1(L)` (total) and the full flow area from `GetCSParsFlow`, and a
  developer comment in `fm_erosed.f90` (lines 319 to 325) says the routine "does several things and should be
  split" and that `ucxq_mor` "is computed in `setucxucy_mor` and then overwritten here." I did not run it.
- **Depth used in the transport formula**: `h1 = max(0.01, s1(nm) - bl(nm))` (`fm_erosed.f90` line 722), the
  depth over the lowest point of the section; Chezy from the roughness height and that depth (line 786).
- **Time-step limit for morphology** (`compute_sediment/fm_mor_maxtimestep.f90`): for every cell, the sum of
  outgoing total transport (times `max(morfac, 1)`, divided by dry bed density) through its links sets
  `dt = dzbdtmax * ba(k) / sum`; the flow time step `dts` is cut to the smallest such `dt`. That is, an
  explicit bed step with a cap on bed level change per step (`dzbdtmax`), on top of the flow's own Courant limit.
- **A second, implicit 1-D flow solver exists in the same executable**: `flow_solver == FLOW_SOLVER_SRE`
  ("SRE solver", `setucxqucyq_mor.f90` lines 299 to 314; `m_f1dimp`; library `src/utils_gpl/flow1d_implicit`).
  See F6.

### F4. D-Flow FM: order of operations in a bed step, boundary conditions for the bed, time-step cap

- **Order in one time step** (`compute_sediment/m_fm_bott3d.f90`, `fm_bott3d`, lines 64 to 336): suspended
  correction; `fm_adjust_bedload` (bed-slope effect, avalanching, sediment availability) on the link fluxes;
  `apply_nodal_point_relation()`; `fm_bed_boundary_conditions` (imposed transport); 
  `fm_change_in_sediment_thickness` (flux divergence over each cell, link flux times `wu_mor`, divided by
  `ba_mor`); `fm_dry_bed_erosion` (ThetSD); bed layer bookkeeping; `fm_apply_bed_boundary_condition`;
  `fm_update_bed_level`, which calls `fm_update_crosssections(blchg)` for 1-D and `fm_correct_water_level`.
  The flow step has already been taken; the bed is updated explicitly after it, every flow time step.
- **Bed boundary conditions** (DMOR-UM Table A.5, printed p. 139, keyword `IBedCond`; code in
  `fm_apply_bed_boundary_condition`, lines 1525 to 1596): 0 no bed level constraint; 1 bed level fixed; 2 depth
  as a function of time; 3 depth change as a function of time; 4 bedload transport rate prescribed (volume rate
  of bed material, with pores); 5 the same as volume of stone (no pores); 6 bed level as a function of time
  (D-Flow FM only); 7 bed level change as a function of time (D-Flow FM only). In code, a boundary with outflow
  (`u1(lm) < 0`) is forced to case 0; case 0, 4 and 5 give the boundary cell the bed change of its inner
  neighbor (`blchg(nm) = blchg(nm) + blchg(nxmx) * alfa_mag`), and after the update "Free morpho boundaries get
  Neumann update": `bl(boundary) = bl(inner neighbor)` (lines 1906 to 1915). Composition conditions `ICmpCond`
  0 to 3.
  So their answer to "upstream sediment boundary": either an imposed load (4, 5), or an imposed bed level or
  rate of bed level change (1, 2, 3, 6, 7), or free (0), which is an equilibrium inflow: the inflow link takes
  the transport of the first inner cell (`fm_upwbed.f90` lines 168 to 182, "inflow and wet":
  `e_sn(Lf,l) = csu*sx(k1,l) + snu*sy(k1,l)` with `k1` the boundary node, whose bed and velocity mirror the
  inner cell). For suspended load: Dirichlet concentration if given, zero-gradient Neumann otherwise (DMOR-UM
  Sect. 8.1.8.2, printed p. 34 to 35; in Delft3D 4 the keyword `NeuBcSand`, formerly `EqmBc`).
- **Cap on bed change per step**: MDU keyword `[sediment] DzbDtMax`, "Maximum bed level change (m) per time
  step for the case MorCFL=1 (default=0.1 m)" (`dflowfm_data/unstruc_model.f90` line 3632; default set in
  `dflowfm_data/m_sediment.f90` line 168). Used by `fm_mor_maxtimestep` (F3).

### F5. License headers, file by file (SRC at `77a8f23`)

- D-Flow FM kernel (`src/engines_gpl/dflowfm/...`, for example `compute_sediment/fm_erosed.f90`, header):
  "Delft3D is free software: you can redistribute it and/or modify it under the terms of the GNU Affero General
  Public License as published by the Free Software Foundation version 3." That is AGPL, version 3, with no "or
  any later version".
- 1-D library (`src/utils_gpl/flow1d/...`): the same AGPL version 3 header (two files sampled).
- Delft3D 4 FLOW kernel (`src/engines_gpl/flow2d3d/.../compute_sediment/bott3d.f90`) and the shared morphology
  library (`src/utils_gpl/morphology/.../eqtran.f90`): "under the terms of the GNU General Public License as
  published by the Free Software Foundation version 3." GPL version 3, again with no "or any later version".
- Every header adds: "All indications and logos of, and references to, "Delft3D" and "Deltares" are registered
  trademarks of Stichting Deltares, and remain the property of Stichting Deltares. All rights reserved."
- `src/utils_gpl/flow1d_implicit/` (the SOBEK-RE code, F6): the files sampled (`flnorm.f90`, the `morpho`
  routines) carry the 1990s "Rijkswaterstaat/RIZA and DELFT HYDRAULICS ... S O B E K" header and no license text
  of their own; a search of that directory for "license" or "GPL" found it only in the three newer wrapper files
  (`SOFLOW_wrap.f90`, `f1dimp_data.f90`, `m_f1dimp.f90`). They sit under `utils_gpl` in a repository whose
  top-level `LICENSE` covers Deltares code by AGPL, GPL or LGPL; which of the three applies to these files is
  not stated in the files. UNVERIFIED which; ask Deltares before copying from them.
- **What this means for FluvTree (GPL-3.0-or-later).** My reading, not legal advice: GPL-3.0-only source can be
  adapted into a GPL-3.0-or-later program, and the combined work is then distributable under GPL version 3 only
  (the "or later" is lost for the whole). AGPL-3.0 source cannot be relicensed as GPL; GPL version 3, Sect. 13,
  permits combining the two in one work, with the AGPL part staying under the AGPL (its network-use clause then
  applies to the combined work). Calling the Deltares executable or shared library as a separate program, from
  Python, for an independent check, copies no source and raises none of this.

### F6. SOBEK-RE lives on, in source, inside this repository (`src/utils_gpl/flow1d_implicit/`)

- Directories: `flow1d_implicit` (238 files, the flow module), `morpho` (74 files: sediment transport `SE*` and
  morphology `MO*`), `grased` (76, graded sediment), `salt`, `kalman`, `watqual`, `rob`, `sobeksim` (85),
  `sobekre_dll` (4, including `SobekREOpenMI.f90`), `include`. 614 `.f90` files in all. Headers read
  "Rijkswaterstaat/RIZA and DELFT HYDRAULICS, One Dimensional Modelling System, S O B E K", with CVS logs from
  1993 to 1999, and cite the functional designs "S-FO-001.5KV" (flow) and "S-FO-002.2KV" / "S-FO-002.3KV"
  (sediment transport and morphology). I did not find those design documents online (not searched for beyond
  the Deltares manual site).
- D-Flow FM can use it as its 1-D flow solver: `flow_solver == FLOW_SOLVER_SRE` (F3), wrapper
  `flow1d_implicit/src/SOFLOW_wrap.f90`, data `m_f1dimp.f90`. In that mode D-Flow FM's own morphology
  (`fm_erosed`, `fm_bott3d`) is used with the SRE flow (`setucxqucyq_mor.f90` lines 303 to 312:
  `ucxq_mor = qpack(.,3)/waoft(.,3)`, `hs_mor = hpack(.,3) - bedlevel`), not the old `MO*` routines. UNVERIFIED
  whether the old `morpho` routines are compiled into anything current.
- **SOBEK-RE's cross-section and morphology treatment, from the `morpho/src` headers and code:**
  - Transport is computed "in every gridpoint of the main section" (`SENORB.f90`, module description), followed
    by a celerity "calculated by numerical differentiation of the transport".
  - A **sediment transporting width** `ws(ngrid)` is user input per grid point. `MOMLEV.f90` (lines 119 to 142):
    `wsact = ws(igp)`, then the highest tabulated level `k` whose flow width `wft(igp,i) <= wsact` is the
    "highest bed level in cross section which is morphodynamic active." (Module description: "First the actual
    transport width is calculated by comparing the actual flow width with the user defined transport width. If
    the flow width is smaller then the transport width the actual transport width will be adapted." The code at
    this commit sets `wsact = ws(igp)` only.)
  - **Two user options for which part of the section moves** (`MOADCS.f90`, module description): "erosion/
    sedimentation spread equally over transport width" (`MOEQTW`, `MOEQDZ`) and "erosion/sedimentation
    proportional to local depth" (`MOPRLD`, `MOPRDZ`). Both adapt "the levels in the cross section below the
    found highest bed level" `k`. Equal: `deltaz = deltaa / wft(igp,k)` if `k` is the top level, else
    `deltaz = 2 deltaa / (wft(igp,k) + wft(igp,k+1))` (`MOEQDZ.f90` lines 94 to 98). Proportional: weights
    `alpha_i = (hws - hlev(i)) / (hws - hlev(1))`, `deltaz = 2 deltaa / (wft(1) + sum1 - sum2)`
    (`MOPRDZ.f90` lines 127 to 152), so the deepest point moves by `deltaz` and shallower levels by less.
    Widths of the table are not changed in either; levels above `k` (the floodplain) do not move.
  - "Sedredge" branches: a section of two parallel channels (left, right), each with its own bed level and its
    own continuity equation (`MORPH.f90`), and a distribution of sediment between them (`SEDISE`).
  - **Boundary conditions** (`MOIBOU.f90`, `SEBOUN.f90`): at inflow, `S = f(t)`, `S = f(Q)`, or bed level
    `z = f(t)`; at outflow the computed transport.
  - **Nodes** (`SENODE.f90`, `SEDSPR.f90`, `SEDSLI.f90`, `SEDSRA.f90`): one outflowing branch takes all the
    inflowing transport; two outflowing branches use one of three distribution functions (proportional to
    discharge, the default; linear in the discharge ratio with user coefficients alpha and beta; a user table of
    `S1/S2` against `Q1/Q2`); more than two: proportional.
  - **Non-erodible layer**: `SENLAY.f90`, "Transport and celerity are reduced by one of the two possible
    reduction functions."
  - **Morphological time step**: `MOCOUR.f90`, "Determine maximum courant number followed by a calculation of
    the maximum morphodynamic time step possible", from the bed celerity; the step is subdivided if exceeded.
  - **Bed update scheme**: time integrals of transport at half points `i+1/2` (`MOITIP.f90`, "according to the
    formulas described in the Functional Design Sediment transport and Morphology (document S-FO-002.3KV
    Appendix B)"), then the change of area per grid point (`MODAIP` and siblings).

### F7. SOBEK-RE numerics that bear on problem 1 (source, `src/utils_gpl/flow1d_implicit/`)

- **Flow scheme: Preissmann box, water level and discharge at the same grid points, implicit with `theta` in
  time and `psi` in space** (`flow1d_implicit/src/flnorm.f90`; "The coefficients A2-E2 from the momentum
  equation follow from formulae (7-7) until (7-13) of S-FO-001.5KV").
- **Friction term of a reach is the `psi`-weighted mean of the friction slopes of its two sections**
  (`flnorm.f90` lines 623 to 629, "4. Bottom friction term in momentum equation [Doc. S-FO-001.5KV / Eq. 7-10]"):
  ```
  e11 = ompsi * g * dx * abs(qi  ) / (chz(i  ) * chz(i  ) * r(i  ) * af(i  ))
  e12 =   psi * g * dx * abs(qip1) / (chz(i+1) * chz(i+1) * r(i+1) * af(i+1))
  ```
  with `ompsi = 1 - psi` (line 281). With `psi = 0.5` this is the rule that gave FluvTree its odd-even mode
  (mean of the two sections' friction slopes); `psi > 0.5` weights the downstream section. The other terms
  (storage, acceleration, wind) carry the same `psi` weights. I did not find, in the source, a statement of how
  SOBEK-RE suppresses a cell-to-cell alternation in the flow solve other than through `psi` and `theta`.
  UNVERIFIED: the default value of `psi` (set from input, `SOFLOW_wrap.f90` line 166).
- **Sediment flux at half points: upwind plus a limited second-order correction** (`morpho/src/MOITIP.f90`,
  lines 169 to 226). Transport and celerity are split into positive- and negative-going parts
  (`spos`, `sneg`, `cpos`, `cneg`); with `sipos = 0.5 * alphac * (c_i + c_i+1) * dt / dx` (a Courant number
  times the "stability factor for bottom scheme (>1)" `alphac`), the half-point value is the upwind transport
  `spos2` plus half of an upwind difference, limited by the ratio `rpos` of upwind to downwind differences and
  the "limiter constant" `alphad`:
  `ipos = spos2` if `rpos <= 0`; `ipos = spos2 + alphad*flwpos/2` if `rpos >= alphad`;
  `ipos = spos2 + fuppos/2` otherwise. That is a Lax-Wendroff-type flux with a flux limiter: first-order upwind
  at extrema (which is where an odd-even mode has all of its points), second-order where the profile is smooth.
- **Froude number**: `flnorm.f90` lines 396 to 464 compute `froude = |u_mean / c_mean|` and
  `froud1 = |u_i / c_i|` per reach and raise the flag `lfrou` when `froud1 >= 1` or `froude >= 0.8`; the
  flag is described as "Flag if Froude numbers during simulation are high" (line 86) and is written to a
  "file froude". In the lines read, it does not change the scheme. SOBEK-RE is a subcritical-flow code with a
  warning. UNVERIFIED beyond these lines.

### F8. SOBEK 3 / D-Flow 1D (F1D-TRM, F1D-UM) and SOBEK 2 (SOBEK2-UM)

F1D-TRM printed page = pdf page minus 12.

- **Staggered grid** (F1D-TRM Sect. 1.1.17, printed p. 61): "The SOBEK-Flow-model uses a staggered grid. [...]
  Water levels are computed at the zeta-calculation points, while velocities are computed half way between the
  zeta-calculation points, on the so called u-calculation points. [...] The momentum equation is solved between
  zeta-calculation points, while the continuity equation is solved between the u-calculation points." This is
  the change from SOBEK-RE's collocated Preissmann box (F7) to the staggered "Delft-scheme".
- **Depth and area at the velocity point: upwind** (F1D-TRM Sect. 2.3, printed p. 133, Eq. 2.12): "In D-Flow 1D,
  the flow area and the wet perimeter are specified by the user at the water level points. To determine the flow
  area in a velocity point an upwind approach is used to determine the total waterdepth h at the velocity
  point": `h_{m+1/2} = zeta_m - z_b,m` if `u_{m+1/2} > 0`; `zeta_{m+1} - z_b,m+1` if `u < 0`;
  `max(zeta_m, zeta_m+1) - max(z_b,m, z_b,m+1)` if `u = 0`.
- **Conveyance** (F1D-TRM Sect. 1.1.20, printed p. 65 to 66): "Conveyance is computed for each u-calculation
  point". For a river profile, "the lumped conveyance of its main section, floodplain 1 and floodplain 2 are
  computed separately, and thereafter added to obtain the total lumped conveyance". Cross-sections between
  definitions are interpolated along the branch (Sect. 1.1.19, printed p. 64), including "the width of the main
  section, the width of floodplain 1 and the width of flood plain 2."
- **Boussinesq coefficient from the divided section** (F1D-TRM Sect. 1.1.14, printed p. 16 to 17, Eqs. 1.36 to
  1.41): "it is assumed that the water level and water level slope are the same for main and floodplains";
  `alpha_B = (C_0^2 A_f0 R_0 + C_1^2 A_f1 R_1 + C_2^2 A_f2 R_2) / (C^2 R A_F)`.
- **Robustness claim** (F1D-TRM Sect. 1.1.15, printed p. 18): "The D-Flow 1D module uses the Delft-scheme to
  solve the water flow equations. This scheme is developed with robustness as the most important design aspect.
  It can deal with phenomena such as drying/flooding, super-critical flow and it guarantees a solution for every
  time step. [...] The time step can be chosen arbitrarily. It is reduced internally when this is necessary to
  guarantee stability by means of a time step estimation procedure." Time integration is a theta-scheme
  (Sect. 2.4, printed p. 133 to 134). Drying (printed p. 10): the time step "is temporarily reduced when the
  outflowing water volume is larger than half the available volume".
- **Morphology in SOBEK 3** (F1D-UM Ch. 6, printed p. 102 to 103): "At the moment SOBEK 3 has only limited
  support for morphology: which means that most pre- and post-processing must be done outside SOBEK 3." It
  reads the Delft3D `.sed`, `.mor`, `.bcm`, `.tra` files and a nodal relation file `.nrd` ("the function
  governing the sediment distribution on nodal points with two or more outflowing branches"). "Restrictions:
  SOBEK 3 does not yet support fixed layer modelling; SOBEK 3 does not yet support multiple sediment fractions".
  Its Appendix D repeats the Delft3D morphology text (MorFac, the upwind bedload at velocity points). SOBEK 3 is
  closed source; its 1-D morphology went on into D-Flow FM 1D (F3), which is open.
- **SOBEK 2** (SOBEK2-UM): the manual's SOBEK-River pages describe flow, and "sediment transport capacity"
  (Sect. 6.2.3) as an output; I found no description of bed updating in it. The SOBEK-RE manuals (the 1990s
  technical reference with morphology) were not found on `content.oss.deltares.nl`; the SOBEK-RE source itself
  is in the repository (F6, F7). UNVERIFIED: whether Deltares still distributes the SOBEK-RE documentation.

### F9. Delft3D 4 (Delft3D-FLOW) specifics (D3D4-UM; source `src/engines_gpl/flow2d3d`)

D3D4-UM printed page = pdf page minus 23.

- **Staggered grid** (D3D4-UM Sect. 10.1, printed p. 262): "This particular arrangement of the variables is
  called the Arakawa C-grid. The water level points (pressure points) are defined in the centre of a
  (continuity) cell. The velocity components are perpendicular to the grid cell faces where they are situated.
  Staggered grids have several advantages such as: Boundary conditions can be implemented in a rather simple
  way. It is possible to use a smaller number of discrete state variables in comparison with discretizations on
  non-staggered grids, to obtain the same accuracy. Staggered grids for shallow water solvers prevent spatial
  oscillations in the water levels; see e.g. Stelling (1984)."
- **Depth at a velocity point** (D3D4-UM Sect. 10.8, printed p. 285 to 287): options for the bed at the face
  (`DPUOPT` = MEAN, MIN, UPW, MOR) and an upwind water level; "Upwinding the water level in the determination
  of the total water depth (flow through height) enhances the discharge because the upwind water level is
  generally higher than the average water level". A river overtopping its bank is their example (Fig. 10.15):
  "If we take the average water level to determine the total water depth at the crest, the velocity point
  remains dry. The water level will rise too much in the main channel of the river [...] When the river run off
  increases, suddenly the flood plains are filled with water, generating a shock wave."
- **Supercritical and rapidly varied flow** (D3D4-UM Sect. 10.4.4 and 10.8, printed p. 273, 283, 287): the
  "Flooding scheme" for advection (Stelling and Duinmeijer, 2003): "In flow expansions a numerical approximation
  is applied that is consistent with conservation of momentum and in flow contractions a numerical approximation
  is applied that is consistent with the Bernoulli equation." With it "the algorithm is also effective and
  accurate for rapidly varying flows with large water level gradients because of the presence of hydraulic
  jumps or the occurrence of bores as a result of dam breaks."
- **Time integration**: ADI (Sect. 10.4.1); the bed is updated every half or full flow step by `bott3d.f90`
  with `dtmor = dt*morfac` (line 356); the ThetSD code is at `bott3d.f90` lines 941 to 952
  (`thet = (h1 - sedthr)/(hmaxth - sedthr)*thetsd(nm)`, capped at `thetsd`). Upwinding in `upwbed.f90`, bed-slope
  and availability corrections in `adjust_bedload.f90`: the same library and the same method as D-Flow FM (F2).
- Delft3D 4 has no 1-D network and no compound cross-section: a single-thread reach is a grid one cell (or a
  few cells) wide, and a channel with floodplain is resolved by cells, not by a section table.

### F10. Status of 1-D morphology in the released D-Flow FM, and run speed

- The released 1D2D suite does not offer it: FM-UM-1D2D Sect. 2.3.2 (printed p. 6): "The following
  functionalities aren't available in D-Flow FM 1D2D: Coupling to D-Morphology (out of scope)" and "transport
  processes (salinity, temperature, sediments, tracers) cannot be simulated in 1D." Yet the source holds a
  complete 1-D morphology path (F3, F4), and DMOR-UM Sect. 8.11 documents nodal point relations as "only
  applicable to one-dimensional models in D-Flow FM and is not yet supported by the user interface." So 1-D
  morphology in D-Flow FM is present in the open source (its routines carry issue tags such as "See:
  UNST-7367" in comments), without being a supported feature of the released suite. The `Pure1D` switch is
  marked "temporary" in the source.
- **What makes their morphodynamic runs fast** (DMOR-UM Sect. 8.7, printed p. 98 to 99): the morphological
  factor. For rivers: "the morphological factor should be interpreted as a speed-up factor for morphological
  development without changing the order of events. [...] in case of time-varying boundary conditions (e.g.
  river hydrograph) the time-scale of these forcings should be sped up: a 20 day flood peak will be compressed
  in 2 days. However, one should take care [...] a quasi-steady flood period should not become a short, dynamic
  flash flood." A time-varying MorFac (App. A.8) lets quiet periods be sped up more. Other elements: the flow
  solve is semi-implicit in the water level (theta-scheme, FM-TRM Sect. 6.3, printed p. 69), so the time step
  is limited by the advective Courant number (`CFLMax`, default 0.7, FM-TRM Sect. 6.3.3.1, printed p. 76:
  `u dt/dx`), not by the gravity-wave speed; the bed step is explicit and cheap (no Newton iteration, no coupled
  solve); MPI domain decomposition (FM-TRM Ch. 8). They do not use a quasi-steady backwater solve: the flow is
  always the unsteady shallow-water solver, run to a slowly varying state. For a 100-km reach on 1-km cells with
  u about 1 m/s the Courant limit gives steps of about 700 s (my arithmetic: 0.7 x 1000 m / 1 m/s), so a
  thousand years at MorFac 1 is about 4.5e7 flow steps; hence the reliance on MorFac.

### F11. Running from Python

- **BMI in the engine**: D-Flow FM is built as a shared library with C-bound entry points
  (`src/engines_gpl/dflowfm/packages/dflowfm_lib/src/unstruc_bmi.F90`): `initialize`, `update_until`,
  `get_start_time`, `get_end_time`, `get_time_step`, `get_current_time`, `get_var`, `set_var`, `set_var_slice`,
  `get_var_shape`, and finer steps `dfm_init_computational_timestep`, `dfm_run_computational_timestep`,
  `dfm_finalize_computational_timestep`. `include/bmi_get_var.inc` exposes, among 171 `case` entries, `s1`
  (water level), `hs` (depth), `u1`, `q1`; `include/bmi_set_var.inc` accepts `s1`, `hs`, `u1`, `q1`, `bl` (bed
  level) and `zk`. DIMR ("Deltares Integrated Model Runner. Its task is to execute models and exchange data
  between them using the BMI interface", `src/engines_gpl/dimr/docs/source/DIMRAndBMIDesign.md`) drives
  components that are each "available as a dynamic library (.dll or .so) with a BMI interface". Delft3D-FLOW is
  named there as a component too.
- **Python wrapper**: `bmi-python` (`https://github.com/openearth/bmi-python`), "a ctypes wrapper for BMI
  models"; `pip install bmi-python`; README lists Subgrid, Swan, XBeach and DFlow-FM; license GPL-3.0 (as
  reported by the fetch of the repository page; last-commit date not shown there, UNVERIFIED whether
  maintained). A third-party model that does exactly this today: DyCoVe
  (`https://ecomomo-lab.github.io/dycove-model/_modules/dycove/sim/engines/DFM_hydro.html`):
  `from bmi.wrapper import BMIWrapper`; `BMIWrapper(engine=".../lib/libdflowfm.so", configfile=<mdu>)`;
  `dimr.initialize()`, `dimr.update(seconds)`, `dimr.finalize()`; `get_var('bl')`, `get_var('hs')`.
- **Input files from Python**: `hydrolib-core` (`https://github.com/Deltares/HYDROLIB-core`), "the core library
  of Python wrappers around the D-HYDRO model files (input and output)", MIT license, on PyPI. It writes files;
  it does not run the model. UNVERIFIED whether it covers the `.mor` and `.sed` files (the repository page does
  not list formats; they are plain ini-style text and can be written by hand).
- **Getting an executable**: no pip or conda package. `doc/compiling_Linux.md`: "The preferred build procedure
  for Linux uses containers"; Docker, a `buildtools` image with "the Intel oneAPI compilers, CMake, Python and
  Conan", third-party dependencies through Conan 2 ("external developers build them locally from the recipes").
  Pre-compiled kernels come with the Deltares service packages (`README.md`). A web search turned up a Deltares
  registry path (`containers.deltares.nl/delft3d/delft3dfm:...`, in a user's issue on `Deltares/dfm_tools`) and
  a community image on Docker Hub (`inductiva/kutu:delft3dfm_v2024.03_dev`); I verified neither, nor their
  terms. Not attempted here: I did not build or run anything.
