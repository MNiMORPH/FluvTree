STATUS: COMPLETE

# MIKE (DHI) and ANUGA Hydro: survey against the ten problems of BRIEF.md

2026-11-28. Written for the survey of existing codes (`BRIEF.md`). Every claim carries its source; a claim that
could not be verified is marked UNVERIFIED.

## What this survey found

Neither package is a dependency for FluvTree, and each holds something usable. MIKE 11 (closed source) documents
a complete answer to problem 1 that FluvTree can adopt as a design without its code: a friction slope between two
sections that is a centered mean at low Froude number and shifts its weight upstream as the Froude number rises,
with four alternative means as a global switch; and its own statement that its sediment scheme produces
2-cell oscillations, cured by forward centering in space. ANUGA (Apache-2.0, pip-installable, Python API) ran in a
throwaway environment here and can serve as an independent 2-D check of the channel-and-floodplain flow partition,
with one caveat measured below: in a straight compound section its channel carries 4.89 % less discharge than
Manning applied column by column at four cells across the channel, and 3.04 % less at eight (hypothesis:
numerical mixing across the bank). ANUGA's native bedload module met FluvTree's grid-scale mode
and cured it with a dissipation term sized by the bed-wave speed. Neither code has a law for channel width in
1-D; MIKE 21C has a bank erosion law (retreat only) in 2-D.

Citations: REF = MIKE 11 Reference Manual (MIKE 2023), UG = MIKE 11 User Guide (MIKE 2023), 21C = MIKE 21C
Scientific Documentation (MIKE 2023), HR = MIKE HYDRO River User Guide (MIKE 2023); section and printed page.
ANUGA: file and line in `anuga-community/anuga_core` at commit 44ed9a1 (2026-11-13). The exact quotations and
equations behind every row are in the findings logs at the end of this file. Quotations keep their sources'
spelling. Equations are transcribed into plain text from the manuals' typeset forms; those whose layout was lost
in text extraction were read from page images, as noted in the logs.

## A. MIKE 11 / MIKE HYDRO River and MIKE 21C (DHI)

| Item | MIKE 11 / MIKE HYDRO River | MIKE 21C |
|---|---|---|
| Maintainer | DHI A/S, Denmark | DHI A/S |
| URL | https://www.mikepoweredbydhi.com (manuals: https://manuals.mikepoweredbydhi.help/2023/Water_Resources/) | same |
| Language | not stated in the manuals read; engine is closed (MIKE 1D is a .NET engine, per the mikeio1d README's .NET requirement) | not stated |
| Open source | no | no |
| License | proprietary, DHI Software Licence Agreement (REF p. 2) | same |
| Compatible with GPL-3.0-or-later | no: cannot be linked, included, or redistributed | no |
| Alive | MIKE 11 "classic": last release planned for MIKE 2023.1, succeeded by MIKE+ Rivers and MIKE HYDRO River on the MIKE 1D engine (UNVERIFIED: from a search summary of DHI's product page). The sediment module continues in MIKE HYDRO River (HR section 11, p. 243). | documentation dated 2022; current status not checked |
| Install | Windows installer, license key or internet license | same |
| Python interface | none to the solver. `mikeio` (BSD-3-Clause) reads and writes dfs and mesh files; `mikeio1d` (MIT) reads res1d, res11, and xns11 cross sections; `mikepluspy` (Apache-2.0) edits MIKE+ databases and launches runs but "requires a valid MIKE+ license" and its README lists CS, EPANET, and SWMM runs, not river runs. | `mikeio` reads its dfs2 results |
| What it solves | 1-D Saint-Venant equations (dynamic, diffusive, or kinematic wave) on branched and looped networks, implicit finite differences; or a quasi-steady backwater; non-cohesive transport with 10 transport laws, graded sediment (active and passive layer), bed-level update, alluvial resistance | 2-D depth-averaged flow on a curvilinear grid with helical (secondary) flow, bed and suspended load, bed update, bank erosion with grid update |

### How MIKE handles the ten problems

**1. Where the friction slope lives; staggering; odd-even modes.**

- *The grid is staggered.* "A computational grid of alternating Q (discharge) and h (water level) points is used
  ... Q-points are placed midway between neighbouring h-points and at structures, while h-points are located at
  cross-sections" (REF 1.31, p. 160). The scheme is the "6-point Abbott-scheme" of Abbott and Ionescu (1967) (REF
  A.9, p. 429).
- *Why, as far as the manual says.* Continuity is centered at h-points: "As only Q has a derivative with respect
  to x, the equation can easily be centred at an h-point" (REF A.9.1, p. 430). "The momentum equation is centred
  at Q-points" (REF A.9.2, p. 432), where dh/dx is the difference of the two neighboring h-points and the
  friction term gQ|Q|/(C^2 A R) is evaluated with that point's own Q. That is the whole of the manual's
  reasoning; it does not discuss odd-even decoupling by name. What follows from it (my reading): the surface
  slope is always a compact two-point difference across exactly one Q-point, and the friction it balances sits
  at that same point, so a 2-cell alternation of h is seen at full strength by every momentum equation. Nothing
  is averaged across two cells.
- *The steady energy-equation option is the nearest thing to FluvTree's step backwater* (REF 1.34, p. 162 to
  166). Between sections 1 (downstream) and 2 (upstream; Figure 1.66) the default friction slope is

  I_fric = Q|Q| / (M^2 A) * 1 / (phi A2 R2^(4/3) + (1 - phi) A1 R1^(4/3)) for A1 R1^(4/3) < A2 R2^(4/3),

  I_fric = Q|Q| / (M^2 A) * (phi / (A2 R2^(4/3)) + (1 - phi) / (A1 R1^(4/3))) for A1 R1^(4/3) >= A2 R2^(4/3)
  (eq. 1.239),

  with phi = 9/10 - (4/10) beta_sup (eq. 1.240), beta_sup = 1 - Fr^2 for Fr <= 1 and 0 above (eq. 1.236),
  A = (1/10 + (4/10) beta_sup) A1 + (9/10 - (4/10) beta_sup) A2 (eq. 1.241), and M = (M1 + M2)/2. At low Froude
  number phi = 1/2, a centered mean; as Fr approaches 1, phi approaches 0.9 on the upstream section. The
  manual: "The factor f increases stability for high Froude numbers through a upstream centering of the friction
  term as the Froude number increases. If desired the suppression term beta_sup can be fixed at one thus no
  suppression is applied and the friction term is thus centered at the midpoint between sections 1 and 2."
  So MIKE holds both of FluvTree's earlier rules (the mean of two sections; the upstream section alone) as the
  two ends of one Froude-weighted blend.
- *Four alternatives, one global switch* (REF p. 165 to 166): average conveyance I = (Q1 + Q2)^2/(K1 + K2)^2
  (1.243); average friction I = (1/2)(Q1^2/K1^2 + Q2^2/K2^2) (1.244); geometric mean (1.245); harmonic mean
  (1.246). These are the four that HEC-RAS offers (from memory of the HEC-RAS Hydraulic Reference Manual; not
  opened here).
- *Damping of short waves.* In the unsteady scheme, a forward centering in time of dh/dx (DELTA, 0.5 to 1) "has
  a dissipative influence" and "is automatically introduced in MIKE 11 when the flow becomes supercritical" (REF
  A.4, p. 405). The "high order" option uses "a high order and upstream centred description of the friction
  terms" (REF 1.19.1, p. 118). In the diffusive wave, "For stability reasons the dh/dx term is dampened" (REF
  1.19.2, p. 119).
- *MIKE reports FluvTree's mode in its own sediment scheme.* The bed (Exner) equation is solved by a Preissmann
  box scheme with transport and bed change both at h-points (REF 3.5, p. 215, eq. 3.7). "At small Courant
  numbers it may generate short wave oscillations (wave length 2 dx). The oscillations can be damped by space
  forward centring the scheme (i.e. by using a large value of psi). This, however, will give rise to numerical
  dispersion at high Courant numbers. At a later stage an option for automatic selection of the optimum value
  of psi will be incorporated" (REF 3.5.4, p. 222). psi is the "space centring coefficient (0,5 <= psi <= 1)".
  So their cure is a user-set upwind weight on the storage term, and they say the automatic choice was not
  built.

**2. Flow depth and capacity between unlike sections.** MIKE 11 has no face section: transport is computed at
h-points (cross-sections), from the channel part of the section alone, u = Q_c/A_c, D = R_c, W_t = A_c/R_c (REF
eqs. 3.2 to 3.4, p. 213). The channel's share of the discharge comes from a divided-channel split: "Assuming
that the friction slope is constant across the free water surface width", Q_c = Q_t M_c R_c^(2/3) A_c /
(M_t R_t^(2/3) A_t) (eq. 3.5, p. 214), with R_t = [(sqrt(R_c) A_c + sqrt(R_f) A_f)/A_t]^2 (3.6a) and
M_t = (M_c sqrt(R_c) A_c + M_f sqrt(R_f) A_f)/(sqrt(R_t) A_t) (3.6b), read from the page image. For a sheet flow
beside a channel the manual's advice is to stop using one section: "the cross-sectionally averaged velocity will
not be representative of the actual velocity in the flood plain. For this situation, the river and flood plain
may be schematised separately using two or more parallel model branches connected by broad crested weirs" (REF
1.18, p. 115).

**Compound-section conveyance** (asked for in the assignment). Three choices of the radius R in the friction
term (REF 1.3.4 to 1.3.7, p. 21 to 25):

| Option | Definition | Manual's comment |
|---|---|---|
| Resistance radius R* | sqrt(R*) = (1/A) Integral_0^B y^(3/2) db (eq. 1.4); with relative resistance rr, sqrt(R*) = (1/A_e) Integral (y^(3/2)/rr) db, A_e = Sum A_i/rr_i | "ensures that the Manning number is almost independent of the water depth in the case of composite cross sections"; "allows a smooth transition in the conveyance of the channel as the over bank region becomes flooded"; "can over-estimate the conveyance for very deep and narrow cross-sections" |
| Hydraulic radius, effective area | parallel channels wherever rr is constant; K = Sum K_i; R_h = [Sum (A_i^(5/3)/(rr_i P_i^(2/3)))/A]^(3/2) with A = A_e (eq. 1.9); "a zero shear interface has been adopted" | without a change of rr at the bank, R_h = A/P "causes a sharp, incorrect decrease in the conveyance" at bankfull |
| Hydraulic radius, total area | same, with A the total area | same |
| Bank markers 4 and 5 | three parallel channels: K_compound = K_left fp + K_channel + K_right fp, K_i = A_i R_i^(2/3), R = (K_compound/A_total)^(3/2) (eqs. 1.12 to 1.14) | |

The resistance radius is a depth-integrated conveyance (each vertical carries y^(3/2), Chezy), that is, the
divided-channel method taken to the limit of infinitely many subdivisions. For FluvTree's rectangular channel on
a flat floodplain it reduces to the two-part sum without wall friction.

**3. Sediment partition between channel and floodplain; overbank deposition.** None. "If a divide level has
been specified only the river channel is updated, which implies that sediment transport only takes place in the
river channel" (REF 3.5, p. 213). MIKE HYDRO River states the purpose: the "Proportional to depth" update is
"Primarily for use in cross sections with floodplain to exclude the floodplain from sediment transport
calculation" (HR 11.3, p. 249). Overbank deposition exists only as a choice of how a section's net area change
is spread (below), not as an exchange between two stores.

**How the bed change is spread over a section** (asked for in the assignment; headings quoted exactly from REF
3.5.1, p. 217 to 219). The scheme finds an area change dA = W dz and then alters the processed section table:

- "Model 1 Deposition in horizontal layers. Erosion as model 5"
- "Model 2 Deposition and erosion uniformly distributed below the water surface. No deposition and erosion
  above"
- "Model 3 Deposition and erosion proportional with depth below water surface. No deposition and erosion above"
- "Model 4 Deposition and erosion uniformly distributed over the whole cross-section (i.e. below the bank level)"
- "Model 5 Deposition and erosion proportional with depth below bank level (top level)"

The User Guide lists the same five as "Method no 1" to "Method no 5" and adds: "The default method is an
assumption that the whole cross section is moved undistorted up in the case of deposition and down in the case of
erosion" (UG 9.2.3, p. 415 to 416); the choice is a line in `MIKE11.ini`, `BOTTOM_LEVEL_UPDATE_METHODS`. MIKE
HYDRO River reduces them to three: "Horizontal distribution", "Uniform distribution", "Proportional to depth"
(HR 11.3, p. 248 to 249). In all five: "Widths: unchanged".

**4. A channel that fills; minimum depth.** No treatment of a filled channel. For a dry section, "A narrow slot
below the cross-sections is introduced so that the calculations can continue ... If the water level reaches the
bottom of the slot, a small amount of water is automatically added" (REF 1.24, p. 126), and transport is ramped
to zero between depths of 2 delh and delh (REF 3.5.3, p. 222, eq. 3.31). A floor exists: "Non scouring bed
level ... no further bed erosion will take place" (UG 9.7, p. 422).

**5. Evolving width.** None in MIKE 11 ("Widths: unchanged"). MIKE 21C: bank erosion rate
E_b = - alpha dz/dt + beta S/h + gamma (21C eq. 4.10, p. 69; the same as eq. 6.1, p. 95), with z the local bed
level, S the near-bank sediment transport, and h the local depth. "The first term is based on the assumption
that the shape of the transverse bed profile is preserved. Therefore, from geometrical considerations the bank
erosion rate is proportional to the bed erosion. The alpha-coefficient corresponds to the transverse bed slope at
the bank. Transverse bed slopes in natural rivers are typically of the order of 5-20 along eroding banks." "The
second term is derived by considering that the eroded material E_b, is moved downstream by the flow determined
sediment transport rate S, or at least a fraction beta of it. This means that the beta-coefficient should be
chosen in the range from 0 to 1." The eroded volume, E_b (h + h_b)/dn with h_b the bank height above water (eq.
4.11), enters the bed's sediment balance, unless the banks are cohesive, in which case "one should not include
erosion products" (21C 6.2.2, p. 98); a "Bank_Fraction" covers mixed banks. The grid is regenerated when the bank
has moved by a critical width. There is no bank accretion law: banks only retreat (sections 4.2 and 6.1 to 6.2
read in full; the rest searched by keyword). The beta term is a 1-D-usable form: bank retreat rate proportional
to near-bank transport per unit depth. FluvTree's bank erosion law could be compared with it.

**6. Sediment boundary conditions.** Three types at an open boundary (UG 4.1.3): "Bottom Level" (bed level, or
its change, as a time series); "Sediment Transport" (imposed load, also as a point source); and "Sediment Supply
... when neither the bottom level nor the sediment transport is known. Instead the inflow of sediment is
computed by the sediment transport engine and set equal to the sediment transport capacity." The reference
manual warns that an imposed load far from capacity destabilizes the box scheme, and then "the difference between
the transport specified at the boundary and the calculated transport at the in-flow point ... is assumed to
erode/deposit at the inflow point, (one point continuity)" (REF 3.5.2, p. 220 to 221, eq. 3.29). That is a
one-cell balance at the head, the same device as FluvTree's head cell. Flow: discharge at inflow, water level or
Q-h at outflow (REF 1.26, p. 129).

**7. Confluences.** Flow: "water level compatibility applies in the nodes" (REF A.5.1, p. 407), with nodal
continuity; "the energy compatibility is not available" (UG 6.6.2, p. 325). No energy or momentum junction.
Sediment: the loads entering a node are summed and passed on; at a bifurcation each outgoing branch takes
K Q^n / Sum K Q^n of the total, by default in proportion to discharge (REF eq. 3.30, p. 221; UG eq. 9.1, p. 420).

**8. Coupling, time step.** Split: the flow is solved, then the bed, every step ("calculated in tandem", REF 3.2,
p. 210; UG 9.0.1, p. 408). The bed step is implicit in a linearized way: new-time transport is expanded as
Qt^(n+1) = Qt^n + (dQt/du du/dz + dQt/dD dD/dz) dz^(n+1) (REF eq. 3.8), where "du/dz and dD/dz are, by default,
calculated assuming locally steady flow (back water curve)", and the transport derivatives are numerical. So
the bed solve knows how capacity responds to its own bed change, without a joint Newton solve of flow and bed.
Flow may be fully dynamic or quasi-steady: "The quasi-steady solution is also used for simulation of long term
phenomena such as morphological changes ... there is no upper stability limit to the computational time step"
(REF 1.26, p. 129). The sediment Courant number is Cr = 5 (dt/dx)(q_t/D)/(1 - eps) (eq. 3.32), and "Often the
time step will be limited only by the ability to resolve the boundary conditions" (p. 222). MIKE 21C is split and
explicit in the bed, Courant number below 1 (21C 4.1, p. 65).

**9. Speed.** (1) Quasi-steady backwater marched "from one h-point to the next" against the flow, with each
branch reduced to a linear relation between its end water levels from three backwater runs (REF eq. 1.165), and
a small nodal matrix for the network. (2) In the dynamic solver, a double sweep per branch and a
bandwidth-minimized node matrix (REF A.5). (3) Courant numbers of "10 to 15" in practice (REF 1.33). (4) Section
properties precomputed as tables against level ("processed data"), updated in place by the morphology.

**10. Supercritical and transcritical flow.** "The solution scheme in MIKE 11 will not truly simulate
supercritical flow. The solution scheme is designed for subcritical flow, and compensations are made" (REF 1.36,
p. 171): the convective term is multiplied by beta = 1 - F^2 (zero for F > 1), which keeps one characteristic
running each way so that the staggered grid's one boundary condition per end stays valid. With it, "energy is
not conserved" (p. 173). In the steady energy equation the velocity head is suppressed the same way (eq.
1.236), and an adverse water surface is handled by "project the downstream water level to the upstream location
and add 1 mm" (UG 6.7.2, p. 327). "None of the three wave descriptions includes detailed hydraulic descriptions
of hydraulic jumps" (REF 1.19.4, p. 119). FluvTree is in the same position, and MIKE's suppression factor is a
documented way to pass through a critical section without stopping.

### Recommendation for MIKE: none as code; three ideas to adopt

Closed source and incompatible with the GPL, no Python handle on the solver, and its 1-D model has no floodplain
store and no width change, which are the parts FluvTree is building. As an independent check it would cost a
license and a Windows setup and would check only the parts FluvTree already matches against GRLP. Ideas worth
taking, each from a public manual: (1) the Froude-weighted friction slope of eq. 1.239 to 1.241 as one rule
that is centered where the flow is tranquil and upstream-weighted near critical; (2) a space-centering weight on
the bed's storage term as the documented cure for a 2-cell bed mode, with their warning that it is dispersive at
large Courant numbers; (3) the 21C bank law's beta term as a comparison for FluvTree's bank erosion closure.

## B. ANUGA Hydro

| Item | ANUGA | anugaSed |
|---|---|---|
| Maintainer | ANUGA community; authors in `CITATION.cff`: Stephen Roberts (Australian National University), Gareth Davies (Geoscience Australia), Ole Nielsen | Mariela Perignon |
| URL | https://github.com/anuga-community/anuga_core ; docs https://anuga.readthedocs.io | https://github.com/mperignon/anugaSed ; https://csdms.colorado.edu/wiki/Model:AnugaSed |
| Language | Python, with C and Cython kernels (OpenMP; optional GPU offload) | Python 2 |
| Open source | yes | yes |
| License | Apache-2.0 (`LICENSE.txt`, `pyproject.toml` l. 19) | MIT (`LICENSE`) |
| Compatible with GPL-3.0-or-later | yes, one way: Apache-2.0 code may be used by, and included in, a GPL-3.0-or-later work (the FSF lists Apache-2.0 as compatible with GPLv3; stated from memory, not opened here). FluvTree may import it, or adapt its code with the Apache notices kept. | yes (MIT) |
| Alive | yes: release 4.2.0 (`RELEASE_NOTES.md`), last commit 2026-11-13 | no: last commit 2017-05-26 |
| Install | `conda create -c conda-forge -n anuga_env python=3.12 anuga mpi4py`, or `pip install anuga` (binary wheel; done here in a virtual environment, no compiler needed); `requires-python = ">=3.10, <3.16"` | `install.py` copies two files into an installed ANUGA |
| Python interface | it is a Python library: `anuga.rectangular_cross_domain`, `domain.set_quantity`, `set_boundary`, `Inlet_operator`, `for t in domain.evolve(...)`; state is in numpy arrays (`domain.quantities['stage'].centroid_values`) | operators called from the run script |

### What ANUGA solves and how

The 2-D shallow water equations in conservative form, U = [h, uh, vh], with bed-slope and Manning friction
sources (`docs/source/mathematical_background.rst`). Finite volumes on an unstructured triangular mesh: "the
conserved quantities h, uh, vh are stored at the centroid of each cell", and the update is dU_i/dt + (1/A_i)
Sum_j H_ij l_ij = S_i over the three edges.

| Part | What it does | Where read |
|---|---|---|
| Reconstruction | second-order, piecewise linear in each cell, limited (MinMod type), "allowed to be discontinuous across edges"; a "balanced stage" blend near wet-dry fronts so that vertex depths stay non-negative | `mathematical_background.rst`; `core_extrapolate_edge_pass`, `anuga/shallow_water/gpu/core_kernels.c` l. 196 on |
| Riemann solver | approximate: "the central-upwind scheme of Kurganov, Noelle & Petrova", H = (a+ H(U_i) - a- H(U_j))/(a+ - a-) + (a+ a-)/(a+ - a-) (U_j - U_i), with one-sided wave speeds | `mathematical_background.rst`; `gpu_flux_function_central`, `anuga/shallow_water/gpu/gpu_device_helpers.h` l. 274 on |
| Steep beds, well-balancing | bed elevation is discontinuous across edges ("DE" algorithms); at each edge `z_half = fmax(zl, zr)` and the flux uses `h_left = fmax(hle + zl - z_half, 0.0)`, `h_right = fmax(hre + zr - z_half, 0.0)` (the hydrostatic reconstruction of Audusse and others; my identification from the code); the bed-slope source is an edge pressure term in the same loop, so a lake at rest is exact (validation cases `lake_at_rest_steep_island`, `lake_at_rest_immersed_bump`) | `core_compute_fluxes_central`, core_kernels.c l. 3412 on |
| Wetting and drying | the edge depths above cannot be negative; velocity is regularized as u = uh h/(h^2 + h0); `core_protect` and `core_fix_negative_cells` guard the residue | `mathematical_background.rst` ("Flux Limiting"); core_kernels.c l. 2784, 2965 |
| Friction | Manning, at the centroid from the cell's own state: S = -g eta^2 abs(q)/h^(7/3), semi-implicit (applied as a division, so that friction cannot reverse the momentum); skipped below a minimum depth | `core_manning_friction_flat_semi_implicit`, core_kernels.c l. 3031 |
| Time stepping | explicit, CFL-limited on the cell inradius; `DE0` (default) forward Euler, CFL 0.9, limiter beta 0.5; `DE1` second order in time, beta 1.0; also `DE2`, `DE0_7`, `DE1_7`, `DE_ader2` | `anuga/shallow_water/shallow_water_domain.py` l. 3792 on, l. 4788 on |
| Low Froude number | optional scaling of the momentum dissipation by a local Froude factor, because the unscaled scheme "can lead to excessive damping" | `set_low_froude`, shallow_water_domain.py l. 4871 |
| Channel walls | "riverwall" edges with a weir law (Villemonte) between cells | core_kernels.c, flux loop |

### Sediment and erosion in ANUGA

(1) **Erosion operators** (`anuga/operators/erosion_operators.py`, 2012 on): they lower the bed in a region
where the momentum or bed shear exceeds a threshold, down to a base level (`Erosion_operator`,
`Bed_shear_erosion_operator` with a `shear_factor`, written for dam breaches; `Sanddune_erosion_operator` with an
angle of repose). The source's own notice: "for less physics and no mass conservation. Consider
domain.add_sediment_fraction(...)".

(2) **anugaSed** (Perignon, 2016 to 2017). Two operators. The sediment operator is a suspended-load model after
Simpson and Castelltort (2006) and Davy and Lague (2009): d(Ch)/dt = E - D - div(q_s), q_s = beta C q; bed
dz/dt = (D - E)/(1 - phi); entrainment E = K_e (tau - tau_c) with K_e = 0.2e-6/tau_c^0.5 and tau_b = rho g h S;
deposition D = d* C v_s with d* from a Rouse profile (manual, eqs. 1 to 10). The vegetation operator is the
drag of arrays of cylinders (Nepf 1999; Kean and Smith 2006). Single processor only, one grain size, no bedload,
no banks. Three limits live in the source and one of them is not in the manual: the slope is the BED slope, not
the energy slope its function name promises, and it is capped at half its domain mean
(`self.S[self.S > num.mean(self.S)/2] = num.mean(self.S)/2`, `sed_transport_operator.py` l. 238);
concentration is capped at 0.2 (l. 401, 416, 468); cells shallower than 5 cm are skipped (manual 3.3). It is Python 2 and
unmaintained; ANUGA's sediment physics appendix cites its manual and Perignon's thesis
(`docs/source/appendices/sediment_physics.rst` l. 1103 to 1163), and the native module replaces it.

(3) **Native sediment transport** (ANUGA 4.1.0 and later; `anuga/operators/sediment_operator.py`, kernels in
core_kernels.c, user page `docs/source/setup_anuga_script/sediment.rst`): suspended fractions carried as
tracers with erosion and deposition sources; optional bedload (a power law in excess Shields stress with a
`'wong_parker_eq24'` preset, Engelund and Hansen, Grass); an erodible base level; porosity; a morphological
factor; optional angle-of-repose relaxation. Split from the flow and explicit.

### How ANUGA bears on the ten problems

**1. Where slopes live, and odd-even modes.** In the flow solver no slope is ever formed between two centers.
States sit at centroids; each edge gets two reconstructed states and one flux; the bed slope enters as edge
pressure terms; the friction slope is a cell quantity from the cell's own depth and momentum. What stops a
2-cell mode is the dissipation term of the Riemann flux, (a+ a-)/(a+ - a-) times the JUMP in stage and momentum
across the edge: an alternation from cell to cell is a jump at every edge and is damped at the gravity-wave
speed. The price is known to the developers: with the default `DE0`, "beta < 1 also cannot reconstruct a linear
stage exactly ... which flattens the bed the solver works with (z = w - h) and costs steady slope flow about
12% of its discharge" (shallow_water_domain.py l. 3826 to 3829), and the scheme over-damps at low Froude number
unless `set_low_froude` is used.

The closer lesson is in ANUGA's bedload (`core_apply_bedload`, core_kernels.c l. 1054 to 1420), which has
FluvTree's layout: transport computed at cell centers, flux needed at edges. The developers' account, in the
source (l. 1363 to 1398): "CENTRED edge flux: q_edge = (q_k + q_nb)/2"; "Upwinding was tried first and rejected
twice over" (one form created bed material, the other was discontinuous where flow converges); and "under the
bare centred flux the hump grew a scour hole at its upstream toe and an overshoot at its crest that fed back
into the flow. So the flux is Rusanov: centred plus a dissipation term in (z_nb - z_k) scaled by a bound on the
bed-wave speed, |d(q_b . n)/dz| = (gamma/h) |q_b . n| ... the larger of the two sides." In code:
`qn = 0.5 * (qn_k + qn_nb) - 0.5 * a * (bed_cv[nb] - bed_cv[k])`, with gamma the sensitivity of transport to
depth (5.5 for Engelund and Hansen; m (7/3) tau*/(tau* - tau_c*) for a power law in excess Shields stress under
Manning; l. 1186 to 1193). This is a third cure beside FluvTree's two (the one-sided slope; the energy-line
drop): keep the centered mean and add a diffusion of bed elevation whose coefficient is half the bed-wave speed
times the cell spacing. It is conservative and vanishes on a flat bed. A hypothesis for FluvTree, not tested
here: the remaining alternation of width could be damped by the same device applied to the quantity that
alternates.

**2. Depth and capacity between unlike sections.** In 2-D the question becomes the edge between a deep cell and
a shallow one. ANUGA's answer for water is the hydrostatic reconstruction (both depths measured above the
higher bed, so a sheet beside a channel exchanges only the water that stands above the bank). For bedload it is
the mean of the two cells' transports, each computed from its own cell, plus the dissipation above. There is no
"section at the face".

**3. Channel and floodplain partition.** Not a concept in 2-D: water and suspended sediment cross the bank edge
with the flux, the concentration taken from the upwind side (`mathematical_background.rst`, tracer flux). This
is what makes it a candidate check (below).

**4. Filling channels, minimum depth.** A bed may rise to the water surface; cells then dry. Bedload has a
shallow-film ramp ("none below h_min, full above 2 h_min", core_kernels.c l. 1138), the same form as MIKE's eq.
3.31.

**5. Width.** No law. Angle-of-repose relaxation is the only bank process.

**6. Boundaries.** Bedload: closed (zero flux), "OPEN" (the boundary cell's own q_b.n, "equilibrium supply"),
or a prescribed inflow per boundary tag. The source records why the open form is needed: "Without that an
inflow cell exports and never imports, and digs a hole that travels downstream at the bed-wave speed"
(core_kernels.c l. 1050 to 1052). Flow: Dirichlet, reflective, transmissive, set-stage, and inlet operators.

**7. Confluences.** Resolved by the mesh; no junction rule.

**8, 9. Coupling and speed.** Explicit and split; time step set by the gravity-wave CFL condition, with a morphological factor to stretch the bed's time. The test below took 101 s of wall time
for 3,000 s of flow on 16,000 triangles. ANUGA is far too slow to stand in for a 1-D long-profile model over
thousands of years; it is a check on a reach over hours.

**10. Supercritical and transcritical flow.** Handled by construction (shock-capturing; validation cases
`transcritical_with_shock`, `supercritical_over_bump`, `dam_break_dry`).

### Test run in a throwaway environment (2026-11-28)

`python3 -m venv` in the session scratch directory and `pip install --only-binary=:all: anuga` installed
anuga 4.2.0 from a wheel; nothing was installed outside scratch. The script (appendix) sets a straight reach
2,000 m by 200 m at a slope of 0.001 with Manning n = 0.03 everywhere, a channel 40 m wide and 2 m deeper than
the floodplain, and a floodplain depth of 1 m; inflow 431.767 m3/s by an inlet operator, outflow at the
uniform-flow stage. All of these values are my choices. The reference is Manning applied column by column at
the depths and water-surface slope that ANUGA itself reached in the strip x = 800 to 1,200 m; that is the
steady uniform solution of the 2-D equations without lateral mixing, and it is the divided-channel method with
vertical divisions and no shear on them, which is FluvTree's partition for a rectangular channel without wall
friction. It was not fitted to anything.

| Algorithm, cell size | Time (s) | Mean depth, floodplain / channel (m) | ANUGA discharge, channel / floodplain (m3/s) | Manning by column at those depths and that slope, channel / floodplain (m3/s) | Channel share of discharge, ANUGA / Manning | ANUGA minus Manning, channel / floodplain | Triangles / wall time |
|---|---|---|---|---|---|---|---|
| DE1, 10 m | 3000 | 1.0157 / 3.0150 | 253.041 / 178.223 | 266.046 / 173.561 | 0.58674 / 0.60519 | -4.89 % / +2.69 % | 16000 / 101.2 s |
| DE0 (default), 10 m | 3000 | 1.0401 / 3.0399 | 237.689 / 193.514 | 270.210 / 180.898 | 0.55122 / 0.59899 | -12.04 % / +6.97 % | 16000 / 60.5 s |
| DE1, 5 m | 2400 | 1.0097 / 3.0092 | 256.960 / 174.534 | 265.023 / 171.755 | 0.59551 / 0.60677 | -3.04 % / +1.62 % | 64000 / 625.1 s |

(Columns are written by `assemble.py` in scratch from the last output line of each run of the appendix script; the nominal column-Manning share at depths of exactly 1 m and 3 m is 0.60938.)

Halving the cells from 10 m to 5 m (four cells across the channel to eight) reduces the channel's deficit
with `DE1` from 4.89 % to 3.04 %: it falls more slowly than the cell size. The 5-m run ends at 2,400 s, the
others at 3,000 s.

Reading of the numbers, as hypothesis: the scheme's dissipation acts on the jump of along-stream momentum across
the bank edges and so transfers momentum from channel to floodplain, as a lateral eddy viscosity would. ANUGA's
own validation report says the same of its trapezoidal channel case: "There will probably be some numerical
diffusion in the cross-channel velocity profiles" (`validation_tests/analytical_exact/trapezoidal_channel/
results.tex`). A check of FluvTree against ANUGA therefore needs (1) `DE1` or `DE_ader2`, not the default; (2) a
mesh-convergence series carried further than the two meshes here, since the difference is of the size of
what would be tested; and (3) care in
what is compared: real rivers do exchange momentum across the bank, and the divided-channel method omits it,
so some of this difference is physics that 1-D lacks, in an amount that here is set by the mesh rather than by
a turbulence closure.

### Recommendation for ANUGA

**Independent check: yes, for water, on a reach.** It installs with pip, is driven from Python, and is licensed
compatibly. The proposed check, a channel through a narrow and then a wide valley reach with water leaving and
returning, is a small script on the pattern of the appendix (bed set at centroids; inlet operator; set-stage
outflow), and ANUGA carries a tracer or a sediment fraction across the bank with the water, so the share of a
suspended load that leaves the channel can be read as well. That run was not made here. **Dependency: no**
(explicit 2-D, seconds of time step). **Source to adapt: one idea**, the Rusanov term of `core_apply_bedload`,
which may be reused under Apache-2.0 with attribution or simply rewritten from its two lines. **anugaSed: none**
(unmaintained, Python 2, suspended load only, an undisclosed cap on slope).

## What FluvTree could take, by problem

| Problem | From MIKE | From ANUGA |
|---|---|---|
| 1 Friction slope, odd-even | Froude-weighted blend of the two sections (REF eqs. 1.239 to 1.241); four alternative means; space-centering weight psi against 2 dx bed waves, with their warning on dispersion | centered face flux plus dissipation scaled by the bed-wave speed (`core_apply_bedload`) |
| 2 Unlike sections | divided-channel split of discharge at one friction slope (REF eq. 3.5); parallel branches joined by weirs when the floodplain's velocity matters | depths above the higher bed at an edge |
| 3 Partition | none (transport in the channel only) | resolved in 2-D; usable as a check |
| 4 Filling, minimum depth | slot; transport ramp between delh and 2 delh; non-scouring level | transport ramp between h_min and 2 h_min |
| 5 Width | none in 1-D; 21C bank retreat E_b = - alpha dz/dt + beta S/h + gamma, no accretion | none |
| 6 Boundaries | bed level, load, or "Sediment Supply" (capacity); one-point continuity at the inflow point | closed, equilibrium ("open"), or prescribed bedload |
| 7 Confluences | equal water levels and continuity; loads summed; bifurcation by K Q^n | mesh |
| 8 Coupling | split; bed step implicit through a backwater-linearized capacity; quasi-steady flow | split, explicit, morphological factor |
| 9 Speed | backwater march, per-branch linearization, tabulated sections | none to borrow |
| 10 Transcritical | convective term times 1 - F^2; no jumps resolved | shock-capturing |

## Sources checked

(log of every source opened, dead ends included)

- DHI manual server, `https://manuals.mikepoweredbydhi.help/2023/Water_Resources/<file>`. Obtained (HTTP 200, PDF):
  `Mike_11_ref.pdf` (MIKE 11 Reference Manual, MIKE 2023, 500 pages; cited below as REF),
  `MIKE11_UserManual.pdf` (MIKE 11 User Guide, 510 pages; cited as UG),
  `MIKE21C_Scientific_documentation.pdf` (115 pages; cited as 21C),
  `MIKE_1D_reference.pdf` (MIKE 1D engine reference, 346 pages; cited as M1D),
  `MIKEHydro_River_UserGuide.pdf`. The 2022 folder holds the same file names. Dead ends on that server (not PDFs):
  `MIKE1D_reference.pdf`, `MIKE21C_User_Guide.pdf`, `MIKE_21C_Scientific_Doc.pdf`.
  Page numbers below are the printed page numbers, which equal the PDF page numbers in REF.
- Web search for the MIKE 11 reference manual: found only Scribd copies and DHI product pages; the product page
  says MIKE+ Rivers succeeds MIKE 11 and that the last MIKE 11 release was planned for MIKE 2023.1
  (https://www.mikepoweredbydhi.com/products/mike-11, as summarized by the search; not opened by me).
- `https://github.com/anuga-community/anuga_core`, cloned (depth 1) to scratch; HEAD 44ed9a1, 2026-11-13.
- `https://github.com/mperignon/anugaSed`, cloned to scratch; HEAD a9ba1ba, 2017-05-26; branches master, stable.
- This repository: `docs/analysis-centered-slope/README.md` (read, for what FluvTree does now).

## Findings log, MIKE 11 (raw, in the order read; the organized report follows below when complete)

- REF 1.2 p. 18: "The MIKE 11 hydrodynamic module (HD) uses an implicit, finite difference scheme for the
  computation of unsteady flows in rivers and estuaries."
- REF 1.3.1 p. 19 to 20: friction term in the momentum equation is gQ|Q|/(C^2 A R) (Chezy) or gQ|Q|/(M^2 A R^(4/3))
  (Manning); "R is calculated using either a Resistance Radius (R*) or a Hydraulic Radius (Rh) formulation as
  specified by the user in the cross section editor."
- REF 1.3.4 p. 21, resistance radius: R* = [ (1/A) Integral_0^B y^(3/2) db ]^2 (eq. 1.4, as I read the typeset
  equation; the square is implied by the 1/2 power of R in Chezy and is explicit in Appendix A, to be confirmed
  there). "This formulation ensures that the Manning number is almost independent of the water depth in the
  case of composite cross sections." Relative resistance enters through an effective area A_e = Sum A_i / rr_i
  (eq. 1.5).
- REF 1.3.5 p. 21 to 22, hydraulic radius: "The hydraulic radius formulation is based on a parallel channel
  analysis where the total conveyance, K, of the section at a given elevation is equal to the sum of the
  conveyances of the parallel channels. The parallel channels of a cross-section are defined as those parts of
  the cross-section where the relative resistance, rr, remains constant." K = Sum K_i (eq. 1.7);
  R_h = [ Sum ( A_i^(5/3) / (rr_i P_i^(2/3)) ) / A ]^(3/2) (eq. 1.9), with A either the effective area or the
  total area; "Pi does not include the interface between adjoining parallel channels, i.e. a zero shear
  interface has been adopted." "Both hydraulic radius using effective flow area and hydraulic radius using
  total flow area are offered as options in the cross section editor."
- REF 1.3.6 p. 24: "R* allows a smooth transition in the conveyance of the channel as the over bank region
  becomes flooded, while Rh causes a sharp, incorrect decrease in the conveyance"; the cure offered for Rh is a
  change of relative resistance at the bank so that the section splits into parallel channels. "R* can
  over-estimate the conveyance for very deep and narrow cross-sections".
- REF 1.3.7 p. 25: bank markers 4 and 5 split a section into left flood plain, main channel, right flood plain;
  K_compound = K_left fp + K_channel + K_right fp (eq. 1.12), K_i = A_i R_i^(2/3) (eq. 1.13),
  R = (K_compound / A_total)^(3/2) (eq. 1.14). One water level and one discharge per section: the split is only
  in the conveyance.
- REF 1.18 p. 115, on problem 3: "This schematisation of the flood plain may not be adequate if sediment
  transport is to be calculated especially where the hydraulic resistance in the flood plain is significantly
  different from that in the channel. This is because the sediment transport is very sensitive to the value of
  velocity and the cross-sectionally averaged velocity will not be representative of the actual velocity in the
  flood plain. For this situation, the river and flood plain may be schematised separately using two or more
  parallel model branches connected by broad crested weirs as for the spilling area defined below."
  p. 116: a spilling flood plain gets its own h-point, joined to the river h-point by a Q-point with a weir
  equation ("link channel", flood cells).
- REF 1.19 p. 118 to 119: three flow descriptions (dynamic, diffusive, kinematic wave). "The high order flow
  description includes a high order and upstream centred description of the friction terms in the momentum
  equation. This formulation allows the simulations to be done with a larger time step". Diffusive wave: "For
  stability reasons the dh/dx term is dampened in the solution, which means that only relatively steady
  backwater phenomena (compared to the time step) are resolved." "None of the three wave descriptions includes
  detailed hydraulic descriptions of hydraulic jumps. However, the chosen formulations ensure a correct
  description upstream and downstream of the jump."
- REF 1.24 p. 126, problem 4 (dry sections): "A narrow slot below the cross-sections is introduced so that the
  calculations can continue when the water surface falls below the bottom of the bed. If the water level
  reaches the bottom of the slot, a small amount of water is automatically added to prevent a complete drying
  out. The applied slot shape starts at a height DELH above the river bottom and extends to 5 x DELH below".
- REF 1.26 p. 129 to 133, quasi-steady solution (problem 8, 9): "The quasi-steady solution is also used for
  simulation of long term phenomena such as morphological changes or the effects of pollutants on water
  quality. As the calculations are based on steady flow conditions there is no upper stability limit to the
  computational time step." "In a system without bifurcations the steady solution is easily obtained with a
  simple backwater solution procedure starting from outflow boundaries and marching against the flow direction
  from one h-point to the next using an iterative method." At bifurcations a nested iteration finds the
  discharge split that makes the water levels equal; each branch is linearized as
  Q_branch = e0 h_upstream + e1 h_downstream + f (eq. 1.165) from three backwater runs (base, discharge +20 %,
  downstream depth +20 %); under-relaxation Relax < 1 in looped systems. Needs discharge at inflow boundaries
  and water level or Q-h at outflow boundaries.
- REF 1.3.4 p. 21 confirmed from the page image: eq. 1.4 reads sqrt(R*) = (1/A) Integral_0^B y^(3/2) db, and
  eq. 1.6 sqrt(R*) = (1/A_e) Integral_0^B (y^(3/2)/rr) db.
- REF 1.30 p. 159: the dynamic wave solves dQ/dx + dA/dt = q (1.230a) and
  dQ/dt + d(alpha Q^2/A)/dx + gA dh/dx + gQ|Q|/(C^2 A R) = 0 (1.230b); assumptions include "the flow is
  subcritical (Supercritical flow is modelled in MIKE 11, using more restrictive conditions, however".
- REF 1.31 p. 160, PROBLEM 1: "The solution of the equations of continuity and momentum is based on an implicit
  finite difference scheme developed by Abbott and Ionescu (1967)." "A computational grid of alternating Q
  (discharge) and h (water level) points is used as illustrated in Figure 1.64. The computational grid is
  automatically generated on the basis of the user requirements. Q-points are placed midway between
  neighbouring h-points and at structures, while h-points are located at cross-sections, or at equidistant
  intervals in between if the distance between cross-sections is greater than maximum dx".
- REF 1.33 p. 161 to 162: "MIKE 11 assumes a linear variation of all the variables between each time step and
  grid point." Courant number (dt (V + sqrt(g y)) / dx) "Typically a value of Cr is of the order of 10 to 15,
  but much higher values have been used (up to 100)"; "The finite difference scheme used in MIKE 11 (6-point
  Abbott scheme), allows Courant numbers up to 10-20 if the flow is clearly sub-critical".
- REF 1.34 p. 162 to 166, steady state energy equation, PROBLEM 1 (this is the option nearest to FluvTree's step
  backwater). Selected by "Use energy equation" on the Quasi Steady page. Eq. 1.233:
  H1 + alpha1 alpha_M11 beta_sup Q^2/(2 g A1^2) = H2 + alpha2 alpha_M11 beta_sup Q^2/(2 g A2^2) + h_e.
  Velocity distribution coefficient from the three-part conveyance (eq. 1.234):
  alpha = A_t^2 (K_LF^3/A_LF^2 + K_CH^3/A_CH^2 + K_RF^3/A_RF^2) / K_TOT^3.
  Suppression of the velocity head near critical flow (eq. 1.236): beta_sup = 1 - Fr^2 for Fr <= 1, 0 for Fr > 1,
  Fr the larger of the two sections' values; "The suppression can be omitted if desired."
  Head loss (eq. 1.238): h_e = L I_fric + C | alpha1 Q^2/(2 g A1^2) - alpha2 Q^2/(2 g A2^2) | (C default 0.1/0.3).
  Default friction slope (eq. 1.239, read from the page image):
  I_fric = Q|Q| / (M^2 A) * 1 / (phi A2 R2^(4/3) + (1 - phi) A1 R1^(4/3)) for A1 R1^(4/3) < A2 R2^(4/3), and
  I_fric = Q|Q| / (M^2 A) * ( phi / (A2 R2^(4/3)) + (1 - phi) / (A1 R1^(4/3)) ) for A1 R1^(4/3) >= A2 R2^(4/3),
  with phi = 9/10 - (4/10) beta_sup (eq. 1.240), A = (1/10 + (4/10) beta_sup) A1 + (9/10 - (4/10) beta_sup) A2
  (eq. 1.241), M = (M1 + M2)/2 (eq. 1.242). So at low Froude number (beta_sup = 1) phi = 1/2: a centered mean;
  as Fr goes to 1, phi goes to 0.9: nine tenths of the weight on section 2. The manual: "The factor f increases
  stability for high Froude numbers through a upstream centering of the friction term as the Froude number
  increases. If desired the suppression term beta_sup can be fixed at one thus no suppression is applied and the
  friction term is thus centered at the midpoint between sections 1 and 2." Which of sections 1 and 2 is
  upstream is given by Figure 1.66, which I did not read as an image; the manual's sentence says the weight
  shifts upstream. Note also that the mean switches between arithmetic mean of A R^(4/3) and arithmetic mean of
  its reciprocal according to which section is the larger: in both branches the larger-conveyance section is
  the one whose form gives the SMALLER friction slope of the two candidate means? (not checked; hypothesis.)
  "MIKE 11 has 4 alternative evaluations of the friction slope. ... The chosen evaluation method is a global
  setting": Average conveyance I = (Q1 + Q2)^2/(K1 + K2)^2 (1.243); Average friction
  I = (1/2)(Q1^2/K1^2 + Q2^2/K2^2) (1.244); Geometric mean I = sqrt(Q1^2/K1^2 * Q2^2/K2^2) (1.245); Harmonic mean
  I = 2 (Q1^2/K1^2)(Q2^2/K2^2) / (Q1^2/K1^2 + Q2^2/K2^2) (1.246). These are the same four as HEC-RAS.
  Reach length weighted by conveyance: L_i = (L_LF K_LF + L_CH K_CH + L_RF K_RF)/K_TOT (1.247), L = (L1 + L2)/2.
- REF 1.36 p. 171 to 173, PROBLEM 10: "The solution scheme in MIKE 11 will not truly simulate supercritical flow.
  The solution scheme is designed for subcritical flow, and compensations are made to enable supercritical flow
  to occur." "The numerical algorithm adopted in MIKE 11 is based on a staggered computational grid and cannot
  accommodate two boundary conditions at the same boundary or a singular solution." The convective term is
  multiplied by beta = 1 - F^2 for F <= 1, 0 for F > 1 (eq. 1.256); "Similarly, the differential equation is
  gradually centred upstream as the influence of the upstream conditions increases." An alternative
  beta = 1 for F <= a, 1/(F + 1 - a)^b for F > a (eq. 1.257) "performs well for transition from sub- to
  supercritical flow, whereas hydraulic jumps are less accurate." p. 173: with suppression "energy is not
  conserved and varies according to velocity."
- REF 1.39 p. 177 to 179: fixed, tabulated, or adaptive time step; adaptive criteria are limits on the change of
  Q and h per step, on the Courant numbers, and on the misfit of interpolated boundary values; a failed
  criterion cuts the step by a user ratio ("trial and acceptance").
- REF 3.2 p. 210, PROBLEM 8: the non-cohesive sediment transport module (NST) runs in two modes. Explicit:
  "There is no feedback from the sediment transport calculations to the HD module." Morphological: "sediment
  transport is calculated in tandem with the HD module. The feedback from the sediment transport calculations
  to the HD is achieved through solution of the sediment continuity equation and through the updating of the
  bed resistance". Transport laws listed on p. 210 to 211: Ackers and White; Ashida and Michiue; Ashida,
  Takahashi and Mizuyama; Engelund and Fredsoe; Engelund and Hansen; Lane and Kalinske; Meyer-Peter and Mueller;
  Sato, Kikkawa and Ashida; Smart and Jaeggi; van Rijn.
- REF 3.5 p. 213, PROBLEMS 2 and 3: "The model updates the level of the entire cross-section or only a part of
  it (normally representing the river channel) and leaving the bottom level of the remaining part of the
  cross-section (normally representing the flood plains) unchanged. The model distinguishes between the river
  channel and flood plain using a divide level specified in the cross-section editor, i.e. levels in the
  cross-section below this divide level are assumed to belong to the river channel." "If a divide level has
  been specified only the river channel is updated, which implies that sediment transport only takes place in
  the river channel." Transport is computed from u = Q_c/A_c (3.2), D = R_c (3.3), W_t = A_c/R_c (3.4), with
  subscript c the river channel.
- REF 3.5 p. 214, PROBLEM 2 (the channel's share of the discharge): "Assuming that the friction slope is
  constant across the free water surface width the discharge in the river channel can be expressed as"
  Q_c = Q_t M_c R_c^(2/3) A_c / (M_t R_t^(2/3) A_t) (Manning; eq. 3.5), with composite values
  R_t = [ (sqrt(R_c) A_c + sqrt(R_f) A_f) / A_t ]^2 (3.6a; the square roots are not legible in the text
  extraction and are inferred from the resistance-radius definition, UNVERIFIED as typeset),
  M_t = (M_c R_c A_c + M_f R_f A_f)/(R_t A_t) (3.6b; powers of R likewise not legible, UNVERIFIED).
  This is a divided-channel conveyance split, the same idea as FluvTree's.
- REF 3.5 p. 215 (page image read), WHERE SEDIMENT LIVES: "The sediment continuity equation is solved at
  h-points using a Preissmann Scheme." Eq. 3.7:
  (1 - eps) [ (1 - psi) W dz_j^(n+1)/dt + psi W dz_(j+1)^(n+1)/dt ]
  + theta (Qt_(j+1)^(n+1) - Qt_j^(n+1))/dx + (1 - theta) (Qt_(j+1)^n - Qt_j^n)/dx = 0,
  with "W width of the river channel or entire cross-section, defined as the width of the cross-section at the
  calculated water surface", psi the "space centring coefficient (0,5 <= psi <= 1)" and theta the "time
  centring coefficient (0,5 <= theta <= 1)". The new-time transport is linearized in the bed change:
  Qt_j^(n+1) = Qt_j^n + (dQt/du du/dz + dQt/dD dD/dz)_j dz_j^(n+1) (3.8), and "du/dz and dD/dz are, by default,
  calculated assuming locally steady flow (back water curve)." So transport and bed change are both at h-points
  (cross-sections); the Exner balance is a box (Preissmann) scheme over the reach between two h-points, with
  the storage term weighted between its two ends by psi. It is not a cell-centered finite volume with face
  fluxes.
- REF 3.5.1 p. 216 to 220, BED LEVEL UPDATE ACROSS THE SECTION (headings quoted exactly; inequality signs read
  from the page image for Models 1 and 2). "Instead of solving equation (3.7) with respect to dz^(n+1), the
  change in cross-sectional area dA is calculated, dA^(n+1) = W dz^(n+1). The cross-section is subsequently
  updated (i.e. the processed cross-sectional data tables used in the computation are changed) in one of the
  following ways":
  - "Model 1 Deposition in horizontal layers. Erosion as model 5"
  - "Model 2 Deposition and erosion uniformly distributed below the water surface. No deposition and erosion
    above" (z_i^(n+1) = z_i^n + dA/W_surface for z_i^n <= h; unchanged above; eq. 3.17)
  - "Model 3 Deposition and erosion proportional with depth below water surface. No deposition and erosion
    above" (z_i^(n+1) = z_i^n + alpha (h - z_i^n), alpha = dA/A_surface; eq. 3.20)
  - "Model 4 Deposition and erosion uniformly distributed over the whole cross-section (i.e. below the bank
    level)" (z_i^(n+1) = z_i^n + dA/w_top; eq. 3.23)
  - "Model 5 Deposition and erosion proportional with depth below bank level (top level)" (alpha = dA/A_top;
    eq. 3.26)
  In every model: "Widths: unchanged". PROBLEM 5: MIKE 11 does not change channel width; only the level, area
  and radius columns of the processed table change. The manual's caution (p. 216): "Such considerations are
  necessary when the results from the MIKE 11 morphological model are interpreted, as the model is only
  one-dimensional. ... The appropriate model should be chosen based on engineering judgement."
- REF 3.5.2 p. 220 to 221, PROBLEM 6: "The unknown variable in the finite difference scheme is Z. ... Boundary
  conditions should therefore be given in terms of bed level variation, although a sediment transport boundary
  condition can also be given." With an imposed load far from the computed capacity the box scheme is unstable
  ("may give rise to numerical stability problems"), and then "the difference between the transport specified
  at the boundary and the calculated transport at the in-flow point ... is assumed to erode/deposit at the
  inflow point, (one point continuity)" (eq. 3.29). "Boundary conditions should be given at all inflow
  boundaries."
- REF 3.5.2 p. 221, PROBLEM 7 (sediment at nodes): "At nodal points the sediment is distributed according to the
  flow discharge, Q, (i.e. with coefficients K1 to K4 and exponents n1 to n4 equal to 1) or according to a user
  specified distribution". Eq. 3.30: Qt_3 = K3 Q3^n3 / (K3 Q3^n3 + K4 Q4^n4) * (Qt_1 + Qt_2). "The first grid
  points in branches 3 and 4 are treated in the same way as external boundaries". So a confluence passes the
  summed load on; only a bifurcation needs a rule, and the rule is a power law in discharge.
- REF 3.5.3 p. 222, PROBLEM 4: transport is multiplied by f = 0 for D <= delh, (D - delh)/D for
  delh < D <= 2 delh (as extracted; the middle expression is UNVERIFIED as typeset), 1 for D > 2 delh (eq. 3.31),
  because in the slot "the calculated velocity may have a rather arbitrary value".
- REF 3.5.4 p. 222, PROBLEM 1 (odd-even modes, in MIKE's own words): "The Preissmann scheme is well suited to
  the solution of hyperbolic problems with only one characteristic. However, it has a drawback. At small
  Courant numbers it may generate short wave oscillations (wave length 2 dx). The oscillations can be damped
  by space forward centring the scheme (i.e. by using a large value of psi). This, however, will give rise to
  numerical dispersion at high Courant numbers. At a later stage an option for automatic selection of the
  optimum value of psi will be incorporated, i.e. the value which just prevents the short wave oscillations."
  And PROBLEMS 8, 9: sediment Courant number Cr = 5 (dt/dx)(q_t/D) 1/(1 - eps) (eq. 3.32); "This implies that
  the morphological model can run with a much larger time step than the dynamic flow model and that a
  quasi-steady flow simulation will be sufficiently accurate, (see also de Vries, 1981)".
- REF 3.6 p. 222 to 227, graded sediment: two layers, "an active layer overlying a passive layer"; the active
  layer thickness is "one half of the dune height"; Egiazaroff hiding correction (eq. 3.35); total load is the
  sum over classes weighted by their fractions (3.37); the bed change is solved from the total, then each
  class's continuity gives the new active-layer fractions. Boundary: fractions and bed level, or fractional
  loads; with zero load at a boundary "all the fraction proportions are automatically set to zero except for the
  most coarse fraction which is set to 1" (3.6.2 p. 227).
- REF A.4 p. 405, PROBLEM 1 (damping by forward centering): "A forward centring of the dh/dx term in the numerical
  scheme has a dissipative influence which can be demonstrated using the Taylor-series. The forward centring is
  automatically introduced in MIKE 11 when the flow becomes supercritical in that particular channel section.
  Additionally, the centring can be specified by the user for sub-critical flows through the centring
  coefficient DELTA (0.5 < delta < 1)." The centering is in TIME (weight delta on level n+1, eq. A.4.1), and the
  leading error term is (2 delta - 1)(dt/2) d2h/dxdt.
- REF A.5.1 p. 407: coefficients "are in h-points calculated using the finite difference approximation to the
  continuity equation and in the Q-points using the finite difference approximation to the momentum equation
  (or in case there is a structure in the Q-point using the actual structure algorithm)"; "the first and the
  last grid point in a branch always are h-points"; PROBLEM 7: "In MIKE 11 water level compatibility applies in
  the nodes, i.e. the water level in the first point in a branch equals the water level in the node". REF 1.17.6
  p. 115 says the same: "MIKE 11 uses water level compatibility at nodes, thus all cross sections located at
  the same node will have equal water level." A node has a continuity equation with a storage area (eq. A.5.7,
  p. 410). No energy or momentum balance at a junction: equal water levels plus continuity.
- REF A.5.2 to A.5.3 p. 410 to 412, PROBLEM 9: each branch is reduced by a double sweep to a linear relation
  between its end-node water levels; the node matrix (N nodes) is solved by Gaussian elimination after
  automatic bandwidth minimization.
- REF A.9 p. 429 to 433, PROBLEM 1 (the staggered grid and why): "Q-points are always placed midway between
  neighbouring h-points, while the distance between h-points may differ." "The adopted numerical scheme is a
  6-point Abbott-scheme". Continuity: "As only Q has a derivative with respect to x, the equation can easily be
  centred at an h-point" (p. 430); dQ/dx is the difference of the Q-points on either side over 2 dx_j (A.9.3),
  storage width from the surface areas of the two half reaches (A.9.5). "The momentum equation is centred at
  Q-points" (p. 432); dh/dx is the difference of the two neighboring h-points (A.9.9), time-averaged. The
  friction term is evaluated at the Q-point itself (coefficient beta_j = f(Q_j^n, dt, dx, C, A, R), p. 433).
  This is all the manual says on why: each equation has its x-derivative in one variable only, and that
  variable sits on either side of the point where the equation is centered. So the surface slope (and with it
  the friction slope it balances) lives at Q-points, between sections, as a compact two-point difference; a
  2 dx mode in h is seen by every Q-point. The manual does not discuss odd-even decoupling by name.
  By default "the equations are solved by default two times at every time step" (NoITER; p. 433).
- UG 6.6.2 p. 325, PROBLEM 7: "Node Compatibility. This switch should be set to water level since the energy
  compatibility is not available."
- UG 6.7.2 p. 327: with "Use energy equation", option "Allow upstream slope": "If this switch is off the solver
  will project the downstream water level to the upstream location and add 1 mm in situations where the water
  level is sloping in the opposite direction of the flow." (Compare FluvTree, which refuses a trial state whose
  energy line rises downstream.)
- UG 9.0.1 p. 408: in the morphological mode "The sediment transport is calculated in time and space as an
  explicit function of the corresponding values of the hydrodynamic parameters calculated in tandem." So the
  coupling is split (flow step, then sediment step, each time step), with the bed step itself implicit through
  the linearization of eq. 3.8.
- UG 9.2.3 p. 415 to 416, bottom level update methods, quoted exactly: "The default method is an assumption that
  the whole cross section is moved undistorted up in the case of deposition and down in the case of erosion."
  Alternatives through `MIKE11.ini` (`BOTTOM_LEVEL_UPDATE_METHODS`): "Method no 1. Deposition in horizontal
  layers from the bottom. Erosion proportional with depth below bank level"; "Method no 2 Deposition and erosion
  uniformly distributed below the water surface. No deposition and erosion above."; "Method no 3 Deposition and
  erosion proportional with depth below water surface. No deposition and erosion above."; "Method no 4
  Deposition and erosion uniformly distributed over the whole cross section (i.e. below the bank level)."; "Method
  no 5 Deposition and erosion proportional with depth below bank level". UG 9.9.3 p. 427 shows
  `BOTTOM_LEVEL_UPDATE_METHODS = 4`. "it is not unfortunately not possible to extract and present the updated
  cross sections shapes due to morphological updating. from any result-file" (p. 417).
- UG 9.5 p. 419 to 420: default sediment split at a node, eq. 9.1: QSt_m^(n+1) = (Sum_up QSt^n) Q_m / Sum_down Q_i,
  outflow in a branch in proportion to its share of the node's discharge; a preset distribution can replace it.
- UG 9.6 p. 421: "Sediment can be transported into a passive branch, but the sediment eventually transported
  into a passive branch is 'trapped'".
- UG 9.7 p. 422 to 423, PROBLEM 4 (a floor): "Non scouring bed level ... If, during a morphological simulation,
  bed erosion occurs and the bottom of the bed reaches the defined Non scouring bed level, no further bed
  erosion will take place."
- UG 4.1.3 p. 222 and 235 to 237, PROBLEM 6, boundary types for ST: "Bottom Level is specified for ST models,
  where the variation of the bottom (river bed) level is required as a constant value or a function of time";
  "Sediment Transport is specified for ST models, when a variation of the inflow of sediment is required";
  "Sediment Supply is specified for ST models, when neither the bottom level nor the sediment transport is
  known. Instead the inflow of sediment is computed by the sediment transport engine and set equal to the
  sediment transport capacity." (page of this list: line 9036 of the text extraction, in section 4.1.3; exact
  printed page not recorded). Bottom level boundaries "at Open boundaries only"; sediment inflow may also be a
  point source.
- MIKE HYDRO River User Guide (2023) section 11 p. 243 to 249: the successor interface keeps the ST module
  ("cohesive and non-cohesive sediment transport, morphological changes and alluvial resistance changes").
  Its morphological update methods are three: "Horizontal distribution", "Uniform distribution: erosion and
  deposition are evenly distributed along the cross section", "Proportional to depth: ... This method uses the
  Floodplain level definition ... Primarily for use in cross sections with floodplain to exclude the floodplain
  from sediment transport calculation" (p. 248 to 249). Cross-section setting "Sediment transport - Flood level
  definition. This controls the level of the floodplain above which no sediment transport calculation is
  considered": none, "Min. of markers 4 and 5", or user defined.
- M1D (MIKE 1D reference, 2023): 24 hits for "sediment", none a sediment transport chapter (dam-breach erosion
  only). The scientific description of ST remains the MIKE 11 reference manual.

## Findings log, MIKE 21C (Scientific Documentation, MIKE 2023; printed page numbers)

- 21C 2.1 (line 878 of the extraction, near p. 11): "The equations are solved by an implicit finite difference
  technique with variables (water flux density P and Q in two horizontal directions and water depth H) defined
  on a space staggered computational grid". Curvilinear orthogonal grid.
- 21C 4 p. 64, PROBLEM 8: "In uncoupled models, the solution of hydrodynamics is solved at a certain time step
  prior to solution of the sediment transport equations. Subsequently, a new bed level is computed and the
  hydrodynamic model proceeds with the next time step. The latter approach is applied in the present modelling
  system."
- 21C 4.1 p. 64 to 65: (1 - n) dz/dt + dSx/dx + dSy/dy = dSe (eq. 4.1), Se "Lateral sediment supply from bank
  erosion". "A space centred - time forwarded difference scheme is applied. The time step is limited by the
  Courant criterion, i.e. that the Courant number should be less than 1." (explicit bed update.)
- 21C 4.1.1 p. 67, PROBLEM 6: an imposed load that differs from capacity makes "erosion (or deposition) ... take
  place just at the boundary line"; with suspended load, "the extra sediment will enter the model as additional
  suspended sediment." 4.1.2 p. 68: or a dz/dt boundary.
- 21C 4.1.3 p. 68 to 69, PROBLEM 4: dry depth and flood depth "(normally between 0.2 and 0.6 m)"; "no sediment
  transport occurs over dry grid cells, and ... the bed level does not change unless grid cells are wet."
- 21C 4.2 p. 69 to 70 (page image read), PROBLEM 5, the bank erosion law:
  E_b = - alpha dz/dt + beta S/h + gamma (eq. 4.10), "E_b Bank erosion rate in m/s; z Local bed level; S Near
  bank sediment transport; h Local water depth; alpha, beta, gamma Calibration coefficients". Sediment released:
  dS_e = E_b (h + h_b)/dn (eq. 4.11), h_b "Height of the bank above the water level", dn "Width of cell next to
  bank line". "The first term is based on the assumption that the shape of the transverse bed profile is
  preserved. Therefore, from geometrical considerations the bank erosion rate is proportional to the bed
  erosion. The alpha-coefficient corresponds to the transverse bed slope at the bank. Transverse bed slopes in
  natural rivers are typically of the order of 5-20 along eroding banks." "The second term is derived by
  considering that the eroded material E_b, is moved downstream by the flow determined sediment transport rate
  S, or at least a fraction beta of it. This means that the beta-coefficient should be chosen in the range from
  0 to 1. Note that the bank erosion module assumes that the bank material is the same as the sediment on the
  river bed." When accumulated erosion exceeds a critical width, the curvilinear grid is regenerated to the new
  bank lines and the bathymetry is transformed onto it.
- 21C 6 p. 94 to 99, planform module: same law (eq. 6.1, with q_s for S), parameters per eroding bank. "The
  update of the grid is designed to be able to capture moderate changes to the planform caused by bank erosion.
  It is not designed to handle things like occurrence of new channels, bifurcations etc." Erosion products
  (6.2.2): bed change in the adjacent cell dz = E (h + h_b) dt / dn (eq. 6.4, symbols partly lost in
  extraction); with cohesive banks "one should not include erosion products"; "Bank_Fraction" for partly sandy
  banks. Hints (6.2.4): "The constant erosion should not be used for practical projects"; "The alpha-term will
  usually be dominating in rivers with sandy banks"; a beta "above unity should give rise to concern".
  There is NO bank accretion (deposition) law in either section: banks only retreat. Narrowing would have to
  come from bed aggradation drying cells. (Absence checked by reading 4.2 and 6.1 to 6.2 in full; the rest of
  the document was searched only by keyword.)

## Findings log, MIKE and Python, license

- Sources: https://github.com/DHI/mikeio (README, fetched through a summarizing reader): BSD-3-Clause; "Read,
  write and manipulate dfs0, dfs1, dfs2, dfs3, dfsu and mesh files"; Windows or Linux; `pip install mikeio`.
  It does not run simulations (the README does not mention any).
- https://github.com/DHI/mikeio1d (README, same reader): MIT; "Read, manipulate, and analyze res1d, res, resx,
  out, and xns11 files"; "Windows, Linux (experimental)"; Linux needs the .NET runtime. Reads results and cross
  sections; the README does not mention running simulations.
- https://github.com/DHI/mikepluspy (README, same reader): Apache-2.0; "Use of MIKE+Py requires a valid MIKE+
  license"; "Run MIKE+ simulations for different modules (CS, EPANET, SWMM) directly from Python"; Windows only
  in the badge. Whether it launches river (MIKE 1D river) runs is UNVERIFIED.
- License of the MIKE engines themselves: proprietary, DHI Software Licence Agreement (REF p. 2: "Copying or
  other reproduction of this manual or the related programs is prohibited without prior written consent of DHI
  A/S"). From a web search summary, not opened by me, so UNVERIFIED in detail: demo mode of MIKE+ is capped (one
  river of 40 grid points) and excludes sediment transport
  (https://userdoc.mike-plus.mikepoweredbydhi.com/en/2026/ModelManager/ModelManager_Intro/Demo_limitations/);
  DHI offers academic licenses and free thesis licenses
  (https://www.dhigroup.com/technologies/mikepoweredbydhi/pricing/academic-licenses).
- Status: MIKE 11 "classic" last release planned MIKE 2023.1, succeeded by MIKE+ Rivers / MIKE HYDRO River on
  the MIKE 1D engine (search summary of https://www.mikepoweredbydhi.com/products/mike-11; UNVERIFIED by me).
  The manuals I read are the MIKE 2023 editions.

## Findings log, ANUGA (source at anuga-community/anuga_core, HEAD 44ed9a1, 2026-11-13; paths relative to the clone)

- `LICENSE.txt`, `pyproject.toml` l. 19: Apache-2.0 ("Copyright 2004 - 2015 Australian National University and
  Geoscience Australia"). `pyproject.toml` l. 23: Python >= 3.10, < 3.16. `RELEASE_NOTES.md` l. 1: current
  release notes are for ANUGA 4.2.0; sediment transport entered in 4.1.0 (l. 354 to 422).
- Install: `docs/source/installation/install_anuga.rst`: "conda create -c conda-forge -n anuga_env python=3.12
  anuga mpi4py", or pip; from source needs a compiler (meson build, Cython and C, OpenMP).
- What it solves: `docs/source/mathematical_background.rst`: 2-D shallow water equations in conservative form,
  U = [h, uh, vh]; source S = [0, -gh(z_x + S_fx), -gh(z_y + S_fy)]; Manning friction
  S_fx = u eta^2 sqrt(u^2 + v^2) / h^(4/3). "The study area is represented by a mesh of triangular cells; the
  conserved quantities h, uh, vh are stored at the centroid of each cell." Cell update: dU_i/dt + (1/A_i)
  Sum_j H_ij l_ij = S_i. "A second-order piecewise-linear reconstruction of the conserved quantities is built
  within each cell ... The slope is limited ... The reconstruction is allowed to be discontinuous across edges."
  Numerical flux: "the central-upwind scheme of Kurganov, Noelle & Petrova" with one-sided wave speeds
  a+ = max(u_i + sqrt(g h_i), u_j + sqrt(g h_j), 0), a- = min(u_i - sqrt(g h_i), u_j - sqrt(g h_j), 0).
  Explicit time stepping under a CFL condition on the cell inradius. Velocity near dry cells is regularized:
  u = uh h / (h^2 + h0). MinMod-type limiter, with a "balanced stage" blend near wet/dry fronts.
- Source, flux: `anuga/shallow_water/gpu/core_kernels.c`, `core_compute_fluxes_central` (l. 3412 on) and
  `anuga/shallow_water/gpu/gpu_device_helpers.h`, `gpu_flux_function_central` (l. 274 on). At each edge the bed
  is `z_half = fmax(zl, zr)` and the depths used in the flux are `h_left = fmax(hle + zl - z_half, 0.0)`,
  `h_right = fmax(hre + zr - z_half, 0.0)`: the hydrostatic reconstruction of Audusse et al. (my identification
  from the code; the code comment says only "Compute z_half (max bed elevation at edge)"). Bed elevation is
  discontinuous across edges ("DE", "discontinuous elevation" algorithms). The bed-slope source is applied as an
  edge pressure term in the same loop (`pressuregrad_work = length * (-g * 0.5 * (h_left * h_left - hle * hle -
  (hle + hc) * (zl - zc)) + pressure_flux)`), which is what makes a lake at rest exact (well-balanced) and
  handles wetting and drying without negative depths. The mass flux carries the dissipation term
  `s_max_s_min * (fmax(q_right[0], ze) - fmax(q_left[0], ze))`, a jump in STAGE, not depth.
- Friction: `core_manning_friction_flat_semi_implicit` (l. 3031): S = -g eta^2 |q| / h^(7/3) at the centroid,
  accumulated into a semi-implicit update (applied as a division, so friction cannot reverse momentum);
  skipped below `minimum_allowed_height`. Friction slope is therefore a CELL (centroid) quantity, from the
  cell's own depth and momentum; it is never averaged between cells.
- Algorithms: `anuga/shallow_water/shallow_water_domain.py` l. 4788: `DE0`, `DE1`, `DE2`, `DE0_7`, `DE1_7`,
  `DE_ader2`. `DE0` (default; l. 3792 to 3832): CFL 0.9, forward Euler, second-order space with limiter
  beta 0.5. The developers' own comment: "beta < 1 also cannot reconstruct a linear stage exactly ... which
  flattens the bed the solver works with (z = w - h) and costs steady slope flow about 12% of its discharge."
  `DE1`: second-order time stepping with beta 1.0. For a check on steady flow over a slope, use `DE1` or
  `DE_ader2`, not `DE0`.
- Low Froude number: `set_low_froude` (l. 4871): the central-upwind dissipation on momentum is scaled by a
  local Froude factor (`gpu_compute_local_froude`), because the unscaled scheme "can lead to excessive damping"
  at low Froude number.
- PROBLEM 1 in ANUGA's own bedload (native since 4.1.0): `core_apply_bedload`, core_kernels.c l. 1054 on.
  Transport q_b is computed at CELL centroids from the cell's own depth, velocity and shear; the edge flux is
  the mean of the two cells plus a dissipation term (l. 1363 to 1398): "CENTRED edge flux: q_edge =
  (q_k + q_nb)/2." "Upwinding was tried first and rejected twice over" (not antisymmetric, or discontinuous at
  converging edges). And: "under the bare centred flux the hump grew a scour hole at its upstream toe and an
  overshoot at its crest that fed back into the flow. So the flux is Rusanov: centred plus a dissipation term
  in (z_nb - z_k) scaled by a bound on the bed-wave speed, |d(q_b . n)/dz| = (gamma/h) |q_b . n| ... the larger
  of the two sides." Code: `qn = 0.5 * (qn_k + qn_nb) - 0.5 * a * (bed_cv[nb] - bed_cv[k])` with
  `a = fmax(qba[k] * fabs(qn_k), qba[nb] * fabs(qn_nb))`; gamma is the logarithmic sensitivity of q_b to depth
  (5.5 for Engelund-Hansen, m 7/3 tau*/(tau* - tau_c*) for a power law in excess Shields stress; l. 1186 to
  1193). This is the same disease FluvTree met (centered mean of two sections, nothing resists the grid-scale
  mode) with a different cure: a bed-difference diffusion sized by the bed-wave speed.
  Bedload laws there: q_b* = K (tau* - tau_c*)^m (`'wong_parker_eq24'` among the presets, per
  `docs/source/setup_anuga_script/sediment.rst` l. 241), Engelund-Hansen total load, Grass. Bed shear either
  f_c |v|^2 or g h S, with S the least-squares slope of the bed or free surface over the three neighbor
  centroids (`core_centroid_slope`, l. 955). Boundary: zero bedload flux, or "OPEN" = the cell's own q_b.n
  ("equilibrium supply"), or a prescribed inflow per boundary tag (l. 1044 to 1052): PROBLEM 6.
  Morphological factor M multiplies the bed change (sediment.rst l. 681 to 684). Bed and flow are split:
  the sediment kernels run after the flow step, explicit.
- ANUGA erosion operators (older, Python): `anuga/operators/erosion_operators.py`: `Erosion_operator` (lowers
  the bed in a region where |momentum| exceeds a threshold, down to a base level), `Circular_`, `Polygonal_`,
  `Bed_shear_erosion_operator` (erosion rate from bed shear with a `shear_factor`, written for dam breaches),
  `Flat_slice_`, `Flat_fill_slice_erosion_operator`; `sanddune_erosion_operator.py` (angle of repose `Ra = 34.0`).
  The source's own notice (l. 26 to 53): these are "the expensive way to evolve a bed ... for less physics and
  no mass conservation. Consider domain.add_sediment_fraction(...)".
- ANUGA native sediment module (4.1.0 on): `anuga/operators/sediment_operator.py`
  (`Sediment_transport_operator`), kernels in core_kernels.c (`core_apply_sediment_source` l. 1663,
  `core_apply_bedload` l. 1054, `core_apply_repose` l. 1482); user page
  `docs/source/setup_anuga_script/sediment.rst`; physics in `docs/source/appendices/physics_spec.md` and
  `sediment_physics.rst` (these two cite Perignon). Suspended fractions are tracers with erosion and deposition
  sources; optional bedload; optional angle-of-repose relaxation ("banks or scour holes", sediment.rst l. 317
  to 319); an erodible base level; porosity; morphological factor. The angle of repose is the only bank
  process: there is no bank erosion or accretion law and nothing about channel width, which in 2-D is an
  outcome of the bed, not a variable.
- anugaSed (Mariela Perignon; https://github.com/mperignon/anugaSed; MIT, "Copyright (c) 2016 Mariela Perignon";
  last commit a9ba1ba, 2017-05-26; Python 2 syntax, e.g. `print anuga.__path__` in the README). Two operators
  copied into an ANUGA install by `install.py`: `operators/sed_transport_operator.py` (494 lines) and
  `operators/vegetation_operator.py` (640 lines). Manual `docs/anugaSed_manual.pdf` (4 May 2016): "The
  mathematical framework behind the sediment transport operator is described in Simpson and Castelltort [2006]
  and Davy and Lague [2009], and in Nepf [1999] and Kean and Smith [2006] for vegetation drag." Suspended-load
  mass balance d(Ch)/dt = E - D - div(q_s) with q_s = beta C q (manual eq. 1); bed dz/dt = (D - E)/(1 - phi)
  (eq. 2); entrainment E = K_e (tau - tau_c), K_e = 0.2e-6 / tau_c^0.5 (eqs. 3, 4, after Hanson and Simon);
  tau_b = rho g h S; deposition D = d* C v_s (eq. 8, Davy and Lague), v_s from Ferguson and Church, d* from a
  Rouse profile "assuming z_o = D50/30 and a flow depth of 1 meter". "Currently, the sediment transport
  operator can only be used with a single processor." "The sediment transport operator acts only on cells with
  a flow depth greater than a minimum depth (5 cm) and non-zero x-directed momentum."
  In the source (master): `calculate_energy_slope` (l. 217 to 247) uses the BED slope (elevation gradient),
  not the energy slope (that code is commented out), and caps it: `self.S[self.S > num.mean(self.S)/2] =
  num.mean(self.S)/2`; `sediment_flux` (l. 419 to 470) is first-order upwind in concentration on ANUGA's edge
  momenta and caps concentration (`self.conc[self.conc > 0.2] = 0.2`). No bedload, no grain classes, no bank
  process. Vegetation: drag of cylinder arrays (`veg_diameter`, `veg_spacing`).
  It is superseded for practical purposes by the native module in ANUGA 4.1.0 and later.

## Findings log, ANUGA test run (2026-11-28)

- Install: `python3 -m venv` in the session scratch directory, then `pip install --only-binary=:all: anuga`:
  anuga 4.2.0 installed from a binary wheel with numpy, scipy, netCDF4, matplotlib, meshpy, pymetis, pandas,
  xarray, pyproj (no compiler, no conda, nothing outside the scratch directory). `import anuga` prints
  "WARNING: Could not import mpi4py - defining sequential interface" and works.
- Script (throwaway, in scratch, reproduced in the appendix of this report): `compound_uniform.py ALG dx T`.
  Straight reach 2,000 m by 200 m, bed slope 0.001, Manning n 0.03 everywhere, a channel 40 m wide and 2 m
  deeper than the floodplain in the middle (vertical banks on cell edges), floodplain depth 1 m; inflow by
  `Inlet_operator` (Q = 431.767 m3/s, the sum of Manning applied column by column), outflow
  `Transmissive_n_momentum_zero_t_momentum_set_stage_boundary` at the uniform-flow stage, side walls
  reflective. All of these values are my choices. Reference: Manning by column, which is the exact steady
  uniform solution of the 2-D shallow water equations with no lateral mixing, and is the divided-channel
  method with vertical divisions and no shear on them.
- Output, DE1, dx = 10 m (16,000 triangles, 3,000 s of flow, 101.2 s wall time), strip x = 800 to 1,200 m at
  t = 3,000 s, pasted:
  `3000 1.0157 3.0150 253.041 178.223 431.263 0.58674 0.001006`
  (t; mean floodplain depth m; mean channel depth m; Q channel; Q floodplain; Q total m3/s; channel share;
  water-surface slope), and
  `Manning by column at the measured depths and slope: Q channel 266.046, Q floodplain 173.561, channel share 0.60519`.
  The change between t = 2,500 s and 3,000 s is 0.006 m3/s in channel discharge.
- Output, DE0 (the default algorithm), dx = 10 m, same strip and time (60.5 s wall time), pasted:
  `3000 1.0401 3.0399 237.689 193.514 431.204 0.55122 0.001009` and
  `Manning by column at the measured depths and slope: Q channel 270.210, Q floodplain 180.898, channel share 0.59899`.
- Differences, ANUGA minus Manning by column at ANUGA's own depths and slope, computed from the pasted lines:
  DE1 10 m: channel -4.888 %, floodplain +2.686 %; DE0 10 m: channel -12.035 %, floodplain +6.974 %.
- ANUGA's own validation case of this kind: `validation_tests/analytical_exact/trapezoidal_channel/`
  (`numerical_channel_floodplain.py`, `results.tex`): "We do not expect perfect agreement ... There will
  probably be some numerical diffusion in the cross-channel velocity profiles, which will in turn cause errors
  in the mid-channel velocity and free surface elevation."

## Findings log, late additions

- REF Figure 1.66 p. 163 (page image read): flow is from section 2 (left, upstream) to section 1 (right,
  downstream). So phi in eq. 1.239 weights the UPSTREAM section, from 1/2 at low Froude number to 9/10 at
  critical. Eq. 1.233 is reproduced as printed (H1 + ... = H2 + ... + h_e).
- REF eq. 3.6 p. 214 (page image read): R_t = [(sqrt(R_c) A_c + sqrt(R_f) A_f)/A_t]^2;
  M_t = (M_c sqrt(R_c) A_c + M_f sqrt(R_f) A_f)/(sqrt(R_t) A_t); C_t likewise. This replaces the UNVERIFIED
  reading above.
- The hypothesis noted under eq. 1.239 above (which mean gives the smaller slope) was not pursued and is
  withdrawn; the equation is reported as printed.
- ANUGA `CITATION.cff`: authors Stephen Roberts (Australian National University), Gareth Davies (Geoscience
  Australia), Ole Nielsen.
- ANUGA `docs/source/appendices/sediment_physics.rst` l. 1103 to 1163 cites Perignon and others (2013),
  Perignon's thesis (2014), and the anugaSed manual (2016).
- anugaSed `operators/sed_transport_operator.py`: slope cap at l. 238; concentration cap at l. 401, 416, 468.
- Not done: MIKE 21C chapters 1 to 3 and 5 (grid generator, helical flow, transport formulas, quasi-steady
  solver) were not read beyond keyword searches; MIKE HYDRO River and MIKE 1D manuals were searched for
  sediment and morphology only; no MIKE software was run (no license); the ANUGA narrow-to-wide valley check
  against FluvTree was not run.

## Appendix: the ANUGA test script

Run as `python compound_uniform.py DE1 10 3000 OUTDIR` in a virtual environment with `pip install anuga` (4.2.0 here).

```python
"""Throwaway check: steady uniform flow in a straight compound section (channel + floodplain) in ANUGA,
against Manning applied column by column (the divided-channel method with vertical divisions and no shear on
the divisions, which is the exact steady uniform solution of the 2-D shallow water equations without lateral
mixing). Usage: compound_uniform.py ALGORITHM [dx] [finaltime]"""
import sys, time
import numpy as np
import anuga

alg = sys.argv[1]
dx = float(sys.argv[2]) if len(sys.argv) > 2 else 10.0
T = float(sys.argv[3]) if len(sys.argv) > 3 else 6000.0

L, W = 2000.0, 200.0          # reach length, valley width (m): my choice
S0 = 1.0e-3                   # bed slope: my choice
n_man = 0.03                  # Manning n, channel and floodplain alike: my choice
yc0, yc1 = 80.0, 120.0        # channel between these y (40 m wide): my choice
Hbank = 2.0                   # channel bed below floodplain (m): my choice
hf = 1.0                      # nominal floodplain depth (m): my choice
hc = hf + Hbank
qf = hf ** (5 / 3) * S0 ** 0.5 / n_man
qc = hc ** (5 / 3) * S0 ** 0.5 / n_man
Wc = yc1 - yc0
Qc, Qf = qc * Wc, qf * (W - Wc)
Q = Qc + Qf
print(f"anuga {anuga.__version__}; algorithm {alg}; dx {dx} m; final time {T} s")
print(f"L {L} m, W {W} m, slope {S0}, n {n_man}, channel {Wc} m wide and {Hbank} m deep, floodplain depth {hf} m")
print(f"Manning by column: q_channel {qc:.4f} m2/s, q_floodplain {qf:.4f} m2/s, Q {Q:.3f} m3/s, "
      f"channel share {Qc / Q:.5f}")

domain = anuga.rectangular_cross_domain(int(L / dx), int(W / dx), len1=L, len2=W)
domain.set_name(f"compound_{alg}_{int(dx)}")
domain.set_datadir(sys.argv[4] if len(sys.argv) > 4 else ".")
domain.set_flow_algorithm(alg)
domain.set_quantities_to_be_stored({})

def bed(x, y):
    return -S0 * x - Hbank * ((y > yc0) & (y < yc1))

domain.set_quantity("elevation", bed, location="centroids")
domain.set_quantity("friction", n_man, location="centroids")
domain.set_quantity("stage", lambda x, y: -S0 * x + hf, location="centroids")
domain.set_quantity("xmomentum", lambda x, y: np.where((y > yc0) & (y < yc1), qc, qf), location="centroids")

Br = anuga.Reflective_boundary(domain)
Bout = anuga.Transmissive_n_momentum_zero_t_momentum_set_stage_boundary(domain, lambda t: -S0 * L + hf)
domain.set_boundary({"left": Br, "right": Bout, "top": Br, "bottom": Br})
anuga.Inlet_operator(domain, [[dx / 2, 0.0], [dx / 2, W]], Q)

xc, yc_ = domain.centroid_coordinates[:, 0], domain.centroid_coordinates[:, 1]
areas = domain.areas
in_ch = (yc_ > yc0) & (yc_ < yc1)
t0 = time.time()
print("columns: t (s); for the strip x in [800, 1200] m: mean depth floodplain (m), mean depth channel (m), "
      "Q channel (m3/s), Q floodplain (m3/s), Q total (m3/s), channel share; water-surface slope 800-1200 m")
for t in domain.evolve(yieldstep=T / 6, finaltime=T):
    st = domain.quantities["stage"].centroid_values
    z = domain.quantities["elevation"].centroid_values
    xm = domain.quantities["xmomentum"].centroid_values
    strip = (xc > 800) & (xc < 1200)
    Ls = 400.0
    Qch = np.sum(xm[strip & in_ch] * areas[strip & in_ch]) / Ls
    Qfp = np.sum(xm[strip & ~in_ch] * areas[strip & ~in_ch]) / Ls
    h = st - z
    hfm = np.average(h[strip & ~in_ch], weights=areas[strip & ~in_ch])
    hcm = np.average(h[strip & in_ch], weights=areas[strip & in_ch])
    a = (xc > 780) & (xc < 820); b = (xc > 1180) & (xc < 1220)
    Sw = (np.average(st[a], weights=areas[a]) - np.average(st[b], weights=areas[b])) / (
        np.average(xc[b], weights=areas[b]) - np.average(xc[a], weights=areas[a]))
    print(f"{t:8.0f} {hfm:.4f} {hcm:.4f} {Qch:.3f} {Qfp:.3f} {Qch + Qfp:.3f} {Qch / (Qch + Qfp):.5f} {Sw:.6f}")
# Manning by column at the MEASURED depths and surface slope of the strip
qc_m = hcm ** (5 / 3) * Sw ** 0.5 / n_man * Wc
qf_m = hfm ** (5 / 3) * Sw ** 0.5 / n_man * (W - Wc)
print(f"Manning by column at the measured depths and slope: Q channel {qc_m:.3f}, Q floodplain {qf_m:.3f}, "
      f"channel share {qc_m / (qc_m + qf_m):.5f}")
print(f"triangles {len(areas)}; wall time {time.time() - t0:.1f} s")
```
