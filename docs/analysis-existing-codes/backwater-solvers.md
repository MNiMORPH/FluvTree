STATUS: COMPLETE

# Open-source solvers for steady 1-D open-channel flow (step backwater): survey for FluvTree

Written 2026-11-28 for Andy Wickert's question on using others' code. Reading task only: third-party code was
cloned (shallow) and read, never installed, built or run. Every claim carries its file and line or its URL;
what could not be verified is marked UNVERIFIED. Interpretation is in Sect. 5 and marked as such.

## 1. What this survey found

No open-source code found here can replace `fluvtree/hydraulics.py` as a dependency, and none solves problem 1
of the brief (where the friction slope lives). Two are worth having as independent checks, and one of those two
contains three pieces of hydraulics that FluvTree does not have.

1. **MASCARET, steady kernel SARAP** (EDF and CEREMA, Fortran 90, GPL-3.0-or-later, on conda-forge as
   `opentelemac` v9.1.1, repository active on 2026-11-27, Python API in TelApy). It is the only open-source
   code found that does all of: steady step computation on a compound channel, branched networks with
   junctions, and supercritical zones with hydraulic jumps. Its license is FluvTree's own, so its source can be
   adapted without a license question. **Recommendation: independent check, and source to adapt** for (a) the
   Debord formulation of channel and floodplain interaction, (b) its fall-back to critical level and its
   supercritical sweep, (c) its head losses at confluences.
2. **STREAM-1D** (Jason Lillywhite, Rust with Python wheels, MIT, `pip install stream1d`, v0.1.1 of 2026-06-09,
   last commit 2026-08-02, one contributor). HEC-RAS-like standard step on surveyed sections with three-zone
   conveyance, mixed regime, bridges and culverts; a single reach with at most one tributary.
   **Recommendation: independent check** for a single compound reach, because it installs with pip and returns
   arrays. Too young and too narrow (no network) to depend on.
3. **HEC-RAS** (closed source, free to use, Linux compute engines distributed by USACE) remains the reference
   that reviewers know. The Python wrappers automate it; they add no hydraulics. Covered in `hec-ras.md`; only
   the wrappers are treated here. **Recommendation: independent check through the wrappers, none otherwise.**
4. Everything else (SWMM and PySWMM, pipedream, MASS1, SPRNT, rivr, pyopenchannel, pyHMT2D's toy backwater,
   WSPRO, SRH-1D, Landlab, Kalypso, the GitHub teaching scripts) is unsteady, or prismatic and single-reach, or
   not open, or unmaintained. **Recommendation: none.** No Julia package and no Landlab component for
   gradually varied flow was found.

The reason that none can be a dependency is structural: FluvTree solves the depths of all sections and the bed
together in one Newton iteration and needs the derivatives of the step residual with respect to depth and bed
(`hydraulics.py` lines 256 to 314). Every code found is a fixed-bed solver that marches section by section with
a scalar root-finder and returns a profile, with no derivatives.

## 2. What FluvTree has (read from `src/fluvtree/hydraulics.py`, 518 lines)

| Item | FluvTree | Where |
|---|---|---|
| Equation | Energy equation between adjacent sections (standard step) | docstring lines 10 to 22 |
| Friction slope of a reach | Arithmetic mean of the two sections' friction slopes, `0.5 * S_f[i] * L + 0.5 * S_f[d] * L` | lines 294 to 295 |
| Solution | All sections at once: Newton on the depths, sparse Jacobian, damped line search, tolerance 1e-10 m of head | `solve`, lines 323 to 362 |
| Coupling to the bed | Returns `dG_dz`, `dG_dzd`, `dG_dh`, `dG_dhd` and `dQs_dh` for the solver's joint Newton system | `step_equations`, lines 256 to 314 |
| Compound channel | Divided-channel method, two zones (rectangular channel, flat floodplain), `S_f = (Q / (K_c + K_f))**2`, velocity-head coefficient `alpha` from `K**3 / A**2` of the two zones | `compound_section`, lines 451 to 477 |
| Junctions | A tributary's last section steps to the first trunk section like any other pair (energy equation with friction over that length) | docstring lines 52 to 54; `bind`, lines 114 to 131 |
| Critical depth, supercritical flow | Not treated: a warning if a Froude number reaches 1 | `check_froude`, lines 316 to 321 |
| Downstream boundary | Water level, or normal depth for the bed slope to base level | `_outlet_boundary`, lines 226 to 244 |
| Width | Self-formed width from the closure, limited by the valley; channel geometry frozen in the compound case | `_section`, lines 156 to 180; class docstring lines 391 to 396 |

`docs/FRAME.md` records that the evolving-channel solver has since moved the energy slope to the drop of the
energy line between centers; this table describes `hydraulics.py` as it stands, which is what the assignment
asked to be compared.

## 3. All candidates

License compatibility is from the FSF license list (https://www.gnu.org/licenses/license-list.html): Expat (MIT):
"compatible with the GNU GPL"; modified BSD and FreeBSD (2-clause): "compatible with the GNU GPL"; "Public domain
material is compatible with the GNU GPL"; CC0: "compatible with the GNU GPL"; Eclipse Public License 1.0: "its
weak copyleft and choice of law clause make it incompatible with the GNU GPL" (the CPL entry, which the EPL entry
says applies equally).

| Code | Maintainer; URL | Language | License; compatible with GPL-3.0-or-later | Alive | Install; Python | What it solves | Recommendation |
|---|---|---|---|---|---|---|---|
| MASCARET (SARAP kernel) | EDF and CEREMA; https://gitlab.pam-retd.fr/otm/telemac-mascaret | Fortran 90 | GPL-3.0-or-later (file headers); same license | Yes: last commit 2026-11-27; conda-forge v9.1.1 modified 2026-10-24 | conda-forge `opentelemac` (linux-64, osx-64, osx-arm64) or compiled; Python API `telapy/api/masc.py` | Steady sub- and supercritical flow on compound channels and branched networks; also unsteady kernels and Courlis (sediment) | Independent check; source to adapt |
| STREAM-1D | Jason Lillywhite; https://github.com/jlillywh/STREAM-1D | Rust | MIT; compatible | Young: repository created 2026-06-05, last commit 2026-08-02, 1 contributor, 10 stars | `pip install stream1d` (wheels for Linux, macOS, Windows); native Python extension | Steady standard step (sub-, supercritical, mixed), bridges, culverts, unsteady Preissmann; single reach, one tributary | Independent check |
| HEC-RAS via ras-commander | William Katzenmeyer; https://github.com/gpt-cmdr/ras-commander | Python | Wrapper MIT; HEC-RAS itself closed source, "Use is not restricted" | Yes: 0.124.0 on 2026-11-16, 131 releases | pip; needs HEC-RAS (Windows, or Wine or Linux engines in containers) | Automates HEC-RAS 6.x plans, reads HDF results | Independent check (see `hec-ras.md`) |
| pyHMT2D | Xiaofeng Liu; https://github.com/psu-efd/pyHMT2D | Python | MIT; compatible | Yes: 2.0.0 on 2026-04-04 | pip; "Currently, only Windows is supported" | Controls SRH-2D and HEC-RAS 2-D; "1D channels and hydraulic structures are not processed"; its Backwater-1D is "a simple toy model for demonstration purpose" | None |
| rashdf; pyras | FEMA FFRD; pyhydro | Python | rashdf: UNVERIFIED; pyras MIT | rashdf 0.12.0 on 2026-03-25; pyras last release 2015-05-13 | pip | Read HEC-RAS HDF files; COM wrapper | None |
| EPA SWMM 5.2.4 | US EPA; https://github.com/USEPA/Stormwater-Management-Model | C | "released in the Public Domain"; compatible | Last push 2025-05-01 | compiled; through PySWMM | Unsteady dynamic wave on node-link networks; no steady solver | None |
| PySWMM | Bryant McDonnell and others; https://www.pyswmm.org | Python on C | BSD-2-Clause; compatible | Yes: 2.2.0 on 2026-10-01 | pip, conda-forge | Wrapper that steps SWMM | None |
| pipedream | Matt Bartos; https://github.com/mdbartos/pipedream | Python, numba | GPL-3.0; compatible | PyPI 0.2.2 of 2023-07-09; last push 2026-08-18 | pip `pipedream-solver` | Unsteady Saint-Venant on sewer and channel networks | None |
| MASS1 | PNNL; https://github.com/pnnl/mass1 | Fortran 90 | "modified BSD License"; compatible | Last push 2025-08-13 | compiled (GNU build system); no Python API | Unsteady 1-D flow and water quality on branched systems | None |
| SPRNT | Frank Liu; https://github.com/frank-y-liu/SPRNT | C | EPL-1.0; **not compatible** | Last push 2022-04-16 | compiled | Dynamic Saint-Venant on river networks | None (license) |
| rivr | Michael Koohafkan; https://github.com/mkoohafkan/rivr | R, C++ | GPL (>= 3); compatible | CRAN 1.2-3; last push 2024-09-03 | CRAN | Standard step and unsteady routing in one prismatic trapezoidal channel; teaching tool | None |
| pyopenchannel | Alexius Academia; https://github.com/alexiusacademia/pyopenchannel | Python | MIT; compatible | Yes: 0.6.0 on 2026-10-24; 3 stars | pip | Profiles in prismatic channels (rectangular, trapezoidal, triangular, circular, parabolic), jumps, gates, weirs | None |
| rcr; Hydraulics-Channel-GVF; teaching notebooks | various (GitHub search) | R, C++, Python | GPL-3.0 where stated | Mostly dormant | none packaged | Basic or prismatic backwater profiles | None |
| WSPRO | USGS and FHWA; https://water.usgs.gov/software/WSPRO | Fortran 77 | Source distributed; no license stated on the page (UNVERIFIED) | Version of 1988; page last modified 2016-07-11 | compiled | "standard step-backwater computational techniques", bridges, culverts; sub-, super- and critical flow | None |
| SRH-1D | USBR; https://www.usbr.gov/tsc/techreferences/computer%20software/models/srh1d/index.html | Fortran 90 | No license stated; executable only | v4.0.1; "compiled to run only within the Windows 7 64-bit operating system" | Windows executable | Steady and unsteady flow, networks, sediment | None (not open; see `morphodynamics-codes.md` for its methods) |
| Landlab | CSDMS; https://github.com/landlab/landlab | Python | MIT | Yes | pip, conda-forge 2.10.1 | No gradually varied flow component among the 61 entries of `src/landlab/components` | None |
| Kalypso (WSPM) | maintainer UNVERIFIED; https://sourceforge.net/projects/kalypso/ | Java (UNVERIFIED) | "LGPLv2" per SourceForge; source not read | Last update 2026-07-31 | Windows installer | Lists a "Water surface profile model" | None (not read) |
| Mage (with Pamhyr2) | INRAE | Fortran (UNVERIFIED) | UNVERIFIED (an aggregator lists "other") | UNVERIFIED | UNVERIFIED | 1-D network flow; host not reachable | None (not read) |
| Julia | | | | | | No open-channel hydraulics package found (GitHub search, 2 unrelated results) | None |

## 4. The three codes read in source

### 4.1 MASCARET, steady kernel SARAP

Clone of https://gitlab.pam-retd.fr/otm/telemac-mascaret at 8254b4f (2026-11-27). Kernel:
`sources/mascaret/Sarap/` (9 files, 4587 lines). Theory guide:
`documentation/mascaret/theory_guide/latex/`. File headers: "MASCARET is free software: you can redistribute it
and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation,
either version 3 of the License, or (at your option) any later version" (`Sarap/repar.f90` lines 1 to 16).

**Equation and friction slope (problem 1).** SARAP does not step the energy equation as such: it discretizes the
steady momentum equation divided by `gS` ("the equation of the water line"), with a momentum coefficient `beta`
for the compound section, between sections 1 (upstream) and 2 (theory guide `2_2_Engines_FD_Resolution.tex`
lines 56 to 60):

    q_l/(2g) (beta_1 V_1/S_1 + beta_2 V_2/S_2) + (V_1^2 + V_2^2)/(4g) (beta_2 - beta_1)/dx + (Z_2 - Z_1)/dx
      + (1/dx)(beta_2 V_2^2/(2g) - beta_1 V_1^2/(2g)) + 2/(1/J_1 + 1/J_2)
      + (zeta_1/dx)(beta_1 V_1 - beta_2 V_2)^2/(2g) + (zeta_2/dx) beta_1 V_1^2/(2g) = 0

The friction slope of the reach is the **harmonic mean** of the two sections' slopes, `JDX = 2 / (1/J_1 + 1/J_2)
dx` (same file, lines 67 to 69). The source agrees: comment "LE TERME REPRESENTANT LES PERTES DE CHARGE REGULIERES
EST PRIS SELON LA MOYENNE HARMONIQUE DES COEFFICIENTS CALCULES DANS CHACUNE DES SECTIONS AMONT ET AVAL: 2/JAVAM =
1/JAV + 1/JAM" (`Sarap/permat.f90` lines 115 to 120), and

    if (decentrement) then
      JAVAM = sign(Q(J)**2, Q(J)) / ( DEBAM**2 )
    else
      JAVAM = sign(Q(J)**2, Q(J)) / ( 0.5_DOUBLE * ( DEBAV**2 + DEBAM**2 ) )
    endif

(`Sarap/permat.f90` lines 657 to 661; `DEBAV`, `DEBAM`: conveyance of the downstream and upstream section). The
harmonic mean of the slopes is the same as the discharge squared over the mean of the squared conveyances. The
keyword `DECENTREMENT` ("UNCENTERED SCHEME", default NO; `sources/mascaret/mascaret.dico` lines 536 to 549) takes
the **upstream section alone**. No staggering and no treatment of odd-even modes: it is a fixed-bed kernel.

**Solution.** Discharge descends the reach; level ascends it section by section. Each step solves `Z_1 = f(Z_1)`
by a secant iteration damped by half-sums, stopped at 1e-6 (theory guide `2_2...` lines 40 to 130: "in general,
the calculation converges within 10 iterations").

**Compound channel (problems 2 and 3, hydraulics only).** Main channel (index m) and floodplain (index M) share
one water level and one energy slope; `sqrt(J) = Q / (D_mg + D_Mg)` with generalized conveyances
(`2_1_Engines_FD_Principles.tex` lines 230 to 275). The Debord formulation (lines 277 to 335) sets

    D_mg = A D_m ,      D_Mg = D_M sqrt(1 + (S_m/S_M)(1 - A^2)) ,
    A = A_0 = 0.9 (K_m/K_M)^(-1/6)                          for r = R_M/R_m > 0.3 ,
    A = (1 - A_0)/2 cos(pi r / 0.3) + (1 + A_0)/2           for r in [0, 0.3] ,

with `K` the Strickler coefficients, `S` the wetted areas and `R` the hydraulic radii. "This equation has been
derived from experiments on physical models." "When A = 1, we obtain the simple model", which is the
divided-channel method. In the source: `A0 = W09 * ( CF2 / CF1 )**W16`, `DEB1 = DEB1 * A`, `VALOP = S2**2 + S1 *
S2 * ( 1._DOUBLE - A * A )`, `DEB2 = CF2 * DSQRT( VALOP ) * RH2**W23` (`Sarap/repar.f90` lines 208, 230, 231 and 239). A
second option composes bank and bed roughness into one bed by the Einstein formula
(`k^(3/2) = P / (P_1/k_1^(3/2) + P_2/k_2^(3/2))`, lines 339 to 400). Parts of the floodplain below the bank level
are ineffective until the water passes the bank ("Progressive Overflow", lines 554 to 600), "the high flow
channel does not contribute to the conveyance, even if a ditch already contains water".

**Junctions (problem 7).** "the continuity equation gives the conservation of discharges at the junction, and
the dynamic equation gives the equality of the water levels" (`2_1...` lines 754 to 848). The guide states the
limit plainly: "the velocities in each branch are rarely similar", and advises to "place the sections 1-2-3 as
close as possible to the junction" and to "introduce singular head losses on the branches upstream of the
junction". The steady kernel computes such losses itself when the keyword `PERTES DE CHARGE AUTOMATIQUE AUX
CONFLUENTS` is set (`mascaret.dico` line 285; `Sarap/calc_pc_conflu.f90`, which interpolates in charts,
`Abaque`, by branch position, discharge and width). A network of confluences only is solved in one descent and
one ascent; diffluences and loops are iterated on the discharge split until the levels agree (`2_2...` lines 603
to 760), and the guide warns that this "becomes very time consuming if the network is complex".

**Critical depth and supercritical flow (problem 10).** Critical level by a stepped search, three passes with
steps refined to 0.01 m and a final linear interpolation, on `FCRIT2 = BETA * Q**2 * ( B1 + B2 ) / GPES / ( S1 +
S2 )**3 - 1` (`Sarap/critiq.f90` line 218), so the compound-section `beta` enters the critical condition. During the
upstream sweep, "SI AU COURS DES ITERATIONS ON DETECTE UN REGIME FLUVIAL A L'AVAL ET TORRENTIEL A L'AMONT, ON
IMPOSE ALORS Z=ZCRITIQUE A LA SECTION AMONT" (`Sarap/permat.f90` lines 126 to 131). Supercritical zones are then
swept from upstream to downstream by bisection from the critical level, and the position of each jump is checked
with the impulse function `F_imp = Q^2/S + g S h_G`: "If the impulse function at the upstream of the hydraulic
jump is higher than the impulse function downstream of the hydraulic jump, the hydraulic jump is moved backward
and the flow remains supercritical" (`2_2...` lines 145 to 186).

**Boundaries (problem 6, flow only).** "the discharge, if it is an upstream end; the elevation, if it is a
downstream end" (`2_2...` lines 660 to 668).

**Install and interface.** conda-forge `opentelemac` v9.1.1, GPL-3.0-or-later, linux-64 and both macOS
platforms, no Windows build (https://api.anaconda.org/package/conda-forge/opentelemac). Whether that build
includes the MASCARET library that TelApy loads: UNVERIFIED. Otherwise compiled from source
(`documentation/docs/building.md`; nightly builds with GFortran 10.2.1 and 8.4.1 per `README.md`). The Python
class in `scripts/python3/telapy/api/masc.py` has `create_mascaret`, `import_model`, `init_hydro`, `compute`,
`get`, `set`, `save_state`, `set_state`; a model is described by files (XML steering file, geometry, laws), not
by arrays.

### 4.2 STREAM-1D

Clone of https://github.com/jlillywh/STREAM-1D at 32ede6f (2026-08-02). MIT ("Copyright (c) 2026 Jason
Lillywhite", `LICENSE`). Steady solver `src/solvers/steady.rs` (7850 lines, of which tests from line 4300).

**Friction slope (problem 1).** Average conveyance, as HEC-RAS by default:

    let k_avg = 0.5 * (k1 + k2);
    let sf = (q / k_avg).powi(2);
    let hf = length * sf;

(`solve_step`, `steady.rs` lines 791 to 796), plus an expansion or contraction loss `c_ec * (hv2 - hv1).abs()` (line 806).
Sections may be densified by interpolation (`src/geometry/densify.rs`). Nothing on odd-even modes.

**Solution.** One section at a time, bisection (50 halvings, residual 1e-8) between bounds chosen by regime so
that the root stays on the right side of critical depth; when no root is bracketed it returns critical depth
(`return Some(z2_min + yc2)`, line 916; bisection from line 921).

**Compound channel.** Surveyed polyline with Manning zones; when overbank flags are given the section is split
into left overbank, channel and right overbank, each with a composite roughness by Horton and Einstein,
`comp_n = (sum_pn15 / perimeter)^(2/3)`, and `K = (1/n) A R^(2/3)`; conveyances are summed
(`src/geometry/processor.rs` lines 729 to 759). Velocity-head coefficient `alpha = sum(K_i^3/A_i^2) / (K^3/A^2)`,
clamped to [1, 10] (lines 782 to 790). This is the same divided-channel method and the same `alpha` as FluvTree's,
on three zones of a surveyed section. (`docs/reference/equations.md` says alpha is "implemented as 1.0 in the
Standard Step sweep"; the code uses `row1.alpha` and `row2.alpha`. The document is behind the code.)
Ineffective flow areas and blocked obstructions are supported.

**Junction (problem 7).** One tributary, subcritical: the main stem below the junction is solved with `q_main +
q_trib`; the upstream main stem and the tributary each take the junction's water-surface elevation as a
downstream level (`src/solvers/junction.rs` lines 59 to 120). Equal water level, no loss, no momentum. README:
"Single reach; one tributary junction (steady, subcritical)"; "no multi-reach networks".

**Critical depth and mixed regime (problem 10).** Critical depth by bisection on `Fr^2 = Q^2 T / (g A^3)`
(`steady.rs` lines 594 to 637; `alpha` is not in this condition). Mixed regime: both sweeps are computed and "at
each cross-section the result with the higher specific force is selected" (`docs/reference/equations.md` Sect. 3;
`steady.rs` lines 3981 to 4000).

**Verification stated by the author:** culvert profiles against HEC-RAS within 0.04 ft, bridge headwater within
2 mm (README, "Verification"). No open-channel compound-section case is listed there.

### 4.3 EPA SWMM (dynamic wave) with PySWMM

Clone of https://github.com/USEPA/Stormwater-Management-Model at 07c371f; version 5.2.4. Included because the
assignment names it; it is not a steady solver and reaches a steady profile only by marching in time.

**Friction (problem 1).** One discharge per conduit; the friction term uses an "upstream weighted" hydraulic
radius, `rWtd = r1 + (rMid - r1) * rho`, where `rho = sigma` when the conduit is not full and flows down the
head gradient, and `sigma = 1` for Froude number <= 0.5, `0` for >= 1, and `2 * (1 - Froude)` between
(`src/solver/dwflow.c` lines 191 to 201, 214). So at low Froude number the friction is evaluated at the
mid-conduit section, and as the Froude number rises it moves to the upstream end. The inertial terms are
multiplied by the same `sigma` (lines 222 to 225), which removes them at Froude 1 (problem 10: supercritical
flow is damped out, not resolved).

**Compound channel.** Irregular transects with one Manning's n each for left overbank, channel and right
overbank; the flows of the parts are summed and stored as one equivalent hydraulic radius, `hradTbl[i] =
pow(qSum * Nchannel / 1.49 / aSum, 1.5)` (`src/solver/transect.c` line 463). Divided-channel method folded into
a table.

**Junctions.** Each conduit's momentum equation is driven by the heads of its two end nodes (`dq2 = dt * GRAVITY
* aWtd * (h2 - h1) / length`, `dwflow.c` line 217), so the conduits that meet at a node share its head. The node
routine (`dynwave.c`) was not read; that there is no energy or momentum balance at a junction is UNVERIFIED.

## 5. Comparison with FluvTree (interpretation, mine)

**How the reach friction slope is averaged.** Four rules are in use among the codes read, and all average two
adjacent sections:

| Code | Rule | Source |
|---|---|---|
| FluvTree `hydraulics.py` | arithmetic mean of `S_f` | lines 294 to 295 |
| rivr | arithmetic mean, `Sfbar = 0.5*(Sfguess + Sf)` | `src/rivmech_characteristic_v7.cpp` line 203 |
| HEC-RAS (default), STREAM-1D | average conveyance, `S_f = ((Q_1 + Q_2)/(K_1 + K_2))^2` | HEC-RAS Hydraulic Reference Manual, "Friction Loss Evaluation", Eq. 2; `steady.rs` lines 791 to 795 |
| HEC-RAS (options) | arithmetic, geometric (`sqrt(S_f1 S_f2)`), harmonic (`2 S_f1 S_f2/(S_f1 + S_f2)`) | same page, Eqs. 3 to 5 |
| MASCARET SARAP | harmonic mean; option: upstream section alone | `permat.f90` lines 115 to 120, 657 to 661 |

"The Average Conveyance method is the 'default' equation used by the program"; "The program also contains an
option to select equations, depending on flow regime and profile type (e.g., S1, M1, etc.)" (HEC-RAS manual, same
page). None of these codes staggers the grid or does anything about a grid-scale mode, because none moves the
bed inside the flow solve. MASCARET's `DECENTREMENT` option is the same one-sided choice that FluvTree tried and
that Andy did not accept; that EDF keeps it as a switch, off by default, is consistent with FluvTree's experience
that it is robust and less accurate, but the MASCARET documents read here do not say why it exists. **On
problem 1 the backwater solvers have nothing that FluvTree lacks.** Any answer will be in the morphodynamic
codes (`morphodynamics-codes.md`, `hec-ras.md`, `delft3d-sobek.md`).

**What a candidate does that ours does not.**

1. *Interaction of channel and floodplain (MASCARET, Debord).* FluvTree's divided-channel method is the case
   `A = 1`. With Debord the channel conveys less and the section as a whole conveys less. The formula evaluated
   for one section of my choosing (rectangular channel 100 m wide, banks 3 m, floodplain 900 m, Manning's n 0.03
   in both, wetted perimeters as in `compound_section`); this is the theory guide's formula computed in this
   session, **not a MASCARET run**:

   | Depth over floodplain [m] | r = R_M/R_m | A | Debord conveyance / divided-channel conveyance | Friction slope ratio at given Q | Channel share of Q, divided | Channel share of Q, Debord |
   |---|---|---|---|---|---|---|
   | 0.10 | 0.034 | 0.9968 | 0.9972 | 1.0055 | 0.9703 | 0.9699 |
   | 0.25 | 0.081 | 0.9829 | 0.9876 | 1.0252 | 0.8849 | 0.8806 |
   | 0.50 | 0.151 | 0.9493 | 0.9730 | 1.0563 | 0.7326 | 0.7148 |
   | 1.00 | 0.264 | 0.9034 | 0.9691 | 1.0647 | 0.5190 | 0.4838 |
   | 2.00 | 0.422 | 0.9000 | 0.9844 | 1.0320 | 0.3305 | 0.3022 |

   The correction is continuous at bankfull (`A = 1` at `r = 0`). Its bearing on problems 2 and 3 is that it is
   an experimentally based rule for how much water the channel loses to the floodplain, which FluvTree now takes
   from conveyance shares alone. It would cost a factor on `K_c` and on `K_f` in `compound_section` and their
   derivatives. Whether it is wanted is Andy's to decide; it is a closure, not a correction of an error.
2. *Flow through critical depth (MASCARET, STREAM-1D).* Both fall back to critical depth where
   the subcritical step has no root, then sweep the supercritical reaches downstream and place the jump by
   specific force (STREAM-1D) or the impulse function (MASCARET). FluvTree warns and continues. Their method
   depends on marching one section at a time; it does not transfer to a simultaneous Newton solve without a
   switch in the residual. As a design reference for problem 10, MASCARET's `permat.f90` and Sect. "Solving of
   supercritical zones" of its guide are the clearest account found.
3. *Head loss at confluences (MASCARET).* Equal levels plus an optional loss from charts. FluvTree's junction is
   an energy step with friction and no local loss. No code read here has a momentum junction in its steady
   solver.
4. *Surveyed sections, ineffective areas, bridges and culverts (STREAM-1D, MASCARET, HEC-RAS).* Not FluvTree's
   problem.

**What ours does that none of them does.** All depths solved at once, with a Jacobian differenced from the section relations;
derivatives of the step residual with respect to the bed, so that flow and bed are implicit together; transport
capacity and its derivative from the same section evaluation; channel width from the closure inside the step.
These are the reasons that the backwater was written in FluvTree, and no candidate offers them.

**Does any do the same thing better?** For the plain subcritical profile on a two-zone section, no: the method
is the same textbook method in all of them, and FluvTree's simultaneous solve is the more capable numerical
form. They are better only in breadth (item list above) and in having been checked against HEC-RAS or used for
decades.

**Use as a check.** (1) STREAM-1D for a single compound reach: build the FluvTree rectangular channel and flat
floodplain as a polyline with `is_overbank` flags, give a downstream level, compare `wsel`. The two differ by
design in the friction average (arithmetic slope against average conveyance), so the comparison must be made on
a grid fine enough that the two rules agree, or FluvTree must be given a switch for the rule; otherwise a
difference of method will read as an error. (2) MASCARET SARAP for a confluence network and, later, for
anything transcritical: its "simple" bed model (`A = 1`) is the divided-channel method, and its junction is equal
water level, which differs from FluvTree's energy step by the velocity-head difference and the friction over the
last length. (3) HEC-RAS, as the reference of record. A check against any of them tests the fixed-bed water
surface only; none can check the coupled solve.

**Open, for whoever continues.** Whether the conda-forge `opentelemac` build exposes the MASCARET API; the
sediment kernel Courlis that ships with MASCARET (`sources/mascaret/Courlis`, with an "FV ADAPTATIVE SCHEME (UNG,
2017)" and an "FV UPWIND SCHEME" for bedload in `mascaret.dico` lines 6868 to 6873), which was outside this
assignment and bears directly on problems 1, 3 and 8; iRIC's 1-D solvers; the sources listed as not checked at
the end of the log.

## Sources checked

(Every source opened is logged here, dead ends included.)

Local files read: `docs/analysis-existing-codes/BRIEF.md`; `src/fluvtree/hydraulics.py` (all 518 lines);
`docs/FRAME.md` (lines 1 to 120); grep of `src/fluvtree/solvers/evolving_channel.py` for the hydraulics.

Web searches (round 1, 2026-11-28):

- "python standard step backwater gradually varied flow open source github": leads `rivr` (R, GPL >= 3),
  TrauthK/Wetlands (Python 2.7 + ArcGIS 10.3, dead end by its dependencies, not opened), satbastola
  CivilEngineering_Tools (teaching pages, not opened).
- "PyPI open channel hydraulics package gradually varied flow ...": lead `pyopenchannel` (PyPI).
- "MASCARET steady kernel SARAP ... TelApy license": search returned nothing relevant (dead end; go to
  opentelemac.org and the GitLab directly).
- "ras-commander HEC-RAS python library github features Linux": PyPI pages for ras-commander.
- "R package rivr ...; R package hydraulics backwater; Julia open channel flow package": only `rivr` returned.
- "open source 1D steady flow river network solver junctions ...": leads `stream1d` (PyPI, Rust), `pipedream`
  (mdbartos, GPL-3.0), `SPRNT` (frank-y-liu), `MASS1` (PNNL).


Fetched or cloned (round 2). Clones are shallow, read only, never built or run, in
`/tmp/claude-1000/-home-awickert-models-FluvTree/3a19f76b-4432-4709-9390-40d67e5302d9/scratchpad/clones/`:

- https://pypi.org/project/stream1d/ and https://pypi.org/project/pyopenchannel/ by WebFetch: page did not load
  ("A required part of this site couldn't load"). Dead end; used the PyPI JSON API instead
  (`https://pypi.org/pypi/<name>/json`) for stream1d, pyopenchannel, ras-commander, pyHMT2D, pyswmm,
  pipedream-solver. Names that do not exist on PyPI: `openchannellib`, `pygvf`, `rascontrol`. `hydraulics` on
  PyPI is an unrelated proprietary "data pump library" (dead end).
- https://github.com/jlillywh/STREAM-1D cloned at 32ede6f (2026-08-02). Read: `README.md`,
  `docs/reference/equations.md` (lines 1 to 200), `docs/reference/hecras_parity.md`, `src/solvers/steady.rs`
  (lines 575 to 1030 and 3970 to 4010), `src/geometry/processor.rs` (lines 725 to 790),
  `src/solvers/junction.rs` (lines 1 to 140), `Cargo.toml`, `LICENSE`.
- https://github.com/mkoohafkan/rivr cloned at 837fb8b (2024-09-02). Read: `DESCRIPTION`,
  `src/rivmech_characteristic_v7.cpp` (grep, lines 25 to 250).
- https://github.com/alexiusacademia/pyopenchannel cloned at b823f24 (2026-10-24). Read: `LICENSE`, file list,
  class and function list of `src/pyopenchannel/gvf/solver.py`, `gvf/composite.py`, `geometry.py`.
- https://github.com/mdbartos/pipedream cloned at b9fb759 (2024-05-30). Read: `README.md`, `LICENSE`, file list.
- https://github.com/pnnl/mass1 (WebFetch of the repository page).
- GitHub API `repos/<owner>/<name>` for: jlillywh/STREAM-1D, alexiusacademia/pyopenchannel, mkoohafkan/rivr,
  mdbartos/pipedream, gpt-cmdr/ras-commander, psu-efd/pyHMT2D, pnnl/mass1, frank-y-liu/SPRNT,
  USEPA/Stormwater-Management-Model, pyswmm/pyswmm (created, last push, license, stars).
- Web search "opentelemac MASCARET steady kernel SARAP Debord ...": found only Scribd copies of the MASCARET
  theory guide v8p2 (table of contents) and a River Flow 2012 paper; not opened (third-party uploads).
- Web search "USGS open source step-backwater code WSPRO OR FEQ OR HEC-2 ...": leads
  https://water.usgs.gov/software/WSPRO and https://water.usgs.gov/software/feq/ .

### Findings as first logged (kept as the running record; the account above supersedes it)

- STREAM-1D (jlillywh, Rust with Python wheels, MIT, v0.1.1 on PyPI 2026-06-09, repo created 2026-06-05, one
  contributor, 10 stars): standard step, friction loss by average conveyance `k_avg = 0.5 * (k1 + k2)`,
  `sf = (q / k_avg)^2` (`src/solvers/steady.rs`, `solve_step`, lines 791 to 795); three-zone subdivision (left
  overbank, channel, right overbank) with alpha from `sum(K_i^3/A_i^2) / (K^3/A^2)` clamped to [1, 10]
  (`src/geometry/processor.rs` lines 729 to 790); critical depth by bisection on `Fr^2 = Q^2 T / (g A^3)`
  (`steady.rs` lines 594 to 637); mixed regime by taking, at each section, the profile of higher specific force
  (`steady.rs` lines 3981 to 4000); a single tributary junction, subcritical, tributary and upstream main both take
  the junction water-surface elevation as their downstream boundary (`src/solvers/junction.rs` lines 59 to 120).
  "Single reach; one tributary junction"; "no multi-reach networks" (README).
- rivr (R, GPL >= 3, CRAN 1.2-3, last push 2024-09): prismatic trapezoid only; `Sfbar = 0.5*(Sfguess + Sf)`
  (`src/rivmech_characteristic_v7.cpp` line 203); no compound section, no network.
- pyopenchannel (Python, MIT, 0.6.0 of 2026-10-24, 3 stars): prismatic rectangular, trapezoidal, triangular,
  circular, parabolic sections; integrates the ODE dy/dx = (S0 - Sf)/(1 - Fr^2) rather than stepping the energy
  equation; hydraulic jump located by a momentum match on a prismatic channel (`gvf/composite.py`); no compound
  section, no network.
- pipedream (Python + numba, GPL-3.0, paper DOI 10.1016/j.envsoft.2021.105120 per its README): unsteady
  Saint-Venant on sewer networks (SUPERLINK scheme), not a steady backwater solver.
- MASS1 (PNNL, Fortran 90, modified BSD, last push 2025-08): unsteady 1-D on branched networks; no Python API.
- SPRNT (C, EPL-1.0, last push 2022-04): EPL-1.0 is not compatible with the GPL, so its source could not be
  adapted into FluvTree (license per GitHub API; incompatibility per the FSF license list, to be cited below).
- MASCARET (TELEMAC-MASCARET system; EDF and CEREMA; Fortran 90; GPL-3.0-or-later per the file headers and
  conda-forge metadata). Sparse shallow clone of https://gitlab.pam-retd.fr/otm/telemac-mascaret at 8254b4f
  (2026-11-27), paths `sources/mascaret`, `documentation/mascaret`, `scripts/python3/telapy/api`,
  `documentation/docs`. Steady kernel SARAP in `sources/mascaret/Sarap/` (4587 lines in 9 files). Confirmed:
  - friction slope of a reach = harmonic mean of the two sections' slopes: comment in `Sarap/permat.f90` lines
    116 to 120 ("SELON LA MOYENNE HARMONIQUE ... 2/JAVAM = 1/JAV + 1/JAM") and code line 660,
    `JAVAM = sign(Q(J)**2, Q(J)) / ( 0.5_DOUBLE * ( DEBAV**2 + DEBAM**2 ) )`; an option `decentrement`
    ("UNCENTERED SCHEME", default NO, `mascaret.dico` lines 536 to 549) takes the upstream section alone,
    `JAVAM = sign(Q(J)**2, Q(J)) / ( DEBAM**2 )` (line 658). Theory guide
    `documentation/mascaret/theory_guide/latex/2_2_Engines_FD_Resolution.tex` lines 56 to 70.
  - compound channel by the Debord formulation, which lowers the main-channel conveyance by a factor A and
    raises the floodplain's (`Sarap/repar.f90`; theory guide `2_1_Engines_FD_Principles.tex` lines 277 to 335).
  - junctions: equal water level and continuity of discharge (theory guide `2_1...` lines 754 to 848 and
    `2_2...` lines 603 to 760); diffluences iterated.
  - critical level by a stepped search on `BETA * Q**2 * (B1 + B2) / g / (S1 + S2)**3 - 1` (`Sarap/critiq.f90`);
    supercritical zones swept upstream to downstream and jumps checked with the impulse function (theory guide
    `2_2...` lines 145 to 186).
  - Python: `scripts/python3/telapy/api/masc.py` (class with `create_mascaret`, `import_model`, `init_hydro`,
    `compute`, `get`, `set`, `save_state`, `set_state`).
  - conda-forge: package `opentelemac`, version v9.1.1, license GPL-3.0-or-later, linux-64, osx-64, osx-arm64,
    modified 2026-10-24 (https://api.anaconda.org/package/conda-forge/opentelemac). Whether that build ships the
    MASCARET API library: UNVERIFIED.
- conda-forge API also checked: `pyswmm` 2.0.1 (BSD-2-Clause), `swmm-toolkit` 0.17.0 (CC0-1.0), `landlab` 2.10.1
  (MIT); `mascaret`, `telemac-mascaret`, `hec-ras`: not on conda-forge.
- EPA SWMM 5.2.4 (C, "released in the Public Domain" per `README.md`; shallow clone of
  https://github.com/USEPA/Stormwater-Management-Model at 07c371f, 2025-02-23; `VERSION 52004` in
  `src/solver/consts.h`). Read `src/solver/dwflow.c` lines 75 to 245 and `src/solver/transect.c` (function list,
  lines 388 to 465). Dynamic wave only (no steady solver): one flow per conduit, friction on an "upstream
  weighted" hydraulic radius `rWtd = r1 + (rMid - r1) * rho` with `rho = sigma` and `sigma = 1` for Froude
  <= 0.5, `0` for Froude >= 1, `2 * (1 - Froude)` between (lines 191 to 201, 214); inertial terms multiplied by
  the same `sigma` (lines 222 to 225). Irregular transect: flows of left overbank, channel and right overbank
  summed, then stored as one equivalent hydraulic radius `pow(qSum * Nchannel / 1.49 / aSum, 1.5)` (line 463).
- pyswmm 2.2.0 (BSD-2-Clause, PyPI 2026-10-01); swmm-toolkit 0.17.0 (PyPI 2026-02-26); `swmm5` 5.2.4 (PyPI,
  GPLv3, 2024-03-13).
- pyHMT2D README (https://github.com/psu-efd/pyHMT2D): "1D channels and hydraulic structures are not processed";
  "Currently, only Windows is supported"; has a "Backwater-1D" described as "a simple toy model for demonstration
  purpose". MIT. 2.0.0 on PyPI 2026-04-04.
- ras-commander README (https://github.com/gpt-cmdr/ras-commander) via WebFetch: MIT; automates HEC-RAS 6.x;
  README lists unsteady flow file management and "native Linux unsteady computation on Windows or Linux"
  (Docker); steady results only mentioned under the legacy COM class. 0.124.0 on PyPI 2026-11-16.
- SRH-1D (https://www.usbr.gov/tsc/techreferences/computer%20software/models/srh1d/index.html): v4.0.1 package
  of "program executable, a manual, and example files"; no source offered; "compiled to run only within the
  Windows 7 64-bit operating system"; no license stated. CSDMS page
  (https://csdms.colorado.edu/wiki/Model:SRH-1D): Fortran90, Windows, license "Other", source field blank.
  Not open source as distributed: cannot be a dependency or a source to adapt.
- USGS WSPRO page (https://water.usgs.gov/software/WSPRO): source and executables distributed ("wspro88"), page
  last modified 2016-07-11; documentation Shearman (1990). Method details not on the page.
- pyhnhtools (https://pyhnhtools.readthedocs.io/en/latest/user_guide/std_step_1d.html): docs page for a
  "Standard Step 1D Solver"; not on PyPI under that name; repository and license not found on the page;
  friction averaging, subdivision, critical depth not described. Dead end unless the repository is found.
- PyPI probes, not found: hecrasio, parserasgeo, river-hydraulics, openchannelflow, t-route, troute, backwater,
  gvf, hec-ras-controller, rasopt, hydraulic-toolbox, OpenHydraulics, mannings, hecras, stepbackwater,
  watersurface. Found but irrelevant: raspy, channelpy, pyChannel, flowpy, pyorc, fluids (pipe flow), pysewer.
  Found and relevant to HEC-RAS file handling only: rashdf 0.12.0 (fema-ffrd, reads HEC-RAS HDF), pyras 0.2.1
  (MIT, last release 2015-05-13, COM wrapper), pydsstools 3.1.0.
- Web searches: "HEC-RAS Linux build compute engines RasSteady ..." (leads: USACE Linux zips for 6.1.0 and 6.5,
  a university HPC wiki naming RasGeomPreprocess, RasSteady, RasUnsteady); "SRH-1D USBR source code ...";
  "Julia package open channel flow ...; Landlab component backwater ..." (nothing for Julia or Landlab);
  "Kalypso 1D WSPM ...; Pamhyr2 Mage ...; DassFlow-1D" (leads: Kalypso on SourceForge,
  sourceforge.net/projects/hydraulics-channel-gvf, GPLv3, prismatic channel).

Round 3 (2026-11-28):

- https://www.hec.usace.army.mil/confluence/rasdocs/ras1dtechref/latest/theoretical-basis-for-one-dimensional-and-two-dimensional-hydrodynamic-calculations/1d-steady-flow-water-surface-profiles/friction-loss-evaluation
  (HEC-RAS Hydraulic Reference Manual, "Friction Loss Evaluation"): the four averaging equations, quoted above.
- https://www.hec.usace.army.mil/software/hec-ras/download.aspx : HEC-RAS 7.0.2; "HEC-RAS 7.0.2 with Linux Setup
  Package"; "Linux (compute engines only)"; "Use is not restricted and individuals outside of USACE may use the
  program without charge." The page does not name the Linux executables.
- https://rascommander.info/ras/llms.txt (index only, no content on steady flow) and
  https://rascommander.info/ras/user-guide/execution-backends/index.md (backends, quoted above).
- https://irhpcwiki.hi.is/docs/software/Geology/HEC-RAS/ : redirects to https://wiki.irei.is/... ; not followed.
  Dead end as logged; the search snippet alone says the Linux module provides RasGeomPreprocess, RasSteady and
  RasUnsteady.
- https://csdms.colorado.edu/wiki/Model:BackwaterCalculator : Gary Parker, C, development 1990 to 1991, "As is, no
  updates are provided", source https://github.com/csdms-contrib/stm (not opened; belongs with the
  morphodynamics survey).
- https://landlab.readthedocs.io/en/latest/reference/components/index.html : HTTP 404. Used instead the GitHub
  API listing of `landlab/landlab/src/landlab/components` (61 entries; no backwater or gradually varied flow
  component; nearest are `overland_flow`, `river_flow_dynamics`, `network_sediment_transporter`,
  `gravel_river_transporter`).
- https://www.gnu.org/licenses/license-list.html (first 100,000 characters): compatibility statements quoted in
  the license table.
- https://gitlab.irstea.fr/jean-baptiste.faure/mage : host not found (ENOTFOUND). Dead end. Web search for Mage
  (INRAE) found only that Pamhyr2 (GPL, Python GUI) runs Mage 8 and that an aggregator lists Mage's license as
  "other". Mage's method, license and steady capability: UNVERIFIED.
- https://sourceforge.net/projects/kalypso/ : "GNU Library or Lesser General Public License version 2.0
  (LGPLv2)", last update 2026-07-31, lists a "Water surface profile model". Source not read.
- https://water.usgs.gov/software/code/summary_info/wspro88.txt : WSPRO abstract and method, quoted above.
- GitHub repository search API, queries: "gradually varied flow" (15 results, all teaching scripts or prismatic
  channels: dehongi/open_channel, CarinaTan/open-channel, hafmed/Hydraulics-Channel-GVF (C++, GPL-3.0, prismatic),
  KevinGoode/gvf, beynoldsj/HydroSedFuncs, and notebooks), "standard step backwater" (rchlumsk/rcr, R, GPL-3.0,
  last push 2019), "open channel language:Julia" (2 results, neither a hydraulics package), "backwater curve
  river" (one notebook), "hec-ras steady python" (SayanDey1991/AutoRAS, CC0-1.0, last push 2021;
  teempe/hecras-ws-profile), "step-backwater", "water surface profile open channel hydraulics" (0). None opened
  beyond the listing.
- Web search "github python standard step water surface profile irregular cross section conveyance overbank ...":
  biswashk920/hydraulic-jump, eduardo-jh/hydrx (teaching libraries; not opened).
- MASCARET, further files read: `Sarap/critiq.f90` (lines 110 to 234), `Sarap/repar.f90` (lines 1 to 257),
  `Sarap/calc_pc_conflu.f90` (lines 18 to 110), `mascaret.dico` (lines 285, 536 to 549),
  `documentation/docs/building.md` (grep), `NEWS.txt` (lines 1 to 30 and grep for MASCARET), theory guide
  `2_1_Engines_FD_Principles.tex` (lines 85 to 410, 554 to 600, 754 to 850) and `2_2_Engines_FD_Resolution.tex`
  (lines 1 to 187, 603 to 760, 997 to 1063).

Not checked (out of time or out of this survey's scope; a restart can take these up): iRIC 1-D solvers (Nays1D+),
USGS FEQ and FourPT (unsteady), GSTARS, HEC-2 source, DassFlow-1D, RubarBE, LISFLOOD-FP, NOAA t-route, the
conda-forge `opentelemac` package contents, the WSPRO source and the Shearman (1990) manual.

---

**Summary.** FluvTree's backwater has no open-source replacement: every solver found marches a fixed bed section
by section and returns a profile without derivatives, while FluvTree solves all depths with the bed in one
Newton system. MASCARET's steady kernel (GPL-3.0-or-later, the same license; conda-forge; active this week) is
the one code that covers compound channels, junction networks and supercritical zones together, and it holds
three things worth adapting: the Debord rule for channel and floodplain interaction, which lowers the section's
conveyance by up to about 3 % and the channel's share of discharge by up to about 3.5 points in the example
computed here; the fall-back to critical depth with a supercritical sweep; and chart-based head losses at
confluences. STREAM-1D (MIT, pip) is a convenient check for a single compound reach, and HEC-RAS through its
wrappers stays the reference of record. On the friction-slope question the backwater codes offer only other
two-section averages (average conveyance, harmonic mean, or the upstream section alone) and nothing against a
grid-scale mode.
