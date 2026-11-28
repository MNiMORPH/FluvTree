STATUS: COMPLETE

# Other established 1-D flow and sediment packages (survey for FluvTree, 2026-11-28)

Scope: TELEMAC-MASCARET (MASCARET, COURLIS, GAIA/SISYPHE), SRH-1D, GSTARS, BASEMENT, then iRIC, CCHE1D,
FLUVIAL-12, CONCEPTS, RVR Meander, SWMM, Iber and others. HEC-RAS, the Deltares codes, MIKE and ANUGA are
covered by other agents.

Conventions: every claim carries its source. A claim that I could not verify against a manual or source file
is marked UNVERIFIED. The ten problems are numbered as in `BRIEF.md`.

## Sources checked

(Appended as each source is opened; dead ends included. Sources of sections 2 to 6 are listed at the head
of each section and are part of this log.)

- TELEMAC-MASCARET git repository, `https://gitlab.pam-retd.fr/otm/telemac-mascaret.git`, sparse shallow clone
  at commit 8254b4fffd746e4bc92a03dc344afaee542e3e68 (2026-11-27). Read: `LICENSE.txt`, `README.md`,
  `documentation/mascaret/theory_guide/latex/2_1_Engines_FD_Principles.tex`, `2_2_Engines_FD_Resolution.tex`,
  `documentation/courlis/theory_guide/latex/*.tex` (dead end: every section reads "wip"),
  `documentation/courlis/user/latex/theoretical_aspects.tex`, `numerical_parameters.tex`, `physical_parameters.tex`,
  `prof_evol.tex`, `introduction.tex`; `sources/mascaret/Sarap/permat.f90`,
  `sources/mascaret/Courlis/calcul_pente_energie.f90`, `compute_bedload.f90`, `bedload_mpm.f90`;
  `sources/mascaret/mascaret.dico`; `scripts/python3/telapy/api/masc.py`.
- Dead ends, all sections: Internet Archive CDX query for archived GSTARS files ("Temporarily Offline",
  2026-11-28); `https://pubs.usgs.gov/publication/70032277` (403); guessed usbr.gov GSTARS pages (404);
  `https://rosap.ntl.bts.gov/view/dot/50263` and `/912` (403 by `curl`; not retried); `basement.ethz.ch`
  navigation pages (JavaScript); `https://basement.ethz.ch/download/documentation/docu2.html` (404);
  `https://csdms.colorado.edu/wiki/Model:SRH-1D` (no manual, no source); web searches for a GSTARS manual,
  for RVR Meander / Iber / FLUVIAL-12 together (no useful hits), for iRIC licenses (settled through GitHub).

---

## 1. TELEMAC-MASCARET: MASCARET (1-D flow) and COURLIS (1-D sediment)

| Item | Value | Source |
|---|---|---|
| Maintainer | openTELEMAC consortium (Artelia, BAW, CEREMA, EDF, HR Wallingford, IMDC); MASCARET itself copyright EDF-CEREMA | `README.md`; header of `Sarap/permat.f90` |
| URL | `https://gitlab.pam-retd.fr/otm/telemac-mascaret`, `http://www.opentelemac.org` | clone |
| Language | Fortran 90, Python 3 scripts | tree |
| License | Repository `LICENSE.txt` is GPL version 3; MASCARET file headers read "either version 3 of the License, or (at your option) any later version". Compatible with GPL-3.0-or-later. | `LICENSE.txt`; `Sarap/permat.f90` lines 1-12 |
| Alive | Yes: last commit 2026-11-27 | `git log -1` |
| Install | Compiled (Fortran, the system's own Python build scripts) | tree; details UNVERIFIED |
| Python | Yes: `telapy.api.masc.Mascaret` wraps the MASCARET API (`create_mascaret`, `import_model`, `init_hydro`, `compute(t_0, t_end, time_step)`, `get`/`set` of any state variable, `save_state`/`set_state`). COURLIS is referenced in the API sources (`API/f90/calcul_mascaret.f90`, `import_modele_mascaret.f90`, `pretrait_interface.f90`), so a coupled run can be driven through the API; I did not run it. | `scripts/python3/telapy/api/masc.py`; grep of `sources/mascaret/API` |

**What it solves.** MASCARET: 1-D Saint-Venant on networks, three kernels: SARAP (steady; subcritical,
supercritical or mixed; finite differences), REZO (unsteady subcritical, Preissmann), MASCARET (unsteady
transcritical, finite volumes) (`courlis/user/latex/introduction.tex` lines 11-15). COURLIS: suspended load
(advection-diffusion with Krone and Partheniades for mud, Engelund and Hansen equilibrium concentration for sand)
or bed load (Exner with Meyer-Peter and Mueller, Lefort 2015, Recking 2013, Recking 2015), not both at once
(`theoretical_aspects.tex`, "Sediment transport"). Limit, quoted: "To use COURLIS, only one reach can be
considered. Besides, only the main channel can be taken into account and no singularities can be modeled."
(`theoretical_aspects.tex`, "Hydrodynamics".) So COURLIS has no floodplain sediment and no confluences.

### Problem 1: friction slope (this code has walked our path)

**MASCARET steady kernel (SARAP).** State (level Z, discharge Q) at sections; the energy equation between
sections 1 and 2 takes the friction slope as the **harmonic mean of the two sections' friction slopes**:

> `JDX = \frac{2}{\frac{1}{J_1} + \frac{1}{J_2}} \Delta x`

(theory guide, `2_2_Engines_FD_Resolution.tex`, "Solving principle", eq. Dyn5 and following). Source,
`Sarap/permat.f90` lines 116-120: "LE TERME REPRESENTANT LES PERTES DE CHARGE REGULIERES EST PRIS SELON LA
MOYENNE HARMONIQUE DES COEFFICIENTS CALCULES DANS CHACUNE DES SECTIONS AMONT ET AVAL: 2/JAVAM = 1/JAV + 1/JAM",
implemented at line 660 as `JAVAM = sign(Q(J)**2, Q(J)) / ( 0.5_DOUBLE * ( DEBAV**2 + DEBAM**2 ) )` (DEB =
conveyance; so this is the discharge squared over the mean of the squared conveyances; from memory, that is
the form of HEC-RAS's harmonic-mean friction slope option, UNVERIFIED here).

**An upstream-only option exists, added for bed load.** `permat.f90` lines 657-661:
`if (decentrement) then JAVAM = sign(Q(J)**2, Q(J)) / ( DEBAM**2 )`. Keyword `DECENTREMENT` / `UNCENTERED SCHEME`
(`mascaret.dico` line 536, default NO). The COURLIS user manual (`numerical_parameters.tex`, "Uncentered scheme
for SARAP kernel"):

> "Traditionnally, the energy slope term $J$ in the shallow water equations was approximated by upstream and
> downstream values. This option replaces this scheme to consider only the upstream value as described below:
> $J = \frac{2}{\frac{1}{J_{downstream}}+\frac{1}{J_{upstream}}} \rightarrow J = J_{upstream}$. The use of this
> uncentered scheme with [bedload] has shown good results and seems to be less mesh-sensitive."

**Energy slope used in the transport law (COURLIS).** Two options
(`Courlis/calcul_pente_energie.f90`; `numerical_parameters.tex`, "Local slope option"):

1. From the heads: `penteJ(i) = -(charge(i) - charge(i+1)) / (Y(i) - Y(i+1))`, a one-sided (forward) drop of
   the energy line from profile `i` to profile `i+1`, the last profile copying the one before it (lines
   105-111). Before differencing, the head is made non-increasing downstream: wherever
   `charge(i) > charge(i-1)`, the routine walks upstream to the first profile `j` with head at least
   `charge(i)` and replaces the heads between by a straight line (lines 82-103). (As written, line 78 is
   `charge(i) = Zsurf(i) + Vit(i) / (2 * Gpes)`: the velocity is not squared. I report the line as it stands.)
2. `PENTE LOCALE`: the Strickler slope of the section itself,
   `penteJ(i) = Q ** 2 / (Ks ** 2 * Sm(i) ** 2 * Rh**(4/3))` (lines 58-68).

The manual on the choice, quoted in full:

> "Historically, the first method was used in COURLIS. Yet, in some cases, this option led to high bed
> instabilities caused by the hydraulics computed by MASCARET, sometimes locally perturbed. That is why the
> option PENTE LOCALE was developped. Recommendation: It is highly recommended to set PENTE LOCALE = TRUE."

There is also an option to round the slope to a given number of decimals (`round_slope_option`, lines 115-124).
Note that Meyer-Peter and Mueller in COURLIS does not use `penteJ` at all: it uses the section-mean of a
point-wise grain stress `TaE = V2 / (R * Kt*Kt * Rh13 * d50) * (Kt/Kp)**(3/2)`, that is, the local Strickler
slope (`compute_bedload.f90` lines 411-445).

**Grid for sediment.** Transport capacity `Qsed` is computed at the profiles (collocated with the flow state);
the Exner update is a finite-volume balance whose face flux is the capacity of the **upwind profile**, chosen by
the Froude number of a Roe average at the face (`compute_bedload.f90` lines 649-700: `if (Fr(i+1)<1) flux_qs =
Qsed(i+1) else flux_qs = Qsed(i+2)`; a centered flux `0.5d0*(Qsed(i+1) + Qsed(i+2))` is present but commented
out). Subcritical flow: the face takes the capacity of the section upstream of it. Control volumes can be
collocated or staggered (`fvcell`, lines 705-718). The second scheme (Ung, 2017) is the same choice by cell
(`theoretical_aspects.tex`, eq. exner-scheme).

**Reading for FluvTree.** MASCARET-COURLIS met both of our failures and resolved them in the opposite
direction from our current rule: (a) the two-section mean friction slope was replaced for bed load by the
upstream section alone, "less mesh-sensitive"; (b) the head-difference energy slope "led to high bed
instabilities" and the local (at-section) friction slope is now the recommendation. Their sediment flux at a
face is first-order upwind in capacity.

### Problem 2: face between unlike sections

No face section is built. The face flux is the capacity of the upwind profile (above).

### Problem 3: channel-floodplain water and sediment

Water: the Debord formulation divides discharge between low-flow (minor) and high-flow (major) channels.
`2_1_Engines_FD_Principles.tex`, "Debord Modelling": "the discharge in the low flow channel is equal to the
discharge in an identical single channel multiplied by a characteristic value $A$"; generalized conveyances
$D_{mg} = A D_m$ and $D_{Mg} = D_M \sqrt{1 + \frac{S_m}{S_M}(1-A^2)}$;
$A = \frac{1-A_0}{2}\cos(\frac{\pi r}{0.3}) + \frac{1+A_0}{2}$ for $r = R_M/R_m \in [0, 0.3]$ and
$A = A_0 = 0.9 (K_m/K_M)^{-1/6}$ for $r > 0.3$. With $A = 1$ it is the plain divided-channel method that
FluvTree uses. This is a ready, published correction for the momentum exchange at the channel-floodplain
interface, with one empirical constant, and it is continuous at bankfull ($A = 1$ when $R_M = 0$).
Sediment: none on the floodplain; COURLIS is main-channel only (quoted limit above).

### Problem 4: a channel that fills; cross-section change

Default (`OPTION FOR PROFILE EVOLUTION = 1`): "Evolution due to erosion is applied uniformely on all points of
the river bottom located under the free surface; Evolution due to deposition is applied horizontally (at
constant elevation)" (`prof_evol.tex`; `compute_bedload.f90` lines 757-889: deposit raises every point below
the level `Zref + Tiro`, where `Tiro` is the height whose wetted area equals the deposited area). So a deposit
fills the section from its lowest point upwards, as a level surface; nothing special happens when that level
reaches the banks, because the section is one polyline with no channel-floodplain distinction in the sediment
model. Erosion is limited by the sediment available above a non-erodible interface, point by point (lines
851-861). Option 2 moves a user-given "width of erosion" up or down uniformly. No minimum depth rule found.

### Problem 5: width evolution

None as a law. The manual says so: "COURLIS can not reproduce channel enlargement, during flood for example, as
free surface elevation and energy slope are supposed constant over the cross-section. Local shear stress is
therefore maximal at the lower point where water depth is maximal and cause excessive erosion at the lower
point and high lateral slopes" (`theoretical_aspects.tex`, "Slope stability"). The only lateral process is a
slope-stability (sediment slide) model with two user-given stability slopes, submerged and emerged
(`stabilitetalus.f90`; same section).

### Problem 6: boundary conditions

Upstream bed load: either an imposed concentration law, `Qsed(1) = CL_Sable%Conc * Vit1(1)*Sm1(1) / RhoS`, or
the capacity at a user-given "equilibrium slope" (`equilibrium_slope_option`; `compute_bedload.f90` lines
564-621). Downstream: `Qsed(NbProfil+2) = Qsed(NbProfil+1)` (zero gradient, line 647). Flow: discharge
upstream, level downstream (theory guide, "Principle" of the steady network algorithm).

### Problem 7: confluences

Flow: "the continuity equation gives the conservation of discharges at the junction, and the dynamic equation
gives the equality of the water levels" (`2_1_Engines_FD_Principles.tex`, "Treatment of junctions"), with
optional singular head losses on the branches. So equal water level, not equal energy. Sediment: not
applicable (COURLIS is single-reach).

### Problem 8: coupling

"The coupling between COURLIS and MASCARET is weak. Shallow water equations are solved independently by the
MASCARET kernel during $n$ timesteps. Hydraulics variables are used by COURLIS for solid transport
calculations and bed evolutions are given back to MASCARET after $p$ timesteps" (`theoretical_aspects.tex`,
"Coupling"). Exner is explicit in time (eq. exner-scheme). With SARAP the flow is quasi-steady.

### Problem 9: speed

Their stated bottleneck is rebuilding the stage-geometry tables ("planimetrage") after each bed change, "up to
more than 90% of the total calculation time" (`theoretical_aspects.tex`, "Vertical discretization"); remedies
are a clipping threshold on bed change before the tables are rebuilt, and closed-form updates of the tables
for the uniform-evolution option (`prof_evol.tex`, Option 2).

### Problem 10: transcritical flow

SARAP: subcritical sweep upstream, then supercritical zones re-swept downstream by bisection from critical
depth, and the jump located by comparing the impulse function $F_{imp} = Q^2/S + g S h_G$ on both sides
(`2_2_Engines_FD_Resolution.tex`, "Solving of supercritical zones", "Validity of the hydraulic jump").
`permat.f90` lines 126-131: where the iteration finds supercritical flow upstream of subcritical, the upstream
section is set to critical level. REZO: convective term multiplied by $\alpha = \max(0, 1 - F_r^2)$ (same file,
"Modifying the momentum equation").

### GAIA / SISYPHE

GAIA (successor of SISYPHE) is the 2-D and 3-D sediment module coupled to TELEMAC-2D/3D; it is not a 1-D code
and was not read in depth. Not applicable to a 1-D network model except as a 2-D check. (Sources present in the
clone under `sources/gaia`; not read.)

### Recommendation: independent check (steady flow), and a source of two ideas

- **Independent check** of our compound-channel step backwater: SARAP with the Debord parameter is GPL-3+,
  alive, and scriptable through TelApy. With COURLIS bed load on a single-thread reach it can check a
  channel-only aggradation run (Meyer-Peter and Mueller; Engelund and Hansen only as equilibrium
  concentration for suspension). It cannot check floodplain sediment or width.
- **Ideas to adapt** (GPL-3+ permits adapting code): the Debord coefficient for main-channel and floodplain
  conveyance; the upwind face flux; and their documented experience on which slope to give the transport law.
- Not a dependency: Fortran build, explicit weak coupling, single reach.

---

## 2. SRH-1D (US Bureau of Reclamation; successor of GSTAR-1D)

Sources for this section (also to be read as part of "Sources checked"):

- `https://www.usbr.gov/tsc/techreferences/computer%20software/models/srh1d/index.html` (page: v4.0.1 package,
  "Last Updated: 8/17/26", "compiled to run only within the Windows 7 64-bit operating system", no support).
- `SRH-1D Download Package V4.0.1.zip` from that page (38 MB), holding: `Manual/SRH-1D users manual 4_0
  final.pdf` (Greimann and Huang, Technical Report SRH-2018-07, January 2018, 220 PDF pages; "manual" below, with
  its printed page numbers), `Manual/Terms and Conditions for Use - SRH-1D.pdf`, `exe/SRH-1D V4.0.1.exe`,
  `exe/RVSM.dll`, ten examples. Source code of the model is not in the package (only the HEC-to-SRH translator's).
- `https://csdms.colorado.edu/wiki/Model:SRH-1D`: Fortran 90; listed under "Source code not available".
- `https://data.usbr.gov/rise/content-rise-public/rise/catalog-item/binary/SRH-1DV2%20Manual%20%2005-508.pdf`
  (SRH-1DV / VEG2D manual): downloaded, not read.
- Dead end: `curl` on the usbr.gov index page was reset; the page was read through a fetch tool and the package
  downloaded with browser headers.

| Item | Value | Source |
|---|---|---|
| Maintainer | Sedimentation and River Hydraulics Group, Technical Service Center, Reclamation (Greimann, Huang) | manual, title pages |
| Language | Fortran 90 | CSDMS page |
| Open source | No. Executable only. | package contents; CSDMS page |
| License | "Terms and Conditions for Use of SRH-1D": free to use, copy and distribute; "The Software may not be modified, abridged, decompiled, disassembled, unobfuscated, or reverse engineered." Not compatible with GPL; cannot be included or adapted. | `Terms and Conditions for Use - SRH-1D.pdf` |
| Alive | Executable dated 2018-11-09 (v4.0.1); web page updated 2026-08-17; Reclamation states it has no mandate to support it. | package; web page |
| Install | Windows executable plus DLL | package |
| Python | None found | package |

**What it solves.** Cross-section-based 1-D flow (steady standard step, subcritical and critical only; or
unsteady, including transcritical) with fractional cohesive and non-cohesive transport, bed sorting, bedrock
erosion, looped networks (manual, Sect. 1.2, p. 1).

### Problem 1: friction slope

Steady flow, state at cross sections, standard step on the energy equation solved by Newton-Raphson with a
fallback to bisection (Sect. 2.1.2, pp. 4-5). The friction loss is computed two ways and the **smaller** is
used (Sect. 2.1.1, p. 3-4; equations read from the rendered page 3):

> "The equation for friction loss is calculated in two ways:
> $h_{fa} = \sqrt{S_{f_1} S_{f_2}}\, L_{eff}$ (2.2)
> $h_{fb} = \left[\frac{2Q}{K_1 + K_2}\right]^2 L_{eff}$ (2.3)
> ... The actual friction loss used is the minimum of the two: $h_f = \min(h_{fa}, h_{fb})$ (2.4)"

So: geometric mean of the two friction slopes, or the average-conveyance slope, whichever is less. The
effective length is discharge-weighted over left overbank, main channel and right overbank:
$L_{eff} = \sum_{i=1}^{3} \Delta s_i Q_i / Q$ (2.5). Unsteady flow: two A-points and three Q-points
(staggered), with $S_{f,i} = 4 Q_i |Q_i| / (K_i + K_{i-1})^2$ (average conveyance; Sect. 2.2.2, pp. 10-11) and
the momentum flux upwinded by $w_i = \min(1, F_{r,i}^2)$ (2.45). Spacing guidance (Sect. 6.6, after Samuels,
1990): "The ratio of the area between two adjacent cross sections should be between 2/3 and 3/2" and
"Cross-sectional spacing may have to be reduced for shallow flows where the average of the friction slope
between cross sections has a large error." The manual does not discuss odd-even modes. Which slope enters the
transport formulas is not stated beyond "S = energy slope" in the formulas (Sect. 3.1.4); the output lists one
"fslope = friction slope" per cross section (Appendix D), so UNVERIFIED that it is the at-section $(Q/K)^2$.

### Problems 2 and 6: sediment routing, adaptation length, boundaries

Exner over "a control volume centered on each cross section" (Sect. 3.1.1, p. 27):

> $\varepsilon_i W_i \Delta x_i \Delta Z_{b,i} = q_{s,i} \Delta x_i \Delta t + (Q_{s,i-1} - Q_{s,i}) \Delta t$ (3.2)

"where W is the width of the cross section subject to erosion or deposition." The load at section $i$ is not
the capacity but the analytical solution of a relaxation from the section above (Sect. 3.1.1.1, p. 28):

> $C_i = C_i^* + (C_{i-1} - C_i^*) \exp\left(-\frac{V_{di} W_i \Delta x}{Q_i}\right)$ (3.4), with
> $V_e = Q^*_{tot}/(W L_{tot})$ and $V_d = Q/(W L_{tot})$ (3.5),
> $L_{tot} = f_s L_b + (1 - f_s) \frac{Q}{\alpha W w_f}$ (3.6), $L_b = b_L h$ (3.7), $f_s = \min(1, 2.5 e^{-z})$ (3.8).

Defaults: recovery factor 0.25 for deposition and 1.0 for scour, bed-load adaptation coefficient 0 (record SAT,
Appendix C). So the flux through each section is upwind-relaxed: capacity at the section itself, blended with
the load arriving from upstream. No face section is constructed.

Upstream sediment (Sect. 6.8, pp. 69-70): (1) "An equilibrium sediment load can be assumed ... The hydraulics
of the most upstream section are used in the transport equation"; (2) rating curve; (3) load-discharge table;
(4) time series. Downstream flow (Table 6.2, p. 66): junction, stage time series, discharge-stage table, weir,
or power-law rating curve; a normal-depth option is not in that table.

### Problem 3: channel and floodplain

Flow uses three sub-channels (left overbank, main channel, right overbank; Sect. 2.1.1). Sediment
concentration, load, bed layers and deposited volume are reported per sub-channel (Sect. 7.3 and Appendix D:
"concentration in each sub-channel", "cumulative volume of deposition ... in the main channel and left and
right floodplains"). The 4.0 manual names "floodplain routing" once (p. 28: "the cases of non-cohesive
sediment, floodplain routing, and cohesive sediment") but **contains no section that states the rule by which
sediment moves between main channel and floodplain**; the "Transverse dispersion coefficient" of record SAT is
"(not currently used)". The partition rule is therefore UNVERIFIED and, the code being closed, cannot be read.
One stated rule: "If floodplains are being simulated, channel adjustment in the floodplains is always assumed
to occur in the vertical direction. The width adjustment methods are only applied to the main channel"
(Sect. 5.1, p. 62).

### Problem 4: a channel that fills, limits

No channel-fill rule. User limits instead (Sect. 6.12, p. 71): "No deposition is allowed above the maximum
vertical limit and no erosion is allowed below the minimum vertical limit", with lateral limits for erosion
and for deposition (record FIW). Vertical adjustment "will move all the cross section points below the water
surface the same vertical distance" (Sect. 5.1), so a filling channel rises with whatever is wetted.

### Problem 5: width

Three mechanisms, none a rate law for banks (Chap. 5, pp. 62-63):

1. Width adjustment as a way of distributing a computed volume: "A width adjustment will move the cross
   section points below the water surface according to the local water depth ... $\Delta z_i = c h_i$ ... the
   maximum bed geometry change occurs near the bank and the thalweg elevation remains unchanged."
2. Choice between vertical and width adjustment by Chang's (1988) minimization. Quoted in full:

   > "A channel width reduction is usually associated with a decrease in energy gradient at a section, whereas
   > a channel width increase is associated with an increase in energy gradient. To determine the direction of
   > channel geometry change, the energy slope at a section ($S_{f,i}$) is compared with the weighted average
   > of its adjacent sections ($\bar S_{f,i}$), which is determined as
   > $\bar S_{f,i} = \frac{S_{f,i+1} ds_i + S_{f,i-1} ds_{i+1}}{ds_i + ds_{i+1}}$ (5.2).
   > If the energy slope $S_{f,i}$ is greater than $\bar S_{f,i}$, the channel width at this section is reduced
   > during deposition or the depth is increased during erosion. If the energy slope $S_{f,i}$ is smaller than
   > $\bar S_{f,i}$, the channel depth at this section is decreased during deposition or the width is increased
   > during erosion."

   Record SMN: `IMIN` 0 (default, none) or 1 ("minimization of energy slope"); `WFRAC` "Used to control the
   rate of widening ... Default is 0.8". Note that this rule acts to **even out the energy slope between
   neighboring sections**, which is a direct damper of a cell-to-cell alternation of width.
3. Angle of repose: at the end of each step, any segment steeper than the user's critical angle (one above
   water, one below) is relaxed, and "The material taken from the bank is added as a lateral sediment input at
   that cross section" (Sect. 5.3).

Also an imposed erosion width $W_e = a Q^b$ (5.1), for incision through reservoir deltas.

### Problem 7: confluences

Energy junctions without loss: continuity plus equality of total head between the end section of the river
above and the first section of the river below, e.g.
$BD = Z_{ie} + \frac{\beta_{ie} Q_{ie}^2}{2 g A_{ie}^2} - Z_{is} - \frac{\beta_{is} Q_{is}^2}{2 g A_{is}^2} = 0$
(2.30) (Sect. 2.1.4.2-3, pp. 7-8). The whole network (sections of all rivers, junction equations) is solved
as one Newton system (2.16). Sediment at junctions: not described in the theory chapters; UNVERIFIED.

### Problem 8: coupling

Uncoupled: flow, then sediment, with `NTSEDF` sediment steps per flow computation and an implicit factor
`THETA` (default 1) in the sediment solution (record YST). Time step user-given: "It is recommended that the
time step be decreased until further decreases no longer significant affect the final answer" (Sect. 6.1).

### Problem 10

Steady: "only subcritical and critical flow profiles are calculated"; a supercritical trial depth "is set to
either critical depth or normal depth, depending upon the input given by the user" (Sect. 2.1, 2.1.2).
Unsteady option 3 is shock capturing.

### Recommendation: none as code; two ideas

Closed source, Windows only, terms forbid modification: not a dependency, not a source to adapt. It could
serve as an independent check only by hand (Windows executable, text input), with no Python interface. Ideas
worth having: the minimum of two friction-loss estimates; the non-equilibrium adaptation length (3.4-3.8) as
an upwind relaxation of the load; Chang's rule (5.2) as a width rule that drives neighboring energy slopes
together.

---

## 3. GSTARS family (GSTARS 2.1, GSTARS3: Yang and Simoes, Reclamation; BRI-STARS: Molinas, FHWA)

**Manuals not obtained.** The GSTARS 2.1 manual (Yang and Simoes, 2000, NTIS PB2002100726) and the GSTARS3
manual (Yang and Simoes, 2002) could not be downloaded: the NTIS record
(`https://ntrl.ntis.gov/NTRL/dashboard/searchResults/titleDetail/PB2002100726.xhtml`) exposes no file; guessed
usbr.gov GSTARS pages return 404; the USGS record of Simoes and Yang (2008, Int. J. Sediment Research, "GSTARS
computer models and their applications, part I") returned 403; the Internet Archive was offline on 2026-11-28.
What I read instead is the manual of the sibling code that shares the same stream-tube and minimization
component: **Molinas, A. (2000), User's Manual for BRI-STARS (BRidge Stream Tube model for Alluvial River
Simulation), FHWA-RD-99-190**, 240 pages, scanned with OCR,
`https://rosap.ntl.bts.gov/view/dot/50262/dot_50262_DS1.pdf` (direct `curl` gives 403; obtained through a
fetch tool). Statements below are from that manual, by printed page, and apply to GSTARS only as far as the
two share the component; anything said about GSTARS itself is marked UNVERIFIED.

| Item | Value | Source |
|---|---|---|
| Open source | UNVERIFIED for GSTARS (search results say GSTARS 2.1 and GSTARS3 were "available for free download"; I found no live download and no source). BRI-STARS: distributed as software by FHWA and Hydrau-Tech; source not found. | search results; BRI-STARS manual, Foreword |
| License | Not found | |
| Alive | No evidence of maintenance. Reclamation's current 1-D code is SRH-1D, whose page descends from "GSTAR-1D". | usbr.gov SRH-1D page; search result (archived 2009 page) |
| Python | None found | |

### Flow (problems 1, 10)

Quasi-steady: "Water discharge hydrographs are approximated by bursts of constant discharges ... The basic
approach is to solve the energy equation based on the standard-step method. The momentum equation is used when
and where there is a change from supercritical to subcritical flow conditions involving the possibility of
having hydraulic jumps" (Sect. 2.3.1, p. 32). The manual refers to Molinas (1983a) and Molinas and Yang (1985)
for details; **the friction-slope averaging between sections is not stated in this manual** (searched for
"friction loss", "conveyance", "average"). UNVERIFIED for GSTARS.

### Stream tubes (problems 2, 3)

"the total discharge carried through the channel is distributed equally among the preselected number of
stream tubes. Along each stream tube, the water discharge remains constant. No lateral inflow into individual
stream tubes from neighboring tubes is allowed ... water surface elevation across the channel should remain
constant ... lateral stream tube locations correspond to equal channel conveyances" (Sect. 2.3.2, pp. 32-33).
Sediment is routed in each tube separately, and tube boundaries are recomputed each step. There is no
channel-floodplain exchange of sediment: tubes do not exchange. With one tube the model is 1-D.

Sediment continuity in a tube (Sect. 2.3.3, p. 33), with the storage width smoothed over three stations:

> $\eta \frac{\partial A_d}{\partial t} = \frac{\eta (2P_i + P_{i+1} + P_{i-1})}{4} \frac{\Delta Z_i}{\Delta t}$ (17),
> $\frac{dQ_s}{dx} = \frac{Q_{s,i} - Q_{s,i-1}}{(\Delta x_i + \Delta x_{i-1})/2}$ (18),
> $\Delta Z_i = \frac{8 \Delta t (Q_{s,i-1} - Q_{s,i})}{\eta (2P_i + P_{i-1} + P_{i+1})(\Delta x_i + \Delta x_{i-1})}$ (19)

(read from OCR text; subscripts as best legible). The flux difference is upwind (station $i$ minus station
$i-1$, capacities at stations), and the wetted perimeter that receives the deposit is a 1-2-1 weighted mean of
three stations. That weighting is a built-in smoother of section-to-section alternation.

### Width (problem 5): minimization of total stream power

Chapter 3 (pp. 39-41), quoted:

> "The Minimum Stream Power Theory (Chang, 1980b) states that: For all alluvial channels, the necessary and
> sufficient condition of equilibrium occurs when the stream power per unit length of channel, $\gamma Q S$, is a
> minimum subject to given constraints. Hence, an alluvial channel with water discharge $Q$ and sediment load
> $Q_s$ as independent variables, tends to establish its width, depth, and slope such that $\gamma Q S$ is a
> minimum."

> "To extend the minimization procedure to channel reaches experiencing gradually varied flows, stream power
> ($\gamma Q S$) should be integrated along the channel ... This expression can be discretized as (Chang, 1982a):
> $\Phi_T = \sum_{i=1}^{N} \gamma \left(\frac{Q_i S_i + Q_{i+1} S_{i+1}}{2}\right) \Delta x_i$ (25)"

> "At a given time step, if alteration of the channel widths results in lower total stream power than raising
> or lowering of the channel, channel adjustments are progressed in the lateral direction. For the opposite
> case, the adjustments are made in the vertical direction."

> "The amount of channel width adjustment during a time step is determined by the sediment continuity equation
> (Eq. (19)). However, for channel widening or narrowing computations, the wetted perimeter P in Eq. (19) is
> replaced by the hydraulic radius R ... The amount of sediment eroded from the banks from a given reach is
> added into the sediment loads entering that reach in sediment-routing computations."

So the theory does not supply a bank erosion rate. It supplies a **direction**: the volume that Exner gives at
a section is put either on the bed or on the banks, whichever lowers the reach's total stream power more, and
the volume itself is unchanged. Geological or man-made limits on widening and deepening are constraints on the
choice (p. 41). The minimization is run every so many time steps to save time (Chap. 9).

### Recommendation: none as code; the idea is a different closure from ours

No source, no license, no maintained distribution found. The width rule is an extremal hypothesis, not a
mechanistic bank law (FluvTree's is `db/dt = W - N` from bank stress and bed-load delivery), so it is not a
check on ours; it is an alternative closure that needs no bank coefficients, at the cost of an optimization
over the reach.

---

## 4. BASEMENT (VAW, ETH Zurich): BASEchain 1-D

Sources (part of "Sources checked"):

- `https://basement.ethz.ch/` and `/download/documentation.html` (navigation needs JavaScript; dead end for
  links), `/download/documentation/docu3.html` (links to the file server).
- File server listing `http://people.ee.ethz.ch/~basement/baseweb/download/documentation/` (manuals for
  v2.8.2, v3.2.0, v4.0.2, v4.1.0, v4.2.0; `BMdoc_System_Manual_v4-3-0.pdf` dated 2026-09-30).
- Read: `BMdoc_Intro_and_Installation_v4-2-0.pdf` (EULA, features, release notes) and
  `BMdoc_Reference_Manual_BASEMD_v4-2-0.pdf` ("RM" below, printed page numbers). Downloaded, not read:
  `BMdoc_Reference_Manual_v2-8-2.pdf`, `BMdoc_Intro_and_Installation_v2-8-2.pdf`.

| Item | Value | Source |
|---|---|---|
| Maintainer | Laboratory of Hydraulics, Hydrology and Glaciology (VAW), ETH Zurich | Intro, Sect. 1.1 |
| Open source | No. "BASEMENT version 4 is a freeware simulation tool"; binaries only. | Intro, Sect. 1.1, 2.1.2.1 |
| License | End-User License Agreement: "free-of-charge, single, non-exclusive ... non-transferable, non-sublicensable right to install, execute and display the SOFTWARE ... for commercial and non-commercial purposes"; "You may not distribute or assign the SOFTWARE"; "You may not reproduce, modify or adapt the SOFTWARE". Not compatible with GPL; cannot be a dependency that we ship, nor a source to adapt. | Intro, EULA Sects. 1 and 5 |
| Alive | Yes: v4.2.0 manuals 2025-10-30; a v4.3.0 system manual 2026-09-30 | file server listing |
| Install | Installer for Windows and Linux; GUI or batch mode | Intro, Sect. 2.1 |
| Python | No API found. Runs in batch from a `model.json`; results in HDF5, so it can be driven by scripts that write JSON and read HDF5. | Intro, Sects. 2.1, 3.2 |

**What it solves.** In v4 the 1-D code BASEchain lives in module BASEMD (the former v2.8.2). 1-D Saint-Venant
in conservative variables (A, Q), finite volumes, Riemann solvers (Roe, HLL, upwind), explicit Euler, plus an
implicit option; Hirano-Exner bed load with many formulas, among them MPM and Engelund and Hansen; suspended
load (Intro, Sect. 5.1.1).

### Problem 1: friction slope and the grid

Cross sections are the cell centers ("elements"); edges lie midway between cross sections (RM, Sect. 2.2.2.4,
p. 66). The friction source term is purely local to the cross section (RM, Sect. 2.2.2.3.2, p. 61):

> "The friction source term: $Fr = g A_{red} S_f$ is simply calculated with the local values:
> $\int_{x_{iL}}^{x_{iR}} g A_{red} S_{f,i}\, dx \approx g A_{red,i} S_{f,i} \Delta x_i$ (2.23) and
> $S_{f,i} = \frac{Q_i^t |Q_i^t|}{(K_i^t)^2}$ (2.24)"

made semi-implicit in Q for cells that were dry (2.25, 2.26). The water-surface gradient term is a centered
difference over two cells, $g A_{red,i} \frac{z_{S,i+1} - z_{S,i-1}}{x_{i+1} - x_{i-1}}$ (2.21). There is no
averaging of friction slope between sections because there is no reach-wise energy equation: it is a
finite-volume momentum balance.

**They met the odd-even problem in the bed load and say so** (RM, Sect. 2.3.2.2.6 "Interpolation", p. 118,
quoted in full):

> "the total bed load fluxes over the edges ... are needed, but the data for the computation of bed load are
> available only in the cross sections. For this reason the values on the edges are interpolated from the
> values calculated for the cross sections, depending on a weight choice of the user ($\theta$):
> $\Phi_{B,iL} = (\theta) Q_{B,i-1} + (1 - \theta) Q_{B,i}$ (2.180).
> If all values for the computation of $Q_B$ by a bed load formula are taken from the cross section, the
> results of sediment transport tend to generate jags, as some effects of discretisation accumulate instead of
> being counterbalanced. For this reason it has been preferred not to take all values from the same location.
> The local discharge Q is substituted by a mean discharge for the edge, computed with the discharges in the
> upstream and downstream elements of the edge. This means that the bed load in a cross section will be
> calculated twice with different values of Q."

So their remedy for "jags" is (a) a user weight between upwind ($\theta = 1$) and centered ($\theta = 0.5$)
capacities, and (b) mixing locations: section geometry with edge discharge.

### Problems 2 to 4: sections, floodplain, filling

A cross section may be "simple or composed by a main channel and flood plains", with conveyance "calculated
separately for each part of the cross section. The total conveyance results by summation" (RM, Sect.
2.2.2.3.3, p. 62): the divided-channel method, adopted there because a single hydraulic radius jumps when a
flat zone is wetted. Internal levees: "the regions out of the main channel are considered only when the water
level exceeds the top level of the levees. When the whole main channel is full and the wetted area increases,
the water surface elevation remains constant until the flood plains are 'filled'" (Sect. 2.2.2.3.4, p. 65);
the stated reason is bed load: otherwise "part of the shear stress is lost".

Sediment partition (RM, Sect. 2.3.2.2.4, pp. 113-114): Exner gives an area change per cell,
$\Delta A_{Sed}$ (2.168), and "The erosion or deposition is distributed over the wetted part of the cross
section. If a bed bottom is defined the deposition height is equal and constant for all wetted slices",
$\Delta z_B = \Delta A_{Sed} / (\frac{b_r}{2} + \frac{b_l}{2} + \sum b_i)$ (2.169). The rule that separates
channel from floodplain:

> "As the sediments transported by bed load can be deposed only on the bed bottom, whilst the sediments
> transported by suspended load can be deposed on the whole wetted section, two separate values of
> $\Delta A_{Sed}$ and $\Delta z_B$ are calculated for the two processes".

So: bed load to the channel bed only, suspended load over everything wetted (subject to a
`wetting_fraction`, Sect. 2.3.2.1.1). No exchange term between channel and floodplain stores, no rule for a
channel that fills (the bed simply rises uniformly), no minimum depth found.

### Problem 5: width

None in 1-D. BASEchain has only a longitudinal gravitational collapse between cross sections steeper than a
critical angle (RM, Sect. 1.2.3.1.3, p. 29). Bank collapse and widening by critical failure angles exist in the
2-D model only (Sect. 1.2.3.2.5).

### Problem 6: boundaries

Upstream bed load (RM, Sect. 1.2.3.6.1, p. 41): `sediment_discharge` (hydrograph of bed load);
`transport_capacity` ("the sediment inflow is calculated ... by calculating the equilibrium transport
capacity"); `IOUp`: "grants a constant bed level at the inflow. The same amount of sediment leaving the first
computational cell in flow direction enters the cell from the upstream bound." Downstream: only `IODown`,
"all sediment entering the last computational cell will leave the cell". "If no boundary condition is defined,
a wall is assumed at the boundary and sediment transport will not occur." Flow: discharge hydrograph in;
weir, gate, stage hydrograph, h-Q relation or zero gradient out (Sect. 1.1.1.5; Intro 5.1.1.3).

### Problems 7 to 10

Confluences in BASEchain: not found in the theory part of the v4.2 reference manual (search for "junction",
"confluence", "bifurcation": no hits); UNVERIFIED. Coupling: "Uncoupled asynchronous solution procedure
consisting of sequential steps" (RM, Fig. 2.65, p. 133); explicit Euler with the hydraulic CFL step also for
bed load, because "its definitive determination is not obvious. Therefore the global time steps have been
adopted based on the hydrodynamic condition" (Sect. 2.4.2.2). Speed: an implicit $\theta$-method with
Newton-Raphson for the hydraulics exists precisely for long morphological runs: "With the explicit solution of
the hydraulics the needed simulation time becomes very large ... The implicit method is needed to avoid this
problem, allowing much larger time steps"; "the recommended value of $\theta$ is between 0.5 and 1" and the
last step's values start the iteration, so a long step may fail to converge (Sect. 2.4.3, pp. 134-135).
Transcritical flow: handled by the Riemann solvers (shock capturing).

### Recommendation: independent check only

Freeware, closed, redistribution and adaptation forbidden: not a dependency, not a source. It installs on
Linux and runs in batch, so a 100-km single-thread reach with MPM or Engelund and Hansen and a floodplain in
the conveyance is a feasible independent check of flow and channel-bed evolution (not of floodplain stores,
not of width). The two documented remedies for "jags" are worth weighing against our face-section rule.

---

## 5. MAST-1D (Lauer, Viparelli, De Rego): found during the search; the nearest relative of our design

Not on the assigned list. It is the one code found that has, in 1-D, what FluvTree is building: a channel
store and a floodplain store per node, exchange between them by bank erosion and by narrowing, overbank
deposition, an evolving channel width, and a step backwater with channel and floodplain conveyance.

Sources (part of "Sources checked"):

- `https://github.com/MAST-1D/MAST-1D-2.0`, cloned at commit 08e65d54ba5fd42aa34471393676b8b14f30a779
  (2022-01-21). Read: `README.rst`, `READ_ME.txt`, `UserGuide/ModelDescription_vK16.pdf` (De Rego, March 2018,
  39 pages; "MD" below, with its printed page and equation numbers), `MAST_1D/clsReach.py` (backwater).
  Present, not read: `UserGuide/MAST_1D_User_Guide_vK16.docx`, the other `cls*.py`.
- `https://github.com/csdms-contrib/MAST-1D---Sand-Mud---Minnesota-River-main`, cloned at commit
  92ffa8f4770451f17e54ad705bcab31089c5e179 (2026-02-09): `README.md`, `LICENSE` (MIT), `CITATION.cff`,
  six `.xlsm` workbooks with VBA macros (not opened).
- `https://csdms.colorado.edu/wiki/Model:MAST-1D_sand_and_mud` (through search summary only).

| Item | Gravel version (MAST-1D-2.0) | Sand and mud version (Minnesota River) |
|---|---|---|
| Maintainer | Wes Lauer (per the other repository's README); description by Kathryn De Rego | Enrica Viparelli |
| Language | Python (about 10,600 lines in `MAST_1D/`) | VBA in Excel workbooks |
| License | **No license file and no license statement found in the repository.** Without one, the code cannot be adapted or redistributed; permission would have to be asked. | MIT (`LICENSE`); compatible with GPL-3.0-or-later |
| Alive | Last commit 2022-01-21 | Release 1.0.0 dated 2026-02-09 |
| Install | Clone and run scripts; no packaging | Excel |
| Python | It is Python | No |
| Papers | Lauer and Parker (2008a, b, c); Lauer, Viparelli and Piegay (2016, Adv. Water Resour. 93); De Rego, Lauer, Eaton and Hassan (2020, ESPL 45) | Viparelli et al. (2013); Viparelli and Eke (2021, GRL 48) |

(Paper citations as listed in the sand-and-mud `README.md`; the papers themselves were not read.)

### Problem 1: friction slope

Standard step, subcritical, "adapted from that used in the HEC-RAS model" (MD, Sect. 3.1, p. 8). Between two
nodes the energy slope is the average-conveyance form:

> "The energy slope ($S_f$) is assumed to be constant between the two nodes and is defined as:
> $S_f = \left(\frac{Q_1 + Q_2}{K_{c,1} + K_{f,1} + K_{c,2} + K_{f,2}}\right)^2$ (3.8)"

(source: `clsReach.py` line 761, `Sf = ((Q1 + Q2) / (KC1 + KF1 + KC2 + KF2)) ** 2`). The friction slope that the
transport law then uses is the **node's own**: $S_f = (Q/(K_c + K_f))^2$ (3.13) (`clsReach.py` line 874,
`Sf = (Q2 / (KC2 + KF2)) ** 2`). So: reach-mean conveyance for the water surface, local slope for the stress,
the same split as COURLIS's recommended setting.

### Problems 2 and 3: transport and the channel-floodplain partition

Sediment is routed node by node downstream; "the outgoing sediment load in the upstream node ... is a function
of the sediment transport capacity of the active layer reservoir and the depositional properties of the
floodplain" (MD, p. 4): capacity at the node, upwind in the balance, no face section. Exner over channel width
only: $\frac{\Delta z}{\Delta t} = \frac{1}{B_c (1 - \lambda)} \frac{\sum (I_{m,AL,i} + Q_{s,f}) - Q_s}{\Delta x}$
(3.59).

Overbank deposition of wash load: $d_w = F C Q_f / B_f$ (3.26), with $C = q_{w,in}/Q_c$ (3.27), where "F is the
floodplain number" (Lauer and Parker, 2008a), a trapping fraction. Overbank deposition of bed material uses a
Rouse profile, the same construction as AW's arrival rule:

> "To determine the amount of sediment that deposits on the floodplain, the proportion of total suspended
> sediment that is transported overbank must be calculated. To do so, a Rouse profile is created. We assume
> that sediment in the bottom 5% of the profile travels as bedload."
> $q_{s,o,i} = \int_{(L_F - L_{AL})/y}^{1} \left[\frac{0.05(1 - z)}{0.95 z}\right]^Z dz$ (3.35), $Z = v_{b,i}/(\kappa u_*)$ (3.34),
> $C_i = q_{s,i,in}\, \alpha_{FS} P_o / Q_c$ (3.37), $d_i = F_{bed} C_i Q_f / B_f$ (3.38)

(MD, Sect. 3.2.3, pp. 15-17; the integrand's exponent is as I read the extracted text). Note the base of the
profile at 0.05 of the depth, the value FluvTree also uses. Sediment returns from floodplain to channel only
by bank erosion; there is no load carried on the floodplain itself.

### Problem 4: a channel that fills

Avulsion, as a rule on the state (MD, Sect. 3.5.2, pp. 28-30):

> "In MAST-1D, avulsion is triggered in model nodes experiencing high levels of aggradation where the bed
> elevation approaches that of the floodplain ... When the floodplain height ($L_f$) dips below a user-defined
> threshold value, the bed elevation lowers by a spacing constant ($L_{av}$): $z_{new} = z_{old} - L_{av}$ (3.83)"

with the abandoned channel's active layer and substrate passed to the floodplain store and floodplain material
mixed into the new channel's active layer, so that mass is conserved (3.84 to 3.87). This is a worked,
mass-conserving alternative to our notch ("a channel that fills is acceptable; it stands in for avulsion").
A minimum width $B_{min}$ bounds narrowing (3.47).

### Problem 5: width

$B_c = B_{c,0} + \left(\frac{N}{\Delta t} + \frac{E}{\Delta t}\right) \Delta t$ (3.74), with $N$ negative: the
same form as our `db/dt = W - N`.

Widening (MD, Sect. 3.3.1, pp. 18-19) starts when the supply-normalized unit transport rate of the coarse
tail exceeds a user threshold, and its rate is set by the capacity to carry away the coarse bank material:

> $\frac{E}{\Delta t} = 0$ for $q_{sC,max} \le q_{s,cr}$; $\frac{E}{\Delta t} = \frac{q_{sC,FP}}{L_F f_{C,FP}}$ for $q_{sC,max} > q_{s,cr}$ (3.46)

where $q_{sC,FP}$ is the part of the near-bank coarse transport that moves floodplain material (3.44, 3.45) and
$L_F$ the floodplain (bank) height. "There is currently no straightforward way to determine the threshold unit
transport rate $q_{s,cr}$, and for now it is a user-defined constant."

Narrowing (Sect. 3.3.2, pp. 19-20) is vegetation encroachment at low flow:

> $\frac{N}{\Delta t} = -\alpha_n (B_c - B_{min})$ for $\tau < \tau_r$; $0$ for $\tau \ge \tau_r$ (3.47)

Both transfers carry sediment: bank erosion moves floodplain bed material into the active layer and floodplain
wash load into the load (3.53, 3.54); narrowing moves a point bar of height $L_{PB}$, made of active-layer and
load material, into the floodplain (3.56 to 3.58). "When they are equal, there is migration but no net change
in width." Compare FluvTree: widening by excess bank stress, narrowing by bed-load delivery to the banks,
exchange by `Xi`. MAST-1D's widening is transport-limited (divide a flux by bank height), ours is
detachment-limited with a coefficient `k_w`; MAST-1D's widening and FluvTree's narrowing both divide a
sediment flux by the bank height.

### Problems 6 to 10

Upstream: feed as a set proportion of capacity, $Q_{s,i,in} = C_{f,b} Q_{s,i,cap}$ (4.1), with capacity from
"the initial geometric and sediment conditions" (a capacity rating curve). Downstream: imposed water surface,
or normal depth by Manning (4.3) (MD, Sect. 4.1). Single reach: no confluences. Coupling: explicit and
sequential (hydraulics for the whole reach, then nodes in downstream order; MD, Sect. 2). Speed: a flow
duration curve in place of a hydrograph, all fluxes duration-averaged, "more numerically stable and allows
MAST-1D to run much faster" (MD, p. 6). Subcritical only.

### Recommendation: read first; independent check; ask about the license

MAST-1D-2.0 is Python and runs a channel, a floodplain and an evolving width on a single-thread reach of "10s
to 100s km": it is the best candidate found for an **independent check** of the whole evolving-channel model,
and its governing equations (3.26 to 3.87) are the closest published statement of our problems 3, 4 and 5.
Its lack of a license bars adapting its source into FluvTree until Lauer grants one; running it unmodified
beside FluvTree for comparison needs no redistribution. The sand version's MIT license is compatible, but it
is VBA.

---

## 6. The remaining codes, briefly

### CONCEPTS (Langendoen, USDA-ARS National Sedimentation Laboratory)

Sources: `https://www.ars.usda.gov/Research/docs.htm?docid=5458` (page last modified 2020-03-09; offers
`concepts.exe`, the manual, sample data; no license or source stated);
`https://www.ars.usda.gov/ARSUserFiles/60600505/AGNPS/Concepts/Doc/manual.pdf` (Langendoen, "CONCEPTS:
Stream Corridor Version 1.1" by the PDF's own title, 180 pages; read by text extraction; page numbers printed).

Closed (Windows executable); license not stated; no Python. 1-D unsteady flow (dynamic or diffusion wave,
generalized Preissmann scheme, double sweep), 13 size classes, non-equilibrium total load, and a physically
based bank model. Of use to us:

- Problem 1. Preissmann box with a space weight $\psi$: friction enters as
  $\psi (S_f)_{j+1} + (1 - \psi)(S_f)_j$ (coefficient (1.28f), p. 26): a weighted arithmetic mean of the two
  sections' friction slopes.
- Problem 3. Section split into left floodplain, left bank, bed, right bank, right floodplain, each with its own
  roughness and conveyance (pp. 19-22). Bed change is confined to the bed: "CONCEPTS shifts the bed profile up
  and down parallel to the original bed profile without changing the bank profile" (p. 47). No floodplain
  sediment store was found.
- Problem 5 (pp. 51-66; "Limits of Application", p. 2: "linear lateral-erosion rate of the bank toe based on
  excess shear stress; slab or planar type of bank failure"). Fluvial erosion: "$E = K(\tau - \tau_e)$ (3.1)
  where E is entrainment rate and K is erosion-rate coefficient. The lateral erosion distance over a simulation
  time step $\Delta t$ is then $E \Delta t$", with $K = 0.1 \times 10^{-6} \tau_c^{-0.5}$ (3.2; Hanson and
  Simon, 2001). The bank stress is a section-partitioned stress, "$\tau_j = \gamma R_j S_f$ (3.10) ... $R_j$ is
  hydraulic radius of the flow-subsection affected by soil layer j ... The line dividing the bed and bank
  flow-subsections is assumed to bisect the average bank angle and the average near-bank bed angle" (p. 62).
  Eroded bank material "is ... added as lateral sediment inflow into the channel", $q_{sk} = \beta_{kb} V_w /
  \Delta t$ (3.11). Then mass wasting by a factor of safety (planar and cantilever failures). There is no
  accretion (narrowing) law.

This is the same widening form as FluvTree's `W` (excess bank stress times a coefficient), with a published
calibration of the coefficient against the critical stress for cohesive banks, and a geometric rule for the
bank's share of the stress in place of our `1/(1 + epsilon)`. Recommendation: source of the bank-stress
partition and of `K` values; not usable as code.

### iRIC (Nays2DH and others)

Sources: GitHub organizations `i-RIC` and `iRICsolvers` (listed with `gh api`, 2026-11-28);
`https://github.com/iRICsolvers/v4_Nays2DH` cloned at 0cc4087c427b8df6a8aa70b528bb1fa47248ea5a (2026-11-17):
`LICENSE` (MIT, "Copyright (c) 2022 iRICsolvers"), `install/definition.xml`.

Nays2DH is 2-D (Fortran, MIT, compatible with GPL-3.0-or-later, alive). Its bank erosion is an option of the
2-D solver ("+Bank erosion", "+Slope collapse model", "Tangent value of the critical angle of repose of the
bed material": `definition.xml` lines 133, 150, 680-730): angle-of-repose collapse on a moving grid, not a 1-D
width law. No 1-D Nays solver ("Nays1D") was found in either organization or by repository search; UNVERIFIED
whether one is distributed only inside the iRIC installer. Python: `v4_NaysMini` is a Python solver in the
same organization (not read). Recommendation: none for the 1-D model; a possible 2-D check of width.

### CCHE1D (NCCHE, University of Mississippi; Wu and Vieira)

Sources: `https://www.ncche.olemiss.edu/?p=720` (through a fetch tool): "one-dimensional unsteady flows and
sediment transport in dendritic channel networks", "non-equilibrium transport of non-uniform sediment
mixtures", "available for testing and use free of charge", "these versions are no longer supported"; the
download link is a placeholder. Dead end: `https://webspace.clarkson.edu/~wwu/CCHE1D.html` (certificate chain
could not be verified; not read). The technical manual (Wu and Vieira, 2002, NCCHE-TR-2002-1) was **not
obtained**, so its treatment of friction slope, of the floodplain, and its bank erosion are UNVERIFIED and
not reported. Closed, unsupported: none.

### FLUVIAL-12 (Chang)

**Not obtained**: no manual or distribution was found in the searches run. Its width-adjustment principle
(minimum stream power, equal power expenditure along the reach) is reported here only as it is restated by
its users: SRH-1D Sect. 5.2 and BRI-STARS Chap. 3, both quoted above, cite Chang (1979 to 1988). Anything
further would be from memory; UNVERIFIED. None.

### RVR Meander

Source: `https://github.com/oberguiuc/rvrmeander` (license file and README read through `gh api`; last push
2024-05-10). University of Illinois/NCSA Open Source License (permissive; the FSF lists NCSA as
GPL-compatible, a statement from memory, UNVERIFIED here). C++ engine with a Windows GUI, built by hand. It is
a planform migration model (centerline migration from near-bank excess velocity or bank erosion), not a 1-D
long-profile morphodynamic model; not read further. None for our problems.

### SWMM

Sources: `gh api repos/USEPA/Stormwater-Management-Model` (C, no license file detected, last push
2025-05-01); `pyswmm/pyswmm` (BSD-2-Clause, alive). Described by its repository as a "Dynamic
hydrology-hydraulic water quality simulation model for stormwater, wastewater, and combined sewer collection
systems". It has a Python wrapper and a dynamic-wave 1-D network solver, but no mobile bed, so it could check
flow on a network only. Its treatment of the items above was not read. None.

### sedFlow (Heimann, Rickenmann, Turowski; WSL)

Source: `https://www.wsl.ch/en/services-produkte/sedflow-modelling-tool/` (through a fetch tool);
`sedFlow-Manual_v1.00.pdf` downloaded (6 pages, not read). Open source (language not confirmed; the page
offers "Source code v1.00" together with the texts of GPL version 3 and GFDL 1.3; whether "or later"
applies is UNVERIFIED), v1.00 of about 2015, no later release found. 1-D fractional bed load for steep
streams, with hydraulics by "Spatially uniform discharge (considering the effects of ponding)" or "Kinematic
wave routing (implicit and explicit version)": no backwater solve, rectangular channel, no floodplain, no
width change (UNVERIFIED beyond the page). Built for speed ("fast calculations for modelling entire
catchments"). None for the backwater model; a possible check of gravel bed evolution at normal flow.

### Iber, HydroSed and others

Not examined. Iber is a 2-D code; it was not opened in this session. No claim is made.

---

## 7. Across the codes: the four problems that matter most

**Problem 1, friction slope.** Every reach-wise energy solver read here averages two sections, and no two
choose the same mean:

| Code | Water surface (between sections 1 and 2) | Slope given to the transport law | Sediment flux between cells |
|---|---|---|---|
| MASCARET SARAP | harmonic mean of $J_1$, $J_2$; option: upstream section only | (COURLIS) head difference, monotonized; or local Strickler slope, "highly recommended" | capacity of the upwind section |
| SRH-1D steady | $\min(\sqrt{S_{f1} S_{f2}},\ (2Q/(K_1 + K_2))^2)$ | "energy slope" (location not stated) | capacity at the section, relaxed from the load arriving (adaptation length) |
| MAST-1D | $((Q_1 + Q_2)/(K_1 + K_2))^2$ | the node's own $(Q/K)^2$ | capacity at the node, upwind |
| BASEMENT | finite volume; friction local to the cell, $Q|Q|/K^2$ | at the cross section | $\theta Q_{B,i-1} + (1 - \theta) Q_{B,i}$, with the edge's mean discharge |
| CONCEPTS | $\psi S_{f,j+1} + (1 - \psi) S_{f,j}$ (Preissmann) | section friction slope | non-equilibrium total load |
| BRI-STARS / GSTARS | not stated in the manual read | not stated | upwind, storage perimeter weighted 1-2-1 over three stations |

Of the three whose documents state where the transport slope is taken (COURLIS, MAST-1D, BASEMENT), none
recommends the drop of the energy line. COURLIS
did so first and moved away from it because of "high bed instabilities". Three of them state a remedy for
grid-scale noise in the bed: COURLIS (local slope; upstream-only friction slope, "less mesh-sensitive"),
BASEMENT ("jags"; weighted edge flux and edge-mean discharge), BRI-STARS (1-2-1 storage weight). SRH-1D's
optional width rule (5.2) compares a section's energy slope with the mean of its neighbors', which acts on
exactly the wide-narrow alternation. That damping in each case comes from upwinding or from a three-point
stencil is my reading, not a statement of the manuals.

**Problem 3, channel-floodplain sediment.** Only MAST-1D has two stores with exchange: overbank deposition by
a trapping fraction ("floodplain number") times overbank concentration, the bed-material share above the
banks from a Rouse profile with its base at 5 % of the depth; return only by bank erosion. BASEMENT: bed load
to the channel bed only, suspended load to all that is wet. SRH-1D routes per sub-channel by a rule its
manual does not state. COURLIS, CONCEPTS, GSTARS: channel only.

**Problem 4, a channel that fills.** MAST-1D: an avulsion rule (bed drops by a set height when the bank height
falls below a threshold, with the stores swapped so that mass is conserved). COURLIS: level filling of the
section from its lowest point. SRH-1D: user limits on deposition elevation. BASEMENT: levee logic for the
water level, none for the bed. No code read here states a minimum channel depth.

**Problem 5, width in 1-D.** Three families: (a) rate laws: CONCEPTS, $E = K(\tau - \tau_e)$ on a
partitioned bank stress plus mass failure, no narrowing; MAST-1D, widening transport-limited over the bank
height, narrowing by vegetation at low flow towards $B_{min}$; (b) extremal choice of where Exner's volume
goes: GSTARS and BRI-STARS (minimum total stream power), SRH-1D (compare energy slope with neighbors, after
Chang); (c) geometry only: angle of repose (SRH-1D, COURLIS, BASEMENT 2-D, Nays2DH).

## 8. Recommendations in one table

| Code | Open, license | Role for FluvTree |
|---|---|---|
| MASCARET + COURLIS | GPL-3.0-or-later | Independent check of compound-channel backwater (Debord) and of channel-only bed evolution, scriptable through TelApy; ideas: Debord coefficient, their slope experience |
| MAST-1D-2.0 | open on GitHub, **no license** | Independent check of channel + floodplain + width on a single-thread reach; closest theory; ask Lauer for a license before adapting anything |
| MAST-1D sand and mud | MIT (VBA) | Reference for the sand-bed formulation (Viparelli and Eke, 2021) |
| BASEMENT | closed freeware, no adaptation | Independent check by batch runs (Linux); ideas on "jags" |
| SRH-1D | closed, Windows, no modification | Ideas only (friction-loss minimum, adaptation length, Chang's rule) |
| CONCEPTS | closed | Ideas: bank-stress partition, `K` against critical stress |
| GSTARS, BRI-STARS, FLUVIAL-12 | not available in usable form | Ideas only (extremal width closure) |
| Nays2DH | MIT | Possible 2-D check; not for the 1-D model |
| sedFlow | GPL (version 3 text supplied) | Possible gravel check at normal flow |
| CCHE1D, RVR Meander, SWMM, Iber | various | None |

No code found can serve as a **dependency** for the coupled, implicit channel-floodplain-width solve: the open
ones are either Fortran with explicit weak coupling and no floodplain sediment (MASCARET-COURLIS) or
unlicensed (MAST-1D).

## 9. What was not done

- GSTARS 2.1 and GSTARS3 manuals, the CCHE1D technical manual, and FLUVIAL-12: not obtained.
- No code was run. The statements that TelApy can drive a coupled MASCARET-COURLIS run and that BASEMENT can
  run a 100-km reach in batch rest on the documentation and source listing, not on a test.
- MAST-1D: only the model description and the backwater routine were read, not `clsNode.py` (where the
  exchanges are coded); the papers (Lauer and Parker, 2008; Lauer et al., 2016; De Rego et al., 2020;
  Viparelli and Eke, 2021) were not read.
- BASEMENT v2.8.2 reference manual and SRH-1DV manual: downloaded, not read.
- Problem 9 (speed) is reported only where a manual speaks of it.
- OCR and text extraction: equations from BRI-STARS, CONCEPTS and MAST-1D were read from extracted text, not
  from rendered pages (SRH-1D's (2.2), (2.3) and (5.2) were checked on rendered pages).
