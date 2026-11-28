STATUS: COMPLETE

# Existing open-source morphodynamics and sediment-transport codes: survey for FluvTree

Started 2026-11-28. Agent assignment: river morphodynamics and sediment transport codes that FluvTree
(Python, GPL-3.0-or-later) could use as a dependency, adapt, or check against. Brief: `BRIEF.md` in this
directory. Problem numbers (1 to 10) below refer to the list in the brief.

Every claim carries its source. A claim not verified against the source or a primary page is marked UNVERIFIED.

## Sources checked (log; dead ends included)

| # | Source | What it was checked for | Outcome |
|---|--------|-------------------------|---------|
| 1 | `BRIEF.md`; `docs/FRAME.md`; docstrings of `src/fluvtree/solvers/evolving_channel.py` and `src/fluvtree/hydraulics.py`; `docs/analysis-centered-slope/README.md` (this repository) | what FluvTree has | read |
| 2 | `gh search repos` for: "MAST-1D", "OTTAR wickert", "AgDegNormal", "SedFlow", "bedload", "river long profile", "exner equation", "MAST-1D sediment", "OTTAR river width", "Parker morphodynamics ebook", "sediment transport morphodynamics 1D", "bedload transport formula", "gravel-bed river morphodynamics", "channel width bank erosion model", "river network sediment routing", "floodplain sediment budget model", "network sediment transporter", "river channel width evolution model", "morphodynamics 1D sediment python", "bedload transport python" | candidate repositories | hits only for "MAST-1D", "SedFlow", "bedload", "river long profile", "exner equation"; all other queries returned nothing (GitHub repository search matches names and descriptions only) |
| 3 | https://github.com/MAST-1D/MAST-1D-2.0 cloned at 08e65d5 (2022-01-21); read `MAST_1D/clsReach.py`, `clsNode.py`, `clsModel.py`, `clsLoad.py` | problems 1 to 6, 8 | read; findings below |
| 4 | `gh api repos/MAST-1D/MAST-1D-2.0` field `license`; grep of the clone for "licen", "copyright", "GPL" | license | `license: null`; no license file; the only hits are plotting scripts and the Sphinx `conf.py` copyright line |
| 5 | https://github.com/csdms-contrib/MAST-1D---Sand-Mud---Minnesota-River-main cloned at 92ffa8f (2026-02-09); `README.md`, `LICENSE`, `models/Readme`; VBA of `MAST_sf.xlsm` extracted with `olevba` and read (subs `find_depth`, `find_sand_load_and_dep_rates`, `find_mud_load_and_dep_rates`, `find_point_bar_height`, `find_migration_and_width_change`, `exchanged_fractions`, `compute`) | sand-bed MAST-1D | MIT; read; `MAST_eng`, `MAST_fix` extracted (1,588 and 1,590 lines) but not read; `Equilibrium_sf` (90 lines) not read |
| 6 | https://github.com/MNiMORPH/OTTAR cloned at 8b1e314 (2026-02-22); `README.md`, `setup.py`, `ottar/ottar.py`; https://pypi.org/pypi/ottar/json | installable? what it exposes | read; PyPI 0.7.0 uploaded 2025-03-30 |
| 7 | https://github.com/MNiMORPH/GRLP cloned at 8eced81 (2026-09-04); `pyproject.toml`, function list of `grlp/grlp.py`; https://pypi.org/pypi/grlp/json; `pip list` on this machine | status | GPL-3.0-or-later; PyPI 2.1.0 (2026-07-20); installed here in editable mode from `~/models/GRLP` |
| 8 | WebSearch: `Parker "1D Sediment Transport Morphodynamics" e-book Python port AgDegNormal AgDegBW github` | Python ports of the e-book codes | no Python port found; pointed to https://github.com/csdms-contrib/stm and the CSDMS e-book page https://csdms.colorado.edu/wiki/1D_Sediment_Transport_Morphodynamics_with_applications_to_Rivers_and_Turbidity_Currents (page itself not opened) |
| 9 | WebSearch: `Landlab river_bed_dynamics component ...` | RiverBedDynamics | found the paper: Monsalve, Anderson, Gasparini and Yager (2025), GMD 18, 3427, doi:10.5194/gmd-18-3427-2025 (two-dimensional) |
| 10 | WebSearch: `python package bedload sediment transport formulas library pip ...` | Python formula libraries | none found; returned the R package `hydReng` (CRAN; Meyer-Peter and Mueller, Smart and Jaeggi; not opened), TELEMAC Gaia, BASEMENT v3 (arXiv 2102.12862) |
| 11 | PyPI JSON API (`https://pypi.org/pypi/<name>/json`) for: sedtrans, pysedtrans, bedload, bedloadweb, sedimenttransport, sediment-transport, sedflow, sedtransport, rivgraph, pyRiverBed, sandpy, openfluvial, ravenspy, fluvial, river-bed-dynamics, TELEMAC-MASCARET, hecras, pyhecras, xbeach, delft3d | whether such packages exist | **none of these names exists on PyPI** (HTTP 404). Existing but unrelated to rivers: pysed, pymorph, riverpy, morphodynamics (cell biology), sedkit, pySTM, sedpy, pyorc, mascaret (equatorial waves), raspy. Existing and relevant: landlab 2.11.0 (2026-04-06, MIT), pyDeltaRCM 2.3.0 (2026-07-30, MIT), ottar 0.7.0, grlp 2.1.0, anuga 4.2.0 (2-D), ras-commander 0.124.0 (HEC-RAS automation), hydromt |
| 12 | `gh api orgs/csdms-contrib/repos` (155 repositories), filtered for river and sediment terms | CSDMS model repository codes | relevant: `stm`, `OTTER`, `River-Network-Bed-Material-Sediment`, `Morphodynamic_gravel_bed`, `Mixed-bedrock-alluvial-morphodynamic`, `Meander-Centerline-Migration-Model`, `bifurcation`, `MAST-1D---Sand-Mud---Minnesota-River-main`, `GRLP` (old copy, 2018), `DeltaRCM`, `SINUOUS` |
| 13 | https://github.com/csdms-contrib/stm cloned at 28c1c54 (2010-07-06); read `AgDegBW/FluvialBackwater.c`, `FindShieldsandLoad.c`, `FindNewEta.c`, `DownstreamCondition.c`; directory list | Parker e-book codes in C | read; no license file, headers say "Copyright 2009 The University of Illinois-Civil Engineering Department. All rights reserved." |
| 14 | https://github.com/csdms-contrib/OTTER cloned at b12a714 (2018-05-07); `LICENSE.txt`, `sed_cover/calc_width.m` | dynamic width | read (first 80 lines of `calc_width.m`) |
| 15 | https://github.com/csdms-contrib/Morphodynamic_gravel_bed (431e3db, 2021-06-21) and `Mixed-bedrock-alluvial-morphodynamic` (9ffb14f, 2020-06-07) | 1-D gravel morphodynamics | GPL-3.0-or-later Fortran 95, single files with site data hard-coded (arrays dimensioned 93 nodes); header only read; "Copyright (C) 2019 Sadegh Jafarinik"; the mixed bedrock-alluvial file was not opened |
| 16 | https://github.com/BGC-Engineering/bedload cloned at d74c0c0 (2026-08-11); `DESCRIPTION`, `LICENSE.md`, `R/bedload_functions.R` (functions `gbem`, `bank_erode_trc`, `wp`, `eh`) | formula library; bank erosion | read |
| 17 | `gh search repos` for: STOCHASIM, UBCRM, CAESAR-Lisflood, meanderpy, "RVR meander", SRH-1D, courlis, "Elv morphodynamic", "CASCADE sediment connectivity", NetworkSedimentTransporter, "channel migration model", "river meander migration model", "sediment transport 1D", "morphodynamic model 1D", "saint-venant exner", "aggradation degradation river", "bank erosion model", "alluvial river model", "hydraulic geometry regime model", "sediment transport formulas", "sediment transport python", "gravel bed river model", "mixed-size sediment 1D" | further candidates | found: `bceaton/stochasim` (R, 2017), `fluvtools/stochasim` (R, 2024), `cran/UBCRM` (R), `dvalters/HAIL-CAESAR` (C++, GPL-3.0, updated 2026-11-21), `tcoulthard/caesar-lisflood`, `zsylvester/meanderpy` (Python, Apache-2.0), `oberguiuc/rvrmeander` (C++), `CNR-Engineering/courlis_tools`, `fabiensouille/Arrakis` (Fortran, GPL-3.0, Saint-Venant-Exner 1-D), `ZhiLiHydro/stochasticBankErosionModel`, `jtgilbert/dynamic-stress-partitioning`; nothing for SRH-1D, Elv, CASCADE, and the generic phrases |
| 18 | https://github.com/fluvtools/stochasim cloned at d2eff9c (2024-08-20); `DESCRIPTION`, `R/stochasim.R`, `R/revegetate.R`, `README.md` | STOCHASIM | read; license "CC BY-NC 4.0" |
| 19 | https://github.com/cran/UBCRM (fa36363) | UBC regime model | **dead end: CRAN's UBCRM is a clinical dose-escalation package** ("Simulate and Conduct Dose-Escalation Phase I Studies"), unrelated. `jtunnicl/UBCRM_UnitTest` (C++, 2017, no license) seen in search, not opened. No open repository of Eaton's UBC Regime Model found. |
| 20 | Landlab: `gh api repos/landlab/landlab/contents/src/landlab/components` (component list); raw files `gravel_river_transporter.py`, `gravel_bedrock_eroder.py`, `network_sediment_transporter.py` from `master`; `gh api repos/landlab/landlab` | river components | MIT, pushed 2026-11-23; docstrings read. **No `river_bed_dynamics` directory in `master`'s component list**; `gh search code RiverBedDynamics --repo landlab/landlab` hits only `USEDBY.md`; found `angelmons/riverBedDynamics_testCases` (MIT, 2024-08-30), not opened |
| 21 | https://github.com/MNiMORPH/sedFlow cloned at 22d8b9b (2015-04-03); `README.md`, file list of `src/` (141 files), `SimpleThreeCellGradient.cpp`, `SimpleDownstreamTwoCellGradientWithCenteredValues.cpp`, constructor part of `SolveForWaterEnergyslopeBasedOnHydraulicHead.cpp` | problems 1, 7 | read in part; `doc/sedFlow-Manual.tex` present, not read |
| 22 | WebSearch: `open source 1D morphodynamic model channel width adjustment bank erosion source code (SRH-1D OR CONCEPTS OR RubarBE OR "Delft3D FM 1D" OR Courlis OR Elv) license download` | 1-D codes with width adjustment | returned CSDMS pages for OTTER, River Erosion Model (REM), Morphodynamic gravel bed (Zenodo doi:10.5281/zenodo.5007003), and UMHYSER-1D (Polytechnique Montreal thesis, https://publications.polymtl.ca/5479/ ; code availability not stated); nothing on SRH-1D, CONCEPTS, RubarBE, Courlis, Elv |
| 23 | WebSearch: `BASEMENT BASEchain 1D sediment transport ETH VAW license freeware source code open source v2.8 v4` | BASEMENT | freeware, closed source (v3 paper, arXiv 2102.12862: "Basement v3: a modular freeware ..."); a CSDMS presentation abstract says it "is in transition to open source software" (search summary; page https://csdms.colorado.edu/wiki/Presenters-0702 not opened); no repository found |
| 24 | WebSearch: `BedloadWeb INRAE Recking source code github ...; "sedtrans" python sediment transport package` | BedloadWeb, sedtrans | BedloadWeb is a web application at https://bedloadweb.sk8.inrae.fr ("Version 5 - January 2026", Recking, Duchene, Maldonado); no source repository found. No "sedtrans" Python package found (also absent from PyPI, log 11) |
| 25 | `gh api repos/<name>` for license and last push: rodlammers/REM (MIT, 2020-07-01), Deltares/Delft3D (Fortran, license "NOASSERTION", pushed 2026-11-28), dvalters/HAIL-CAESAR (C++, GPL-3.0, 2025-08-12), tcoulthard/caesar-lisflood (no license, 2017-02-01), oberguiuc/rvrmeander (C++, "NOASSERTION", 2016-06-07), zsylvester/meanderpy (Python, Apache-2.0, 2026-02-13), DeltaRCM/pyDeltaRCM (Python, MIT, 2026-10-21), CNR-Engineering/courlis_tools (GPL-3.0, 2018-12-21), fabiensouille/Arrakis (Fortran, GPL-3.0, 2026-10-07), bceaton/stochasim (no license, 2017-05-26), jtgilbert/dynamic-stress-partitioning (Python, GPL-3.0, 2024-05-20), ZhiLiHydro/stochasticBankErosionModel (Fortran, MIT, 2023-11-29) | metadata | as listed. Not found (404): HydrologicEngineeringCenter/hec-ras, pfeiffea/NetworkSedimentTransporter (guessed names). `gh search repos` for "telemac-mascaret", "D-CASCADE", "CASCADE toolbox": only Docker images and unrelated projects |
| 26 | https://github.com/rodlammers/REM cloned at e287b35 (2020-07-01); `README.md`, `Network Model v2/Bank Erosion.cpp` (`BankShear`), function list of `Incision Model.cpp`, `Transport Functions.cpp` | watershed 1-D model with widening | read in part |
| 27 | WebSearch: `SRH-1D Bureau of Reclamation source code availability bank erosion module; HEC-6 Fortran source code ...; CONCEPTS USDA ...` | closed or agency codes | SRH-1D: executable and manual downloadable from https://www.usbr.gov/tsc/techreferences/computer%20software/models/srh1d/index.html (v4.0.1 per the search summary); source access not confirmed. CONCEPTS: executable and manual (Langendoen, 2000) from https://www.ars.usda.gov/Research/docs.htm?docid=5458 ; no source. HEC-6: no source download found. None of these pages was opened; all from search summaries, UNVERIFIED |
| 28 | WebSearch: `Dunne Jerolmack channel width model code github; Francalanci Lanzoni Solari ...; Tambroni Bolla Pittaluga ...; Eke Parker Shimizu ...` | width-evolution research codes | **no public code found** for Dunne and Jerolmack, Francalanci et al., Tambroni or Bolla Pittaluga, Parker et al. (2011), or Eke et al. (2014). Found instead: Viparelli and Eke's https://github.com/vipenrica/Channel-geometry ; OTTAR's EGUsphere preprint egusphere-2026-1018 |
| 29 | WebSearch: `Chavarrias ELV 1D morphodynamic model ...; Delft3D FM 1D morphology license AGPL; MASCARET COURLIS ...` | Elv, Delft3D, Courlis | Elv-GST on CSDMS, GPL v3 (https://csdms.colorado.edu/wiki/Model:Elv-GST); nothing returned on the Delft3D or Courlis licenses |
| 30 | https://github.com/csdms-contrib/Elv-GST cloned at ae0296a (2017-07-03); `main/backwater_step.m`, `main/backwater_rect.m`, `main/bed_level_update.m`; file list (96 `.m` files) | problems 1, 6, 8 | read those three |
| 31 | `csdms-contrib/stm`: `1DRiverWFRisingBaseLevelNormal/FindNewEta.c` | Parker's river with floodplain | read |
| 32 | https://github.com/vipenrica/Channel-geometry cloned at c1b0dd1 (2021-09-21): `LICENSE`, `README.md` | equilibrium sand-bed geometry | MIT; one workbook `Equilibrium_calculator.xlsm`; macro not extracted |
| 33 | https://github.com/fabiensouille/Arrakis README via `gh api` | 1-D Saint-Venant-Exner, transcritical | GPL v3, Fortran; README read; source not read |
| 34 | MAST-1D 2.0 `UserGuide/ModelDescription_vK16.pdf`, `UserGuide/MAST_1D_User_Guide_vK16.pdf`, and https://mast-1d-20.readthedocs.io | manual | **not read** (the source was read instead) |
| 35 | Not searched: GitLab; Zenodo full-text; journal supplements of WRR, JGR-ES, ESurf one by one; JOSS index | | the assignment named these; only GitHub, PyPI, the CSDMS contributed-code organization and web search were covered |

## Findings by code

### MAST-1D 2.0 (Morphodynamics and Sediment Tracers in 1-D), gravel-bed version

| Item | Value | Source |
|---|---|---|
| Maintainer | Wes Lauer (Seattle University); width-change and avulsion code by "Katie" (K. De Rego, per comments and DeRego et al., 2020) | README of the csdms-contrib repository ("maintained by Wes Lauer"); comments in `clsNode.py` |
| URL | https://github.com/MAST-1D/MAST-1D-2.0 ; docs https://mast-1d-20.readthedocs.io/en/latest/ | `README.rst` |
| Language | Python 3 (pure Python loops over nodes, numpy arrays per node) | source |
| License | **None stated.** No LICENSE file; GitHub API reports `license: null`. Without a license the code cannot legally be copied into or distributed with FluvTree; it can be read and its published equations reimplemented. Asking Lauer for a license is the route to reuse. | source log 4 |
| Alive | Last commit 2022-01-21 | `git log -1` of the clone |
| Install | Not a package: no `setup.py` or `pyproject.toml`; run by `RunModel.bat` and input-page scripts | file list |
| Python interface | It is Python, but written as a script-driven application (classes `clsModel`, `clsReach`, `clsNode`, `clsLoad`, `clsReservoir`) | source |
| Papers | Lauer, Viparelli and Piegay (2016, Adv. Water Resour. 93, 135-149); DeRego, Lauer, Eaton and Hassan (2020, ESPL 45, 912-927) | csdms-contrib README |

**What it solves.** Each node holds a channel of width `Bc` and a floodplain of width `Bf`, with sediment
reservoirs: active layer, floodplain, a stack of substrate layers each split into a channel-zone part (`C`) and a
floodplain-zone part (`F`), and the load. Grain-size mixtures (Wilcock and Crowe, 2003; Gaeuman fit; Wright and
Parker for sand) and tracers. A flow-duration curve or a hydrograph drives it. All file references below are to
`MAST_1D/` in the clone at 08e65d5.

**Problem 1 (friction slope).** Step backwater in conveyance form after the HEC-RAS reference manual. The reach's
friction slope is HEC-RAS's average-conveyance form, `clsReach.BackwaterPredictor` (def at line 694):

    Sf = ((Q1 + Q2) / (KC1 + KF1 + KC2 + KF2)) ** 2

with the reach length discharge-weighted between the channel path `dxc` and the floodplain path `dxf`
(`dxbar = ((QC1 + QC2) * dxc + (QF1 + QF2) * dxf) / (QC1 + QF1 + QC2 + QF2)`), and the velocity-head coefficient
of a divided section (`a1`, `a2`). **The friction slope that drives sediment transport is then not the reach
value but the upstream section's own**: `clsReach.ManningBackwaterDepthDischargeandSf` (def at line 775) returns
`Sf = (Q2 / (KC2 + KF2)) ** 2` and `Qc = KC2 / (KC2 + KF2) * Q2`, stored per node as `DC.Sf[j]`
(`UpdateManningDepthAtAllFlowAndNodes`, line 942). So: state, depth, friction slope and transport capacity are all
collocated at the node; there are no faces. The sediment balance is first-order upwind: each node's feed is the
upstream node's load (`StepDownstream`, line 1076, last block, `self.Node[i + 1].Load.Qsjkfeed[j, k] =
Node.Load.Qsjk[j, k]`). Odd-even modes are suppressed by the upwind difference and the explicit step, not by any
averaging. The backwater iteration is a damped fixed point (at most 19 passes, tolerance 0.001 m, relaxation by a
user "ManningStabilizer", line 852 to 860), not Newton. Overbank sand deposition uses a different slope again:
`ustar = (g * self.DC.Hc[j] * self.Slope) ** 0.5` with `Slope` the bed slope (`clsNode.UpdateDSandj`, line 1530).

**Problem 2 (unlike sections at a face).** Not faced: no face sections exist. Capacity is evaluated at each node
with the node's own channel width, channel velocity `Uc = Qwc / (Bc Hc)` and own `Sf`
(`Load.UpdateSedimentLoadByDurationAndSize` called from `StepDownstream`).

**Problem 3 (partition between channel and floodplain).** Three separate mechanisms, all per node:

1. *Bed material is transported in the channel only.* The floodplain flow carries no bed-material capacity; the
   floodplain's discharge `Qwf = Qw - Qwc` matters only as the carrier of overbank deposition.
2. *Overbank deposition* is a sink from the load to the floodplain, `clsNode.FloodplainDeposition` (line 1370):
   `return Fl * C * Qwf / Bf`, with `Fl` a "floodplain number" (calibration; for mud it is back-calculated for
   equilibrium by `EquilibriumMudFloodplainNumber`, line 463) and `C` the concentration **above floodplain
   level**. For mud, `C = Qsjkfeed[j, 0] / Qwc[j]` (`UpdateDMudj`, line 1511). For sand (sizes between 0.063 and
   32 mm), `C = Qsjkfeed[j, k] * FSandSusp * CRatio / Qwc[j]` (`UpdateDSandj`, line 1530), where `CRatio` comes from
   `RouseFractionSuspendedLoadAboveFloodplainLevel` (line 1411): the Rouse profile integrated from the reference
   level `zeta = 0.05` to the floodplain level and from there to the surface,
   `return 0.95 / (1. - (Lf/Hc)) * IntegralAboveFloodplainLevel / (IntegralAboveFloodplainLevel +
   IntegralBelowFloodplainLevel)`, with integrand
   `((1. - Zita) * Zitab / ((1. - Zitab) * Zita)) ** (Vs / (0.4 * ustar))`. **This is the same construction as
   AW's arrival rule (water leaving the channel carries the concentration of the layer above the banks, Rouse
   profile with its base at 0.05 of the depth).** Differences: MAST-1D multiplies by an empirical trapping factor
   `Fl` and a fixed suspended fraction `FSandSusp`, and uses `Qwf` (the floodplain's whole discharge at that node)
   rather than the change of the floodplain's share of the discharge along the cell. The docstring cites Lauer and
   Parker (2008, WRR) for the form.
3. *Lateral exchange by migration* at a rate `cbank` (m/s, a constant input, `clsReach.SetupReach` line 284):
   `clsNode.UpdateLateralSedFluxes` (line 745). The floodplain gives the channel
   `(1 - lambdap) * F_k * Floodplain.L * cbank * dxc` (its full thickness `L`, measured from the base of the active
   layer), and the channel gives the floodplain a point bar of thickness `Hpb` plus the active layer,
   `(1 - lambdap) * (F_k,active * ActiveLayer.L + FkPointBarDeposit_k * Hpb) * cbank * dxc`. The net of the two
   enters the Exner balance of the bed. This is the counterpart of FluvTree's exchange
   `(1 - lambda_p) zetadot (h - H)`: MAST-1D has `Hpb + L_a - L_f` where FluvTree has `h - H`, with `Hpb` an input
   rather than the flow depth, and `cbank` an input rather than `Xi Q_s / ((1 - lambda_p) b h)`. Migration is
   switched off where the channel velocity at the highest flow is under 0.5 m/s ("so no migration occurs in
   reservoirs where there is negligible bedload transport", lines 807, 816, 822): the same physical point as FluvTree's
   "in a backwater the exchange falls with the sediment discharge", imposed there by a threshold.

**Problem 4 (a channel that fills; widening to the valley walls; minimum depth).**
- *Filling:* `clsNode.Avulsion` (line 1719). When the bank height `Floodplain.L - ActiveLayer.L` falls below a user
  threshold, the top substrate layer and the active layer are handed to the floodplain reservoir and the bed is
  dropped by one substrate spacing: `self.etabav = self.etabav - self.Substrate[-1].C.L`, then
  `Floodplain.L = Floodplain.Volume / (Bf * dxc / ChSin)`. Docstring: "If this occurs repeatedly in a given node,
  it should simulate valley filling, like that of a delta." and "This is not perfect because the floodplain height
  increases more than the bed elevation decreases." So a filled channel is re-cut instantly to a fixed depth
  (substrate spacing) at the same width, conserving volume. This is the rule AW rejected on 2026-11-27 ("putting
  the old channel back at once is not physical"), but it is a published, working precedent for "a channel that
  fills stands in for avulsion".
- *Valley walls:* in `WidthChange` (line 1576): `if oldBc + sum(TotalWidening)*dt >= self.ValleyMargin:
  TotalWidening = [(self.ValleyMargin-oldBc)/dt]` (comment: "Makes sure that width does not exceed valley width").
  A simple cap, as AW proposed. `ValleyMargin` is set to the input floodplain width (`clsReach.SetupReach`, line 279: `Node.ValleyMargin =
  inputs.Bf`; the attribute's comment at `clsNode.py` line 451 calls it "the original fp + bc width"), so the cap
  stops the channel while some floodplain width remains, and the floodplain thickness
  `Floodplain.L = Volume / (Bf * dxc / ChSin)` stays defined. No rule exists for a floodplain of zero width.
- *Minimum depth:* none in the hydraulics; overbank depth `HF` is clipped at zero. A minimum channel *width*
  `BcMin` bounds narrowing.

**Problem 5 (width evolution).** `clsNode.WidthChange` and `clsNode.Narrowing` (DeRego et al., 2020). "Bank
erosion and floodplain sequestration are treated as separate, independent processes."
- *Widening* ("based on the work from Sarah Davidson's PhD thesis but modified to fulfill our mass conservation
  requirements"): active only where the coarse fractions are mobile (`CobbleMobility = pi/fi >
  MobilityThreshold`, the unit load of the three coarsest classes over their share of the surface). The rate is
  the transport capacity of the floodplain's coarse fraction over the bank's coarse thickness:
  `TotalWidening[j] = (qs/sum((self.Floodplain.L*self.Floodplain.GSD.F[index:])))*self.DC.p[j]`, `qs` being the
  unit Wilcock-Crowe load of a hybrid of active-layer and floodplain grain sizes (weight `alphaF`). That is, banks
  retreat as fast as the flow can carry away the bank toe's coarse material: a transport-capacity law, not an
  excess-stress law.
- *Narrowing:* `widthchangeN = -((oldBc+sum(TotalNarrowing))-BcMin)*W/(365.25*24*60*60)`, applied only where
  `TauPrime < alphatau and self.DC.Qwf[j] == 0.` ("Don't want narrowing in flooded zones (i.e. reservoirs)"). A
  first-order relaxation towards a minimum width at `W` per year (vegetation encroachment at low flow), independent
  of sediment supply.
- *Mass:* a widening channel takes the floodplain's column into the active layer
  (`Floodplain.ExSed.OutWidthChange`, plus `UpdateExtraWidthFluxes`, line 1164); a narrowing channel gives the
  active layer plus a point-bar thickness `Hpb` to the floodplain. Geometry: `Bc += (NarrowRate + WidenRate) dt`,
  `Bf -= (NarrowRate + WidenRate) ChSin dt` (`UpdateGeometricParameters`, line 1899). Same bookkeeping principle as
  FluvTree ("a strip of floodplain that becomes channel changes hands").

**Problem 6 (boundaries).** Upstream: an imposed feed, by size class and flow bin, equal to a multiplier times
the load of a "control node" (a copy of the initial top node at equilibrium), or a rating curve
(`clsLoad.UpdateFeedDurationCurve`, line 724, `KFeed[k] = (ControlNode.Load.QsAvkFeed[k])*Multiplier`;
`UpdateFeedRatingCurve`, line 763). No ghost node. Downstream: either a set depth (`SetBoundary`, `BoundaryHc`) or
normal depth found by bisection on the backwater predictor over 100 m (`clsReach.find_downstream_boundary`, line
618; `ManningNormalDepthForBoundary`, line 879). The comment there: "this is a poor way to set the downstream
boundary condition, but it cannot be solved directly using the normal depth solution implemented in the node class
since the definition of friction slope is slightly different."

**Problem 7.** Single reach; tributaries enter as lateral sources (`SourceLatSed`). No junction hydraulics.

**Problem 8 (coupling).** Split and explicit: backwater for all flows, then node by node from upstream: load,
width change, lateral fluxes, overbank deposition, Exner, reservoir update, avulsion test (`StepDownstream`).
Forward Euler. Time step from input lists; sub-daily steps at high flow under a hydrograph (`Tmult` steps per day,
`clsModel.RunModel`, line 320 to 460). No automatic stability control.

**Problem 9 (speed).** Nothing: Python loops with `deepcopy` inside the width routine. Not a model for speed.

**Problem 10.** Subcritical only ("assuming subcritical flow and ignoring expansion/contraction losses",
`BackwaterPredictor` docstring).

**Recommendation: source to learn from and independent check on the physics; not a dependency.** It has no
license, is not packaged, is explicit, and is built around grain-size mixtures and tracers that FluvTree does not
carry. Its value: (a) it is the published precedent for nearly every element of the two-store design (two
reservoirs, migration exchange with a point-bar height, Rouse concentration above the banks for overbank sand,
width as a state with separate widening and narrowing, a valley-margin cap, a filled channel treated as an
avulsion), so FluvTree's design can cite and be compared with Lauer et al. (2016) and DeRego et al. (2020); (b)
its Rouse routine is a ready independent check of `closure.load_above` (same reference level 0.05).

### MAST-1D, sand and mud version (Minnesota River)

| Item | Value | Source |
|---|---|---|
| Maintainer | Enrica Viparelli (GitHub `vipenrica`) | `LICENSE` ("Copyright (c) 2025 vipenrica") |
| URL | https://github.com/csdms-contrib/MAST-1D---Sand-Mud---Minnesota-River-main ; CSDMS page named in the repo description: https://csdms.colorado.edu/wiki/Model:MAST-1D_sand_and_mud | repo |
| Language | VBA macros in Excel workbooks (`models/MAST_sf.xlsm`, `MAST_eng.xlsm`, `MAST_fix.xlsm`, `Equilibrium_*.xlsm`) | file list |
| License | MIT (GPL-compatible) | `LICENSE` |
| Alive | Last commit 2026-02-09 | clone |

From its README (not from the VBA, which I did not extract): three variants. "'sf' indicate that bank migrations
are computed with the Eke et al. (2014) model so that channel width and point bar height are both allowed to
change in space and time (Viparelli and Eke, 2021)"; "'eng' indicates that channel banks are not allowed to
migrate independently; centerline migration rate and point bar height are computed as in Ikeda et al. (1981)";
"'fix' indicates the mean annual channel migration rate and point bar height are specified values that do not vary
in space and time, as in Viparelli et al. (2013)". A companion repository, https://github.com/vipenrica/Channel-geometry,
holds "the analytical solution to predict the equlibrium channel geometry" (Viparelli and Eke, 2021, GRL, "Equilibrium
of self-formed, single-thread, sand-bed rivers").

**Source read.** I extracted the VBA from `models/MAST_sf.xlsm` with `olevba` (oletools, in a throwaway
virtual environment in the scratch space); 1,587 lines. Subroutine names below are in that workbook's macro
module. The `models/Readme` says: "These are the models. If you really want to use them, please feel free to
contact Enrica Viparelli."

- **Flow (problems 1, 2, 10):** normal flow at each node, Chezy friction, no backwater. `find_depth`: in-channel
  `hct = (Cfc * (Qwj ^ 2) / (Bc ^ 2) / (g * Slope)) ^ (1 / 3)`; overbank, depth is lowered in 5-mm decrements until
  channel plus floodplain discharge matches. Slope is the downstream bed difference (`compute`, last block). Not a
  source for problem 1.
- **Transport:** Engelund and Hansen total load on the channel width (`find_sand_load_and_dep_rates`:
  `Qsj = aEH * (taustar ^ nEH) * ((R * g * D) ^ 0.5) * D * Bc / Cfc`), averaged over a flow-duration curve.
- **Problem 3 (partition; overbank deposition):** same structure as the gravel code. Overbank sand deposition
  `Dfj = FI * sum2 * Qwfj / Bf`, with `sum2` the mean Rouse concentration of the layer above bankfull depth, the
  near-bed concentration found from the suspended share `alpha_load` of the Engelund-Hansen load (comment:
  "assumption 80% of the total bed material load is transported in suspension") and a log velocity profile, reference
  level `zitab = 0.05`, 40 intervals. Mud: `Dfj = FI * alphas * Qsj * Qwfj / Bf / (Qwj - Qwfj)`. Migration exchange
  in `exchanged_fractions`: bed change from migration is
  `cbank * (La * (Ffav - Fa) + Lfav * Ffav - Hpb * Fpb) / Bc`, i.e. the floodplain's thickness of sand comes in and a
  point bar of height `Hpb` goes out, as in Lauer and Parker.
- **Problem 4 (filled channel):** the channel is treated as gone when the floodplain thickness above the bed,
  `Lfav`, is no more than the bank-elevation difference `detabank`. Then, in `find_depth`, **all the water runs as a
  sheet over the floodplain width**: `H = (Cff * (Qwj ^ 2) / (Bf ^ 2) / (g * chsin * Slope)) ^ (1 / 3)` and
  `Qwfj = Qwj`. In `compute`, the floodplain thickness is held from falling further (`If (Lfav <= detabank And
  deltaLf < 0) Then deltaLf = 0`), and `If Lfav < 0 Then Lfav = detabank`. So the sand code has a sheet-flow
  branch for a filled channel and a floor on bank height; it does not re-cut a channel. Note the load is still
  computed on `Bc` with the sheet's depth. No valley-wall cap on `Bc` found (grep for a maximum width: none).
- **Problem 5 (width):** `find_migration_and_width_change` implements the Eke et al. (2014) bank closure, one
  section-averaged bend per node. Curvature from sinuosity; near-bank velocities `UL = Ubf * (1 - u1)`,
  `UR = Ubf * (1 + u1)` from a linear bend perturbation; near-bank Shields stresses `tauL`, `tauR`. Each bank,
  separately: if `tauratio = tau_bank / taubf > 1` the bank erodes at a rate set by the sideways bed-load flux off
  the bank slope, limited by slump-block armoring
  (`zetaL = I_f * zetanon / (1 + XXX / (tauratio - 1))`, with `zetanon = qnnon * Tr_coeff2 / (Hpb * (1 - lambdap) *
  Tr_coeff1)` and `zEref` a reference erosion rate); if `tauratio < 1` the bank accretes by vegetation encroachment,
  `zeta = (1 - I_f) * zveg * (1 - tauratio)`. Then `cbank = Abs(zetaL + zetaR) / 2` (migration, which drives the
  exchange) and `dBdt = zetaR - zetaL` (width change): **migration and width change are the mean and the
  difference of the two banks' rates, from one closure.** This is the closest published analog of FluvTree's
  `db/dt = W - N` and of tying `k_n` to `Xi`: one bank law gives both exchange and width. `I_f` is a flood
  intermittency (mean annual load over bankfull load).
- **Problem 6 (boundaries):** upstream, an imposed mean annual feed in the first node's balance
  (`deltaetab(1) = ... (Qfeedav(1) - Qsav(1, 1)) / dx ...`); downstream, the last node's bed does not move by the
  streamwise divergence (the `ElseIf i < Ntot` branch excludes it): a fixed bed at base level.
- **Problem 8:** explicit, forward Euler, upwind in the sediment balance (`Qsav(i - 1) - Qsav(i)`).

**Recommendation: source to adapt for the bank closure, and an independent check.** MIT, so its logic can be
ported with attribution. Two uses: (1) port `find_migration_and_width_change` as an alternative width closure for
sand (Eke et al., 2014) to set beside the OTTAR-derived law; (2) use the `Equilibrium_sf.xlsm` analytical solution
(Viparelli and Eke, 2021) as a check that FluvTree's sand river with evolving width reaches a sensible bankfull
geometry. Not a dependency (Excel VBA, normal flow, explicit).

### OTTAR (Ode To Transient Ancho de los Rivers)

| Item | Value | Source |
|---|---|---|
| Maintainer | Andrew D. Wickert (MNiMORPH) | `setup.py` |
| URL | https://github.com/MNiMORPH/OTTAR | |
| Language, license | Python; GPL-3.0 (classifier "GNU General Public License v3 (GPLv3)"; compatible) | `setup.py`, `LICENSE` |
| Alive | Last commit 2026-02-22; PyPI `ottar` 0.7.0, uploaded 2025-03-30 | clone; PyPI JSON |
| Install | `pip install ottar` (numpy, scipy, matplotlib, pandas). Not installed and not test-installed here (rule: no installs into the environments). | README, `setup.py` |

**What it exposes** (`ottar/ottar.py`, 1,220 lines): two classes. `RiverWidth` (line 9) evolves the width of one
cross-section through a discharge time series: `initialize()`, `update__simple_time_step(dt, Qi)` (line 705),
`run()`, `finalize()`, `get_equilibriumWidth(Q_eq)` (line 295), `widen()` / `widen_cohesive()` /
`widen_noncohesive()` (lines 328 to 455), `narrow()` / `narrow_suspended_load()` / `narrow_bed_load()` (lines 456
to 628), plotting and `write_csv`. `FlowDepthDoubleManning` (line 1122) gives depth from discharge with a
Manning channel plus a power-law floodplain (`b/n * R**(5/3) * S**0.5 + ob*k*(h-h_bank)**(ob*P) - Q`, root by
`fsolve`).

**Problem 5.** The laws FluvTree's `db/dt = W - N` came from: cohesive widening
`2*k_d*h/h_banks * (tau_bank - tau_crit)` for `h < h_banks` (line 381), noncohesive widening
`2 * 3.6 * k_E * h/h_banks * (tau_star_bank - tau_star_crit_sed) * D / t_flight / (1 - porosity)` (line 440), the
slower of the two when both are set (`widen`); bed-load narrowing `k_n_noncohesive * 2*qsy / ((1-porosity) *
h_banks)` with `qsy` the difference of the bankward flux at bed stress and at bank stress (line 462); and a
suspended-load narrowing `2 * f_stickiness * K_Ey * (concentration difference) / ((1-porosity) * h_banks)` with
`K_Ey = 0.13 * h * u_star_bed` (lines 456, 513), which FluvTree does not carry (FRAME: "fines, which build
floodplains, are absent"). `tau_bank = rho g h S / (1 + Parker_epsilon)` uses depth, not hydraulic radius, and
the given slope `S`, i.e. normal flow.

**Problems 4, 8.** Explicit Euler in time (`self.b.append(self.bi + self.db_widening - self.db_narrowing)`); the
"dynamic" inner time step is a stub (`dynamic_time_step`: `pass`). A width below zero prints "Channel has
vanished. Holding width at 0." (`narrow`, line 524). No lower bound tied to depth.

**Recommendation: independent check, not a dependency.** OTTAR is installable and its license is compatible,
but its rates are methods on an object that holds one section's state and time series (`self.h`, `self.dt`,
`self.b[-1]`); they cannot be called on arrays inside a Newton iteration, and they return increments already
multiplied by `dt`. FluvTree has rightly re-expressed the laws in its closure. The useful link is a test: one
FluvTree cell under steady normal flow against `RiverWidth.update__simple_time_step` with the same `k_d` (or
`k_E`), `k_n`, bank height and discharge, comparing the relaxation of width and the equilibrium width
(`get_equilibriumWidth`). A further step for both codes would be to factor OTTAR's rate laws into pure functions
(stress in, rate out) that FluvTree imports, so that the two cannot drift apart; that is a change to OTTAR's
published interface and is AW's call.

### GRLP (Wickert and Schildgen, 2019) and siblings

GPL-3.0-or-later, PyPI `GRLP` 2.1.0 (2026-07-20), last commit 2026-09-04, installed on this machine from
`~/models/GRLP` (source log 7). FluvTree descends from it and already uses it as the reference that the
evolving-channel solver must return to at `Xi` of order one (FRAME). Nothing new for problems 1 to 5: one
elevation per node, normal flow, equilibrium width. Siblings found by the search: `MNiMORPH/SRLP` (sand, GPL-3.0,
updated 2025-04-12) and `MNiMORPH/DRLP` (detachment-limited, GPL-3.0, updated 2026-10-29); not read.
**Recommendation: independent check (already in use).**

### Parker's e-book codes (1D Sediment Transport Morphodynamics): AgDegNormal, AgDegBW and relatives

| Item | Value | Source |
|---|---|---|
| Maintainer | Gary Parker (original Excel/VBA); C versions by Andrew Leman for CSDMS, 2009 | file headers in `csdms-contrib/stm` |
| URL | https://github.com/csdms-contrib/stm ; e-book page https://csdms.colorado.edu/wiki/1D_Sediment_Transport_Morphodynamics_with_applications_to_Rivers_and_Turbidity_Currents | |
| Language | C (one small program per e-book workbook); originals are Excel workbooks with VBA | clone |
| License | **None.** No license file; headers read "Copyright 2009 The University of Illinois-Civil Engineering Department. All rights reserved." Not reusable as code; the algorithms are published in the e-book. | source log 13 |
| Alive | Last commit 2010-07-06 | clone |
| Python port | **None found** (source log 8, 11, 2). UNVERIFIED that none exists anywhere; course repositories may hold private ports. | |

Contents (28 directories): `AgDegNormal`, `AgDegBW`, `AgDegNormalFault`, `AgDegNormalSub`, `AgDegNormalGravMixHyd`,
`AgDegNormGravMixPW`, `AgDegNormGravMixSubPW`, `1DDeltaBW`, `1DDeltaNorm`, `1DRiverWFRisingBaseLevelNormal`
(river with floodplain), `BackwaterWrightParker`, `DredgeSlotBW`, `GravelSandTransition`,
`BedrockAlluvialTransition`, `SteadyStateAg`, `SubsidingFan`, `Acronym1`/`1D`/`1R`, `RecircFeed`, and calculators.

How AgDegBW handles the brief's problems (all in `AgDegBW/`):

- **Problem 1.** Everything is collocated at nodes; there is no friction slope averaged between sections for the
  sediment. The backwater is the depth equation `dH/dx = (S - Cf Fr^2) / (1 - Fr^2)` integrated upstream by a
  predictor-corrector (`FluvialBackwater.c`: `fnp = (eta[M+1-i]-eta[M+2-i]-(Cf1*Fr2p*dx))/(1-Fr2p); ...
  H[M+1-i] = H[M+2-i] - 0.5*(fnp + fn);`), i.e. the mean of the right-hand side at the two sections. The Shields
  stress then comes from **the node's own depth and velocity**, `tau[i] = Cf1*pow((qw/H[i]),2)/(R*g*D)`
  (`FindShieldsandLoad.c`): the stress is `rho Cf U^2` at the section, which is the section's own friction slope
  times its depth, never a difference of the energy line. The Exner step is a blend of upwind and downwind
  differences with a user coefficient, `dq[i] = ((alphau)*(qbback-qb[i])/dx)+((1-alphau)*(qb[i]-qbfront)/dx)`
  (`FindNewEta.c`); `alphau = 1` is pure upwind, 0.5 is central. The e-book's advice is to raise `alphau` above
  0.5 where the scheme oscillates (UNVERIFIED wording; e-book chapter 20 not opened). So Parker's answer to the
  odd-even mode is partial upwinding of the load divergence, with stress from the local section.
- **Problem 6.** Upstream: a ghost node holding the feed, `if (i == 1) { qbback = qtg; ...}` (`FindNewEta.c`).
  Downstream: a fixed water-surface elevation, `H[M+1] = ksio - eta[M+1]` (`FluvialBackwater.c`), and the last
  node's bed evolves like the others, with its downstream difference taken at `qb[i+1]`.
- **Problem 8.** Explicit Euler, split (backwater, load, Exner), flood intermittency `If`.
- **Problem 10.** Refused at input: `if ((*Frni > 1) || (*Frnu > 1)) return 1;` (`DownstreamCondition.c`).
- Problems 2 to 5: not treated in AgDeg (rectangular channel of constant width). The floodplain variant
  `1DRiverWFRisingBaseLevelNormal` was not read.

**Recommendation: independent check; not a source to copy (no license).** AgDegNormal and AgDegBW are the standard
benchmark for a 1-D gravel aggradation and degradation model: FluvTree's fixed-width backwater solver
(`GraduallyVariedFlow`) should reproduce AgDegBW's profile for the same Chezy or Manning-Strickler resistance,
Meyer-Peter and Mueller form, feed and downstream stage. The C programs compile stand-alone and can be run
locally for that purpose without redistributing them.

### OTTER (Yanites, 2018)

MATLAB, MIT (`LICENSE.txt`, "Copyright (c) [2018] [Brian Yanites]"), https://github.com/csdms-contrib/OTTER, last
commit 2018-05-07. "Evolution of a river profile with dynamic width" (repository description), for bedrock rivers
with sediment cover. **Problem 5:** `sed_cover/calc_width.m` changes width by trial: it computes the stress at the
current width, at 1.1 times and at 0.9 times that width (`Wbig=W.*1.1; Wsmall=W.*0.9;`), each with its own
normal depth, and steps the width in the direction that maximizes the erosion rate ("the one that generates the
maximum erosion rate dictatest the direction of channel change", header comment, after Yanites and Tucker, 2009).
An optimization rule for bedrock channels, not a bank erosion and accretion law. **Recommendation: none** for the
alluvial problem (different physics; MATLAB); noted as the bedrock-width counterpart should FluvTree's
detachment-limited sibling (DRLP) want a width.

### Jafarinik and Viparelli codes: `Morphodynamic_gravel_bed`, `Mixed-bedrock-alluvial-morphodynamic`

Fortran 95, GPL-3.0-or-later (compatible), single-file programs ("Copyright (C) 2019 Sadegh Jafarinik"), last
commits 2021-06-21 and 2020-06-07. Grain-size-specific (Wilcock and Crowe) 1-D gravel morphodynamics with
stratigraphy, with a study site's dimensions and rating curves compiled in (`real*8, dimension(93,15):: qw`). Only
the header was read. **Recommendation: none as code**; the mixed bedrock-alluvial one is relevant to FluvTree's
queued "non-erodible bed with an exponential taper" and is worth reading then.

### `bedload` (R; Brett Eaton, BGC Engineering): transport formulas and the gravel-bed bank erosion model

| Item | Value | Source |
|---|---|---|
| URL | https://github.com/BGC-Engineering/bedload | |
| Language | R, version 2.1.0, last commit 2026-08-11 | `DESCRIPTION`, clone |
| License | **Inconsistent:** `DESCRIPTION` says "License: MIT"; `LICENSE.md` is the GNU GPL version 3. Either is compatible with GPL-3.0-or-later. | both files |

A formula library: `mpm`, `wp` (Wong and Parker; coded as `4 * (t_s - t_crit)^1.5`), `vr` (van Rijn), `yln`, `eb`,
`ec` (Eaton and Church, 2011), `rk` (Recking), `sj` (Smart and Jaeggi), `eh` (Engelund and Hansen, with the
friction factor from Ferguson's resistance law: `0.05 / f * t_s^2.5`), `wc` (Wilcock and Crowe), critical Shields
functions, `u_ferg`.

**Problem 5.** `gbem` (line 1335), the gravel-bed erosion model: the bank is stable while the depth is below a
critical depth set by the Shields stress of the bank's D84 (`shields_c84 <- 0.02`, raised by a rooting depth `H`
through `find_d_crit`); otherwise the channel widens towards the stable width `W_stable <- Q / (d_crit * v_crit)`,
limited by what the flow can carry away in the time step: `min(W_stable - W, v_b / tan(travel_angle * pi / 180))`,
with `v_b` the bed-load volume per unit width. `bank_erode_trc` (line 1427) scales the retreat by flow depth over
terrace height, `erosion * depth / Z`. So: threshold from bank-toe mobility, rate limited by transport capacity,
retreat inversely proportional to bank height. Widening only; no narrowing.

**Recommendation: independent check of formulas; idea source for a transport-limited widening rate.** It is R,
so not a dependency. Its `mpm`/`wp`/`eh` give quick outside numbers for FluvTree's closures, and `gbem` is the
same widening rule as MAST-1D's (DeRego et al., 2020: capacity over bank thickness), from the same group.

### STOCHASIM (Davidson and Eaton) and the UBC Regime Model

`fluvtools/stochasim`: R package 0.1.0 by Sarah Davidson, Brett Eaton, Lucy MacKenzie, Vincenzo Coia (BGC
Engineering), last commit 2024-08-20, "Lifecycle: experimental", not on CRAN (README). **License "CC BY-NC 4.0"
(`DESCRIPTION`): non-commercial, not compatible with GPL-3.0-or-later; the code cannot be incorporated.** An older
`bceaton/stochasim` (R, 2017, no license shown by the search) was not opened.

**Problem 5** (`R/stochasim.R`, `R/revegetate.R`): a sequence of flood hydrographs is passed through one cross
section. Each flood widens it by `gbem` (see the `bedload` package above). If a flood causes no widening, the
channel narrows by `reveg <- rate * (w - width0)`, a fixed fraction (default 0.1) of the excess over a base
width `width_base <- 3 * sqrt(Q_base)`. So: threshold widening in floods, exponential relaxation by vegetation
between them; the same pair of rules as MAST-1D's `WidthChange` and `Narrowing`. No sediment budget.

UBC Regime Model (Eaton, Church and Millar, 2004): no open repository found (source log 19). UNVERIFIED whether
it is distributed other than as the authors' spreadsheet or R scripts.

**Recommendation: none as code (license); independent check of an equilibrium width** only by reading the
papers.

### Landlab river components

Landlab 2.11.0 (PyPI, 2026-04-06), MIT (compatible), Python, alive (pushed 2026-11-23), `pip install landlab` or
conda-forge. Components relevant here, from the component directory list of `master`:

| Component | What it is | Bearing on FluvTree |
|---|---|---|
| `GravelRiverTransporter` (G. Tucker) | Landscape-grid version of GRLP: "The derivation of the transport law is given by Wickert & Schildgen (2019)", channels "instantaneously" at threshold width, valley one cell wide; "solver : string (default "explicit") ... (currently only "explicit" is tested and operational)" (docstring) | Same physics as GRLP on a 2-D drainage network; no backwater, no width state. A check of GRLP-limit behavior on networks. |
| `GravelBedrockEroder` | The same with bedrock abrasion and plucking | relevant to the queued non-erodible bed |
| `NetworkSedimentTransporter` (Pfeiffer, Barnhart, Czuba, Hutton) | "Simulate transport of bed material through a 1-D river network ... Model framework described in Czuba (2018)"; Lagrangian parcels; `_SUPPORTED_TRANSPORT_METHODS = frozenset(("WilcockCrowe",))`; active-layer options | Parcel-based, with flow depth and width given per link; no hydraulics solver, no floodplain, no width evolution. Different method; not comparable cell for cell. |
| `SPACE`, `ErosionDeposition` | 2-D landscape evolution with sediment and bedrock | not a river long-profile model |
| `river_flow_dynamics`, `overland_flow` | 2-D shallow-water solvers | not 1-D |
| `lateral_erosion` (Langston and Tucker) | valley widening by lateral bedrock erosion on a raster | valley walls, not channel banks |
| RiverBedDynamics (Monsalve et al., 2025, GMD 18, 3427) | 2-D bed elevation and grain-size evolution, paired with OverlandFlow | **not present in `master`'s component directory on 2026-11-28** (source log 20); 2-D in any case |

Problems 1 to 6: none of these has a channel-and-floodplain pair of stores, a backwater in 1-D, or an evolving
channel width. **Recommendation: none as dependency; `GravelRiverTransporter` as an outside check of the GRLP
limit on a network; `NetworkSedimentTransporter`'s `NetworkModelGrid` is worth knowing as the community's network
data structure if FluvTree ever wants a CSDMS-standard (BMI) interface.**

### SedFlow (Heimann et al., 2015)

| Item | Value | Source |
|---|---|---|
| Maintainer | Florian Heimann (WSL); copy with GRASS preprocessing at MNiMORPH | `README.md` |
| URL | https://github.com/MNiMORPH/sedFlow (not a fork per the GitHub API) | |
| Language, license | C++; GPL-3.0 (`gpl.txt`, and `fdl.txt` for the documentation); compatible | clone; GitHub license key `gpl-3.0` |
| Alive | Last commit 2015-04-03 | clone |
| Install | `makefile`; no Python interface | file list |

Fractional bed-load transport in steep mountain channel networks (Rickenmann, Recking, Wilcock and Crowe,
Schneider et al., Cheng in `src/*BedloadCapacity.cpp`), rectangular or V-shaped channels of fixed width, sills,
kinematic wave or uniform discharge (`ExplicitKinematicWave.cpp`, `ImplicitKinematicWave.cpp`,
`UniformDischarge.cpp`), strata.

**Problem 1 (the one place SedFlow is directly useful).** The slope scheme is a user choice among interchangeable
classes that take any property (bed elevation, water level, **hydraulic head**) as the quantity differenced:
- `SimpleDownstreamTwoCellGradientWithCenteredValues::calculate`: `return ( (localValue-downstreamValue) / (0.5 *
  (localLength + downstreamLength) ) );` (the drop from a center to the next center: FluvTree's face slope);
- `SimpleThreeCellGradient::calculate`: `return ( (upstreamValue-downstreamValue) / (upstreamLength +
  localLength) );` (the drop from the node above to the node below: **FluvTree's centered slope for a cell
  center**), and `SimpleThreeCellGradientWithCenteredValues`, `SimpleDownstreamTwoCellGradient`;
- at the downstream margin, and for head or water level one cell above it, the bed slope is returned (same line
  in both classes: `... isDownstreamMargin() ) { return riverReachProperties.regularRiverReachProperties.bedslope; }`),
  as FluvTree does at a normal-depth outlet;
- `ReducedWaterEnergyslope*.cpp` then reduces the energy slope for macro-roughness before it drives transport
  (not read).

**Problem 7 (confluences in the slope).** In `SimpleThreeCellGradient::calculate`, where a cell has more than one
upstream cell, a gradient is formed to each upstream cell and they are averaged with a user-chosen weighting
property: `weightedMeanGradient += ( gradients.at(i) * upstreamWeightingValues.at(i) ); ... weightedMeanGradient
/= weightingValuesSum;` (lines 107 to 137). **This is the same construction as the choice awaiting AW in
`analysis-centered-slope/README.md` ("at a confluence each node above counts by its share of their discharge")**,
with the weight left to the user (discharge is one option; UNVERIFIED which the manual recommends).

Problems 2 to 5: not treated (no floodplain, no width evolution). Problem 10: a `maximumFroudeNumber` cap in the
flow-resistance classes.

**Recommendation: independent precedent for the centered energy slope and its confluence weighting; none as
code.** GPL-compatible, but C++ with its own object framework and frozen since 2015.

### REM, the River Erosion Model (Lammers and Bledsoe, 2018, J. Hydrol.)

C++ (Visual Studio solution, Windows executable `REMv0.1.0.exe`), MIT (compatible), https://github.com/rodlammers/REM,
last commit 2020-07-01; no Python interface (R Shiny front end). "An intermediate complexity model for simulating
stream channel evolution at the watershed scale" (README). Network of reaches; bed-material transport from
specific stream power (`qs_calc(omega, omega_c, ...)` in `Transport Functions.cpp`); no backwater.

**Problem 5.** `BankShear` (`Bank Erosion.cpp`, line 20): wall stress from specific stream power by an empirical
fit, `tau_w = 0.83 * pow(omega, 0.65) * 1.5 * fluvial_factor`, adjusted for bend curvature
(`tau_w = tau_w * 2.65 / sqrt(Rc / width)` outside a bend), then an excess-stress law
`E = K * dt * (tau_w - tau_c)`, with `K = 1.6 * pow(tau_c, -0.826) * 1e-6 * k_factor` ("from Simon et al., 2010")
if the user gives none. Mass failure by an embedded BSTEM (`BankFailure`, `BSTEM Functions.cpp`). Widening only;
bank sediment is added to the bed-material load (`bank_sed`). The linear excess-stress law is the same form as
OTTAR's cohesive widening and FluvTree's `W`; the `K(tau_c)` relation of Simon et al. is a candidate default for
`k_w` on cohesive banks (to be checked in the original paper before use).

**Recommendation: none as code; a cross-reference for `k_w`.**

### Elv (Chavarrias and Blom, TU Delft), as released for gravel-sand transitions (Elv-GST)

MATLAB, GPL-3.0 (compatible), https://github.com/csdms-contrib/Elv-GST, last commit 2017-07-03 (the authors'
development copy has moved on since; UNVERIFIED where it lives now). A 1-D research code for mixed-size
morphodynamics with several flow solvers (backwater; `preissmann.m` for unsteady flow), Hirano active layer,
substrate bookkeeping.

- **Problem 1.** Collocated. The backwater is an explicit Euler march upstream of the depth equation, the
  friction term evaluated at the known (downstream) section: `main/backwater_step.m`,
  `H = h - input.grd.dx*(b2*alpha_b*Q^2/Af^2-a2*Q^2/Af+input.mdv.g*Af*ib-Cf*abs(Q)*Q/(R*Af))/(-b1*alpha_b*Q^2/Af^2+a1*Q^2/Af
  + input.mdv.g*Af);` (a compound section of up to three parts, `R = Af1/P1+Af2/P2+Af3/P3`). The Exner update blends
  upwind and downwind differences with an upwind factor, as Parker's does: `main/bed_level_update.m`,
  `etab_new(1,2:nx-1) = etab(1,2:nx-1) - MorFac * dt./cb.* ((UpwFac * ((qb(2:nx-1)-qb(1:nx-2))./(dx)) + (1-UpwFac) *
  ((qb(3:nx)-qb(2:nx-1))./(dx)))./...`; for the unsteady solvers the factor follows the direction of transport
  (`UpwFac = 1-(qbk<0)`).
- **Problem 6.** Upstream: imposed load as a time series (`bc.qbk0`), or periodic (`case 2`, the load leaving
  re-enters); the first cell's balance uses a half cell (`./(dx/2)`). Downstream: water level given to the
  backwater (`H(end) = Hdown`); the last bed cell is updated with an upwind difference.
- **Problem 8.** Split, explicit in the bed, quasi-steady or unsteady flow; a morphological factor `MorFac`.
- Problems 2 to 5: fixed width (`input.grd.B`), no floodplain store, no width evolution.

**Recommendation: none as code; third witness (with AgDegBW and MAST-1D) on problem 1.**

### Codes surveyed more briefly

Claims in this table come from repository metadata (source log 25), from search summaries (logs 22 to 24, 27 to
29), or from my prior knowledge where marked UNVERIFIED. None of these was read at source level.

| Code | Language, license, status | What it is | Recommendation |
|---|---|---|---|
| Parker `1DRiverWFRisingBaseLevelNormal` (in `csdms-contrib/stm`) | C, no license, 2010 | Channel and floodplain as one store: `eta[i] += I*Sinu*(1 + lambig)*(Qtback - Qtfront)*dt/(2.0*dx*Bf*(1-lamp))` (`FindNewEta.c`): sand load divergence spread over the floodplain width `Bf` with `lambig` units of mud deposited per unit of sand, central difference. The `Xi` of order one limit, with fines. | check of the GRLP/SRLP limit with a mud ratio |
| Viparelli and Eke `Channel-geometry` | Excel VBA, MIT, 2021 | Equilibrium bankfull geometry of single-thread sand-bed rivers (GRL, 2021) | independent check of sand equilibrium width and depth |
| Czuba `River-Network-Bed-Material-Sediment` | MATLAB, **no license**, 2019 | Lagrangian parcels on a network (Czuba, 2018); `Gravel_Bed_Dynamics/` variant | none; its maintained descendant is Landlab's `NetworkSedimentTransporter` (MIT) |
| CAESAR-Lisflood (Coulthard) and HAIL-CAESAR (Valters) | C# / C++; HAIL-CAESAR GPL-3.0, pushed 2025-08-12; `tcoulthard/caesar-lisflood` on GitHub has no license file (the model is distributed elsewhere under GPL, UNVERIFIED) | 2-D cellular landscape and reach model; Lisflood-FP flow; lateral erosion by a curvature-based rule; multiple grain sizes | none (2-D, raster; width is emergent, not a state) |
| pyDeltaRCM | Python, MIT, PyPI 2.3.0 (2026-07-30) | 2-D reduced-complexity delta model (weighted random walks of water and sediment parcels) | none for a 1-D profile; an example of a well-packaged, tested geomorphic model (docs, hooks for subclassing) |
| meanderpy (Sylvester) | Python, Apache-2.0, pushed 2026-02-13 | Centerline migration, Howard and Knutson kinematics; fixed width; no sediment budget | none; possible later source of a migration rate if FluvTree ever wants planform |
| RVR Meander (Motta, Abad, Langendoen, Garcia) | C++, license reported "NOASSERTION", 2016 | Meander migration with physically based bank erosion (the CONCEPTS bank algorithms) | none; license to be read before any use |
| `Meander-Centerline-Migration-Model`, `SINUOUS` (CSDMS) | Fortran (no license); Pascal (GPL-3.0) | planform migration | none |
| Delft3D FM / Delft3D 4 (Deltares) | Fortran, open source (GitHub `Deltares/Delft3D`, pushed 2026-11-28; license detected as "NOASSERTION", a mix of GPL/AGPL/LGPL by component, UNVERIFIED) | 1-D, 2-D and 3-D flow and morphology; 1-D network morphology exists in D-Flow FM (UNVERIFIED how complete); bank erosion only as a simple dry-cell rule in 2-D (UNVERIFIED) | none as dependency (very large compiled system); a possible independent check for backwater plus bed change on a network, at high setup cost |
| TELEMAC-MASCARET: MASCARET with COURLIS | Fortran, GPL (UNVERIFIED; not confirmed in this session); helper tools `CNR-Engineering/courlis_tools` (GPL-3.0, 2018) | 1-D Saint-Venant with a 1-D sediment module for reservoirs and rivers (cross-section based) | none; alternative independent check |
| Arrakis (Souille) | Fortran, GPL-3.0, pushed 2026-10-07 | "unsteady trans-critical flow with non-cohesive sediment transport in rivers ... finite Volume methods for the Saint-Venant-Exner equations in 1D channel with variable rectangular cross sections" (README) | the open code to look at if FluvTree takes up problem 10 (transcritical flow); not read |
| BASEMENT (ETH VAW), BASEchain 1-D | C++, **freeware, closed** (v3 paper title: "a modular freeware"); reported "in transition to open source" | 1-D and 2-D Saint-Venant-Exner | none until open |
| HEC-6, HEC-6T, HEC-RAS sediment | closed or agency-distributed executables; no source located | quasi-steady step backwater with Exner; the lineage of the standard-step-plus-bed-change design | manual-level reference only (another agent's report may cover HEC-RAS hydraulics) |
| SRH-1D (USBR) | executable and manual free to download; source not public (UNVERIFIED) | 1-D steady or unsteady flow with sediment; width change by minimization or bank rules (UNVERIFIED) | none |
| CONCEPTS (USDA-ARS, Langendoen) | executable and manual; no source | 1-D unsteady flow, graded sediment, mechanistic bank erosion and failure; the best-known 1-D width-adjustment code | none as code; its manual is the reference for process-based bank retreat in 1-D |
| UMHYSER-1D (AlQasimi and Mahdi, Polytechnique Montreal) | availability not stated | 1-D unsteady sediment model with bank stability by angle of repose | none |
| BedloadWeb (Recking, INRAE) | web application, "Version 5 - January 2026"; no source found | bed-load formula calculator and field data base | manual check of a formula value; not scriptable |
| `hydReng` (R, CRAN) | R; license not checked | hydraulic engineering functions incl. Meyer-Peter and Mueller, Smart and Jaeggi | none |
| `jtgilbert/dynamic-stress-partitioning` | Python, GPL-3.0, 2024 | a surface-based fractional transport formula | none (not FluvTree's formulas) |
| `ZhiLiHydro/stochasticBankErosionModel` | Fortran, MIT, 2023 | stochastic bank erosion | not opened |
| Dunne and Jerolmack; Francalanci et al.; Bolla Pittaluga, Tambroni; Parker et al. (2011); Eke et al. (2014) | **no public code found** (source log 28) | width closures published as equations | reimplement from the papers; Eke et al. (2014) exists in code only inside Viparelli's `MAST_sf.xlsm` (above) |
| Lauer and Parker (2008) floodplain exchange | no separate public code found | theory implemented in both MAST-1D codes | see MAST-1D |
| `sedtrans`, `pysedtrans`, `bedload`, `sediment-transport` (Python) | **do not exist on PyPI** (source log 11); no maintained Python bed-load formula library found | | none: FluvTree's own closures are, as far as this search found, the only packaged Python implementation of these laws with an implicit solver around them |

## Across the codes: how each problem of the brief is handled

**Problem 1 (where the friction slope lives).** Every 1-D morphodynamic code read here (MAST-1D 2.0, sand
MAST-1D, AgDegBW, Elv) is collocated: depth, stress and load at the same node, the stress from that section's own
depth and velocity (equivalently its own friction slope), and no averaging of friction slope between sections
for the sediment. The backwater itself uses an average over the reach (average conveyance in MAST-1D; the mean of
the right-hand side at both ends in AgDegBW), but that reach value is discarded once the depths are known. What
suppresses the odd-even mode in all of them is **upwinding of the load divergence**: full upwind in the MAST-1D
codes, a blend `alphau` (Parker) or `UpwFac` (Elv) elsewhere. None stores load at faces. SedFlow is the one code
that differences the hydraulic head as FluvTree now does, offering both the two-cell (face) and three-cell
(center) forms. So FluvTree's face-centered capacity with energy-line slopes is not what the community does; the
community's scheme is of the kind the brief records as "stable but one-sided and inaccurate" (first order); that
reading is mine, a hypothesis, not a tested equivalence. The 3.5 %
width alternation that remains in FluvTree has no counterpart to copy a cure from; the standard cure elsewhere
would be a small upwind weight on the flux.

**Problem 2.** No code has unlike sections meeting at a face, because none has faces.

**Problem 3.** The Lauer and Parker framework, in both MAST-1D codes: bed material travels in the channel only;
the floodplain receives (a) overbank deposition proportional to the floodplain's discharge times the
concentration of the layer above the banks from a Rouse profile with reference level 0.05, times a calibrated
"floodplain number", and (b) point-bar material by migration, in exchange for its own full thickness. Nothing
returns from floodplain to channel with returning water; floodplain sediment returns only by bank erosion.

**Problem 4.** Three precedents: MAST-1D 2.0's `Avulsion` (re-cut the channel one substrate spacing deep, hand the
fill to the floodplain); sand MAST-1D's sheet-flow branch with a floor on bank height (`find_depth`, `compute`);
MAST-1D 2.0's cap of widening at a valley margin. No code has a minimum channel of grain scale.

**Problem 5.** Four families: (i) excess bank stress, linear (OTTAR cohesive, REM `BankShear`); (ii) entrainment
or sideways bed load off the bank (OTTAR noncohesive, Eke et al. in `MAST_sf`); (iii) transport capacity of the
bank toe over bank thickness (DeRego et al. in MAST-1D 2.0; Eaton's `gbem`); (iv) optimization (OTTER).
Narrowing: sideways bed-load or suspended flux to the banks (OTTAR), vegetation encroachment at a rate constant
(MAST-1D 2.0, `MAST_sf`, STOCHASIM). Only `MAST_sf` derives migration (exchange) and width change from the same
two bank rates.

**Problem 6.** Upstream: imposed feed entering the first cell's balance everywhere (ghost value in AgDegBW, a
"control node" multiplier in MAST-1D 2.0, a time series or a periodic condition in Elv). Downstream: fixed water
level (AgDegBW, Elv, MAST-1D `SetBoundary`) or normal depth found by iteration (MAST-1D), with the last bed node
either free with a one-sided difference or fixed (sand MAST-1D).

**Problems 7 to 10.** Junctions: only SedFlow (weighted mean of gradients to each upstream cell) and REM are
networks; neither solves a backwater through a junction. Coupling: every code read is split and explicit;
**none solves flow and bed implicitly together, so FluvTree's coupled Newton solve has no open counterpart among
these codes**, and none offers a speed lesson beyond vectorization (they loop over nodes). Transcritical flow:
refused (AgDegBW), capped (SedFlow), or ignored; Arrakis is the open exception, not read.

## Recommendations, in order of value

1. **MAST-1D (both versions) is the code to set FluvTree beside.** It already has the two stores, the migration
   exchange, the Rouse layer above the banks, the width state, the valley cap and a filled-channel rule. Sand
   version: MIT, portable (VBA to Python by hand). Gravel version: Python but unlicensed; a note to Wes Lauer
   asking for a license would open it. Neither can be a dependency. Suggested check: FluvTree's
   `closure.load_above` against `RouseFractionSuspendedLoadAboveFloodplainLevel` for the same settling velocity,
   shear velocity and bank height (both use 0.05).
2. **AgDegNormal / AgDegBW as the standard benchmark** for the fixed-width gravel solver with backwater (compile
   the C from `csdms-contrib/stm` locally; do not redistribute).
3. **OTTAR as a single-cell check of the width law**, and Viparelli and Eke's equilibrium calculator as a check
   of the sand equilibrium geometry.
4. **SedFlow as precedent** for head-based centered slopes and discharge-weighted confluence gradients (cite
   Heimann et al., 2015).
5. **No dependency is available.** There is no pip-installable library of bed-material transport formulas, and no
   open 1-D code with channel-floodplain stores, evolving width and an implicit coupled solve.

## Not done

- MAST-1D 2.0's manual PDFs and Read the Docs pages were not read; `MAST_eng.xlsm`, `MAST_fix.xlsm` and the
  equilibrium workbooks' macros were not read.
- Nothing was run: no benchmark of FluvTree against any of these codes was made.
- GitLab, Zenodo and journal supplements were not searched (source log 35); HEC-RAS, BASEMENT, SRH-1D, CONCEPTS,
  Delft3D and Courlis are reported from metadata and search summaries only.
- Lauer and Parker (2008), Lauer et al. (2016), DeRego et al. (2020), Eke et al. (2014) and Viparelli and Eke
  (2021) were not opened; statements about them rest on the code and its comments.
