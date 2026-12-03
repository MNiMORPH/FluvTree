STATUS: COMPLETE

# Bed-change benchmark at fixed width, no floodplain: FluvTree vs D-Flow FM 1D

Started 2026-12-03. Log in order; every number pasted from a command (script named).

## Log

### 0. Proposals awaiting Andy's decision (the main session relayed that none is confirmed)

Update, relayed later from the main session (Andy: "whatever the good default delf settings are for dflow, that
sounds good to me"): D-Flow FM's own defaults are to be used where matching FluvTree does not dictate a value,
and the flow-benchmark choices (100 m nodes, 30-day spin-up) are accepted on that basis. Section 4 labels every
D-Flow FM setting. The new choices below (width, rise, output times, MorFac, the 200 m baseline) remain proposals.

From the flow benchmark, carried over: node spacing 100 m in D-Flow FM; a hydrodynamic spin-up of about
30 days before the bed moves (here MorStt = 821 x DtUser = 2590879 s, so that the map times fall on whole
model years); constant boundaries. (The 0.001 m bank step and the bankfull start do not arise: no floodplain.)
New here:
- channel width B_CH = 2419.839098914469 m, the channel width of the flow cases;
- base-level rise of case A: 3.0 m above the normal water level;
- one year = 365.25 days = 31557600 s, in both models;
- output times 1, 5, 20, 50, 200 yr;
- FluvTree: cells of 2 km and 500 m, last node 200 km resp. 201.5 km, base level at 202 km (as the flow
  cases); step 0.05 yr handed to `evolve` (it may substep);
- D-Flow FM: wall height TOP = 50 m above the initial bed (the section table), IniSedThick = 100 m, MorFac 1000
  for all cases and 100 for case A (to 20 yr only, for cost), node spacing 100 m and 200 m (case A, MorFac 1000);
  DtUser = YR / 10000 = 3155.76 s (D-Flow FM requires the map interval to be a multiple of it);
- bed-slope effect on bed load switched off in D-Flow FM (`ISlope = 1`): FluvTree has none.

### 1. The two models side by side (what is the same, how verified, what is not)

| item | FluvTree (tier 1) | D-Flow FM 1D (this build) | same? |
|---|---|---|---|
| transport law | `SandClosure._unit_sediment_discharge`: q_s = 0.05 / C_f sqrt(R g D) D tau*^2.5, C_f = g n^2 / R_h^(1/3), tau* = R_h S_f / (R D) | `tranb1.f90`: th = (u/C)^2 / (delta D), q_s = 0.05 ACal (C^2/g) D^1.5 sqrt(g delta) th^2.5, C = R_h^(1/6)/n (`get_chezy.f90`), SusFac 0 | formula: yes with ACal = 1 (`verify_formulas.py`, below); in the running model ACal = 1.007819 is needed (section 6) |
| grain size, densities, g | D 0.5 mm, rho_s 2650, rho 1000, g 9.805 | SedDia 5e-4, RhoSol 2650, Rhomean 1000, Ag 9.805 | yes (inputs) |
| porosity | lambda_p 0.35 (storage (1 - lambda_p) b dz) | CDryB = 0.65 x 2650 = 1722.5 kg/m3 (bed change = mass / CDryB) | yes (inputs) |
| resistance | Manning n 0.035 with R_h = b h / (b + 2 h) (closure `hydraulic_radius=True`) | Manning n 0.035, Chezy from R = A / P of the tabulated section, P = b + 2 h | yes in form; R_h on both sides |
| flow equation | steady energy equation, standard step, u = Q / (b h), recomputed on every Newton iterate | unsteady Saint-Venant (momentum), run to quasi-steady between bed updates | NO: energy vs momentum; flow benchmark measured 1.4 mm at normal flow, see section 5 |
| slope in the transport | friction slope at the node's section | velocity and Chezy at the node | equivalent through Manning (u/C)^2 = R_h S_f |
| where transport is evaluated / passed | capacity of the node's own section leaves through its downstream face (upwind) | at nodes, passed to links (bed load upwind by default) | same idea, not checked line by line |
| width receiving the deposit | b (valley width set equal to b, `b_engineered` = b) | main section b; the zw table has only width b up to 50 m | yes |
| intermittency | 1 | none (constant Q) | yes |
| bed-slope effect | none | switched off (`ISlope = 1`) | yes |
| upstream sediment boundary | network `Q_s_0` through the head face of the node at x = 0 | `IBedCond = 5`, transport excl. pores per unit width = Q_s0 / b from `river.bcm` at node `up` (x = 0) | intended same; checked by the mass balance |
| downstream sediment boundary | bed fixed at z_bl = 0 at x_bl = 202 km; the last cell (199 to 201 km on 2-km cells) passes its capacity out | last node at x = 202 km is an ordinary cell; its bed is free (default boundary, made free where transport leaves) | NO: about 1 km of domain and a fixed vs free outlet bed |
| downstream water level | at x_bl = 202 km exactly | `waterlevelbnd` at node `down`; default Izbndpos = 0 places it outside the last node: in the flow benchmark the last node stood 0.0018 m (normal flow) to 0.0499 m (drawdown) off the imposed level | NO, quantified there |
| upstream domain end | head cell from x = -1 km to 1 km (2-km cells) | first node at x = 0 with a half cell | about 1 km |
| time stepping | implicit BDF2 Newton, step 0.05 yr (may substep), quasi-steady flow | bed updated every hydrodynamic step (its length set by CFLMax = 0.7; not measured here), bed change times MorFac | NO; MorFac effect measured on case A |

Transport-law check, `PYTHONPATH=../../src python verify_formulas.py` (output `verify_formulas_output.txt`), pasted:

             S      h [m]    R_h [m]   u [m/s]    q_s FluvTree  q_s FluvTree Qs/b       q_s Delft  rel. diff
      5.00e-05    6.83858    6.80014   0.72515 3.867214820e-05    3.867214820e-05 3.867214820e-05   0.00e+00
      1.00e-04    5.55230    5.52694   0.89314 1.215846323e-04    1.215846323e-04 1.215846323e-04   4.46e-16
      1.50e-04    4.91535    4.89546   1.00888 2.375834911e-04    2.375834911e-04 2.375834911e-04   0.00e+00
      3.00e-04    3.99129    3.97817   1.24246 7.465820645e-04    7.465820645e-04 7.465820645e-04   2.90e-16
      6.00e-04    3.24113    3.23248   1.53002 2.345489169e-03    2.345489169e-03 2.345489169e-03  -3.70e-16

The unit loads agree to rounding (relative difference at most 4.46e-16) with ACal = 1.

### 2. D-Flow FM: two more gfortran fixes needed by 1D morphology output (2026-12-03)

The first trial of `delft_bedchange.py` (case0, `years=2 spin_days=0.2`) stopped twice before the first time
step, each found with `gdb` on a release build now compiled with `-O2 -g -fbacktrace` (same code, symbols):
1. "MapInterval (Step) = 31557.6 should be multiple of DtUser = 3600": input, fixed in the script
   (DtUser = YR/10000, spin-up a multiple of it).
2. Segmentation fault in `unc_write_map_filepointer_ugrid` (`unstruc_netcdf.f90:7613`, then `:6251`). The
   map writer counts the 1D cross-sections by scanning `network%crs%cross` until `crossindx == 0`, and the
   table height by scanning `network%CSDefinitions%CS` until `levelscount == 0`; both arrays have an
   uninitialized tail (gdb: `nCrs = 2023` while `network%crs%count = 2022`, array size 4000). Fixed in the clone:
   `nCrs = network%crs%count`, `jmax` from the written tables `network%crs%cross(i)%tabdef%levelscount`, and
   the write loop bounded by `jmax` (map writer and restart writer). The debug build (`-O0`) had not crashed
   there. Patch file updated: `~/models/Delft3D-build/gnu-patches.diff`; binary reinstalled in
   `~/models/Delft3D-install/bin/dflowfm`.

### 3. D-Flow FM settings found while setting up (2026-12-03)

- `MorStt` is read in the MDU's time unit (`Tunit = S`), not in minutes: the dia file of a trial printed "Bed
  level updates start after (Tunit=S) : 0.2630E+03" for `MorStt = 262.98` that had been meant as minutes. The
  script now writes `MorStt` in seconds.
- Morphological time-step limit (`MorCFL`, default 1): with it on, the trial's time step was 0.012602612571657517
  s at t = 266.6 s (gdb, `__m_flowtimes_MOD_dts`), against 68.60347826087127 s without morphology at the same
  wall time. Cause, from the source: `fm_mor_maxtimestep.f90:91` limits dt by `dzbdtmax * ba(k) / outflux`, with
  `ba` the flow cell area; for 1D nodes `ba` is dx x `Uniformwidth1D` (default 2 m): the map variable
  `mesh1d_flowelem_ba` is 200.0 m2 at 100 m spacing, while the morphology itself uses `ba_mor` = dx x the
  section's width (`m_fm_update_crosssections.f90:331-350`). So the default limit is about b / 2 = 1210 times too
  strict for this section. Set `MorCFL = 0` ("set to match FluvTree" is not the reason; the reason is that the
  default limit is computed from the wrong area in 1D, per the source lines above).
- Cost, measured on 0.365 day (31557.6 s) of flow without morphology: 27.46 s of computation
  (`river.dia`, scratchpad speed test).
- Cross-section shift: with one definition per node at relative levels (0, 50 m) and the bed given by each
  location's `shift`, a 9000 s trial with the sediment model on (bed update not yet started) set
  `mesh1d_mor_bl` to 0.0 at 2020 of 2021 nodes from the first map on, while the same run without the sediment
  model kept the bed (largest depth 4.99 m against 9.10 m with it, and a discharge growing to 162886 m3/s
  downstream). Cause, from the source: `m_fm_update_crosssections.f90`, called every step, sets
  `network%crs%cross(c)%bedLevel = cdef%height(1)` with the comment "TODO: check if we need to include
  network%crs%cross(c)%shift", i.e. it drops the shift. Fix in the input: absolute levels in each definition
  and shift 0. With that the 9000 s trial keeps the bed (largest absolute bed change 0.0) and its depths
  follow the run without sediment (4.915 to 5.437 m).
- CORRECTION to `../analysis-delft-benchmark/REPORT.md` section 6: that smoke test used a shift, so its bed
  changes (bed ending near 0 m along the reach, +7.92 m at 19.6 km) are this artifact, not morphology. A note
  is appended there.

### 4. Every D-Flow FM setting, labeled (Andy, relayed: use D-Flow FM's defaults and Deltares' recommended practice wherever matching FluvTree does not dictate a value)

Labels: "default" = left at D-Flow FM's default (not written, or written with the default value);
"match" = set to make the problem the same as FluvTree's (why); "needed" = required by D-Flow FM for this
kind of model or by the build (why). I found no Deltares recommendation document in the tree for these
settings, so none is labeled "Deltares recommendation".

| setting | value | label |
|---|---|---|
| network, 1 branch, nodes every 100 m (200 m in one variant) | | match (resolution; 100 m accepted with the flow benchmark) |
| cross-section type `zwRiver`, one per node, absolute levels, shift 0 | | needed (1D morphology needs a unique definition per node; the shift is dropped by the bed update, section 3) |
| section: width B_CH at the bed and at TOP = 50 m above it | | match (rectangular channel, no floodplain, walls that contain water and sediment) |
| friction: Manning 0.035, section Main | | match |
| `CFLMax` 0.7 | 0.7 | default |
| `Conveyance2D` -1 | -1 | needed (the default stopped the run: "bed-level type and conveyance type do not match"; the tree's own 1D test model uses -1) |
| `BedlevType` 1 | 1 | as the tree's 1D test model (its effect with 1D cross-sections not tested) |
| `Ag` 9.805, `Rhomean` 1000 | | match (FluvTree's g and rho) |
| `Izbndpos` | 0 | default (places the water-level boundary outside the last node; flow benchmark measured the effect) |
| initial condition: water depth h_n everywhere | | match (starting from the normal-flow state FluvTree starts in) |
| hydrodynamic spin-up 821 x DtUser = 2590878.96 s (MorStt) | | match (FluvTree's flow is steady from t = 0; D-Flow FM's starts from rest) |
| `DtUser` = YR / 10000 = 3155.76 s, `DtMax` 600 s, `DtInit` 10 s | | needed (map times must be multiples of DtUser) / default-like values from the tree's test model |
| `Sedimentmodelnr` 4 (morphology module) | 4 | needed |
| `SedTyp` bedload, `TraFrm` 1 (Engelund-Hansen), `ACal` 1, `SusFac` 0 | | match (FluvTree's law; `verify_formulas.py`) |
| `SedDia` 5e-4, `RhoSol` 2650, `CDryB` 1722.5 | | match (D, rho_s, porosity 0.35) |
| `IniSedThick` 100 m | | match (no limit on erosion, as FluvTree has none) |
| `MorFac` 1000 (and 100 on case A) | | proposal (cost); its effect is measured on case A |
| `MorStt` = spin-up, in seconds | | match (see spin-up) |
| `BedUpd`, `MorUpd` true | | default |
| `ISlope` 1 (no bed-slope effect) | 1 | match (FluvTree has no bed-slope term; D-Flow FM's default is 2, Bagnold) |
| upstream `IBedCond` 5 with a `.bcm` table, rate = supply / B_CH | | match (FluvTree prescribes the supply) |
| downstream bed boundary | default 1, which the code turns free where transport leaves | default |
| `MorCFL` 0 | 0 | needed (default 1 computes the limit from a 2 m wide flow area in 1D, section 3) |
| `UpwindBedload` | yes | default (dia: "Upwind scheme for bedload : YES") |
| `Pure1D` | no | default (dia: "Pure1D for morphodynamics : NO") |
| `SedThr` 0.5 m, `DensIn` yes, `Thresh` 0.1 m, `UpdInf` no, `EqmBc` | | default (dia file of the trial); no effect expected for one bed-load fraction in a channel 4.9 m deep (not tested) |

### 5. Case 0 (equilibrium), FluvTree

`PYTHONPATH=../../src python fluvtree_bedchange.py` (output `fluvtree_bedchange_output.txt`): on both grids the
bed does not move: "bed change max +0.0000 m, min +0.0000 m" at 1, 5, 20, 50 and 200 yr, stored solid volume
0.000000e+00 m3, supplied minus out at most 3.576279e-07 m3 in magnitude. The downstream water level is the
normal depth h_n = 4.915351832199288 m above z_bl = 0 at x_bl and the supply is Q_s,eq = 0.574913821103347 m3/s
(`verify_formulas.py`, `fluvtree_bedchange.py`).

D-Flow FM runs: `./run_delft_all.sh` (all five in parallel: case0, caseA and caseB at MorFac 1000 and 100 m;
caseA at MorFac 100 to 20 yr; caseA at MorFac 1000 and 200 m). Cases A and B were started together with case 0
for time; they are compared only after case 0 holds.

### 6. Making D-Flow FM's transport equal FluvTree's at the model level (2026-12-03)

The formulas agree to rounding (section 1), but the first runs did not. Measured on the 200 m case A run at the
end of the spin-up (`mesh1d_sxtot` at node 300, uniform flow there: depth 4.915359 m, `mesh1d_ucmag`
1.0088802576065063 m/s, against FluvTree's normal depth 4.915351832199288 m): transport 2.52081e-4 m2/s against
FluvTree's 2.375834911e-4, i.e. 6.1 % more.
1. Water density. In the morphology D-Flow FM uses `rhowat`, the density of its equation of state (default
   `Idensform = 2`, UNESCO, with background salinity 30 psu and temperature 20 deg C, `m_physcoef.f90:151-161`),
   not `Rhomean`. Set `Idensform = 0` (uniform, = `Rhomean` = 1000): label "match" (FluvTree's rho = 1000).
2. After that, a short run (case 0 at 200 m, 18000 s, scratchpad) gave D-Flow FM's transport at nodes 500 to
   849 (x = 100 to 170 km, depth 4.91535 to 4.91599 m) as 0.992242 (min 0.992231, max 0.992316) times the
   Engelund-Hansen formula evaluated at the same node's depth and velocity with R_h and rho = 1000. The
   transport routine is passed a Chezy value rebuilt at the node from a roughness length
   (`fm_erosed.f90:774`, `chezy = sag * log(h1 / ee / z0rou) / vonkar`, z0 averaged from the links), not the
   Manning Chezy of the section; hypothesis, not tested: this reconstruction is the 0.78 %. Compensated with
   `ACal = 1 / 0.992242 = 1.007819`: label "match (compensates a measured factor; exact only at this depth)".
   Because a log-law Chezy and a Manning Chezy change differently with depth, the two transports will not agree
   exactly in the backwater; that difference is measured below where the runs allow.

All D-Flow FM runs were restarted with both changes (`./run_delft_all.sh`, now six runs, adding case 0 at 200 m
for an early check of case 0).
- Cost under a shared machine: the load average was 36 to 42 on 16 cores (`uptime`; another user's
  processes `fm1dovb` and others), and each dflowfm got about 36 % of a core (`ps`). At that rate the 100 m runs
  would take far longer than planned, so the baseline is now 200 m nodes (proposal: node spacing 200 m in place
  of 100 m for the D-Flow FM baseline, cost), with case A also at 100 m for the spacing comparison and case A at
  MorFac 100 (20 yr) at 200 m. Runs: `run_delft_all.sh` (rewritten to this set).

### 7. Case 0 (equilibrium), D-Flow FM: first look (200 m, MorFac 1000, map file read while running)

At the end of the spin-up the transport at the head is 2.375815e-04 m2/s (FluvTree 2.375834911e-04) and the depth
4.9154 m over the first 60 km; it ranges 4.9154 to 4.9446 m along the reach (the larger depths near the outlet,
where the boundary level is placed outside the last node). Bed change since the start of morphology:
1 yr: largest +0.0184 m at x = 202.0 km; 2 yr: +0.0225 m at 202.0 km (deposition at the outlet);
3 yr: largest |dz| 0.06 m at 76.2 km (first 60 km within 0.0002 m); 4 yr: +0.067 m at 103.0 km and -0.03774 m at
90.8 km, with the transport at x = 100 km 1.894251e-04 m2/s; 8 to 24 yr: largest rise 0.07 to 0.10 m near the
outlet, largest fall -0.034 to -0.066 m at 137 to 201 km. So case 0 does NOT hold in D-Flow FM at MorFac 1000:
a disturbance of several centimeters appears mid-reach between 2 and 3 yr and travels downstream at about
27 km/yr (76.2 km at 3 yr, 103.0 km at 4 yr). Hypotheses, not yet tested: (1) MorFac 1000 is too large for the
explicit coupling of bed and flow; (2) the outlet boundary placement. Test of (1): case 0 at MorFac 100
(`delft_bedchange.py case0 morfac=100 dx=200 years=20`), started.

Transport after the two changes (inline script, output `transport_ratio_caseA_output.txt`; D-Flow FM `mesh1d_sxtot` against FluvTree's formula at the same node depth and velocity, case A at 200 m, end of spin-up), pasted:

    Case A, 200 m, end of spin-up: D-Flow FM transport / FluvTree formula at the same node depth and velocity (FluvTree ACal-free)
    x   20.0 km depth 4.9154 m u 1.0089 m/s ratio 0.99999
    x  100.0 km depth 4.9157 m u 1.0088 m/s ratio 0.99999
    x  160.0 km depth 5.0781 m u 0.9768 m/s ratio 1.00035
    x  180.0 km depth 5.8168 m u 0.8535 m/s ratio 1.00163
    x  190.0 km depth 6.6199 m u 0.7502 m/s ratio 1.00259
    x  196.0 km depth 7.2333 m u 0.6866 m/s ratio 1.00314
    x  200.0 km depth 7.6849 m u 0.6463 m/s ratio 1.00347
    x  201.8 km depth 7.8974 m u 0.6289 m/s ratio 1.00361

So the transport laws agree to 1e-5 at the normal depth and D-Flow FM's is up to 0.36 % larger at 7.9 m depth in the backwater (the log-law Chezy hypothesis predicts a difference that grows with depth; not tested further).

### 8. MorFac and case 0 (2026-12-03)

Case 0 at 200 m, read from the running map files (inline script; `mesh1d_mor_bl` minus its value at the end of
the spin-up):

    MorFac 100:  t 1 yr: max +0.0159 m at 202.0 km;  2 yr: +0.0198 at 202.0;  3 yr: +0.0216 at 202.0;
                 4 yr: +0.0226 at 202.0;  5 yr: +0.0234 at 202.0 km; smallest change +0.0000 m
    MorFac 1000: t 1 yr: +0.0184 at 202.0;  2 yr: +0.0225 at 202.0 (min -0.0004 at 47.6 km);
                 3 yr: +0.0600 at 76.2 km, min -0.0449 at 67.8 km;  4 yr: +0.0670 at 103.0, min -0.0377 at 90.8;
                 5 yr: +0.0660 at 132.2, min -0.0341 at 125.6;  6 yr: +0.0871 at 200.8, min -0.0348 at 153.6
    MorFac 1000, later: largest fall -0.0525 to -0.0789 m at 123 to 137 km from 14 to 84 yr; mean bed change
                 -0.00321 m (14 yr), -0.01386 (44 yr), -0.02370 m (84 yr)

Measured: at MorFac 100 the bed holds except at the outlet node, where it rises by about 2 cm in 5 yr; at MorFac
1000 a disturbance of several centimeters forms mid-reach between 2 and 3 yr and the mean bed then falls
steadily. Interpretation: MorFac 1000 is too large here (hypothesis (1) of section 7 supported; the mechanism
in D-Flow FM's coupling not examined). Proposal: MorFac 100 for the comparison; at the current machine load
that limits the runs to 50 yr (case 0, A, B at 200 m: `tag=y50`), with case A at 100 m nodes to 5 yr for the
node-spacing comparison, and the MorFac 1000 runs to 200 yr kept only to show the MorFac effect. The run at
MorFac 1000 and 100 m nodes was stopped. The outlet rise at MorFac 100 is the boundary placement (the outlet node
stands above the imposed water level, section 7 of the flow benchmark), hypothesis.

Case 0 at MorFac 100, 200 m, to 20 yr (`compare_bedchange.py`, interim, rows pasted):

     case0      1         D mf100_dx200 vs FT dx2000   101    0.0141    0.0000   200.0    0.0159    0.0000
     case0      1          D mf100_dx200 vs FT dx500   404    0.0155    0.0000   201.5    0.0159    0.0000
     case0      5         D mf100_dx200 vs FT dx2000   101    0.0222    0.0005   200.0    0.0234    0.0000
     case0      5          D mf100_dx200 vs FT dx500   404    0.0231    0.0005   201.5    0.0234    0.0000
     case0     20         D mf100_dx200 vs FT dx2000   101    0.0260    0.0045   200.0    0.0266    0.0000
     case0     20          D mf100_dx200 vs FT dx500   404    0.0265    0.0046   201.5    0.0266    0.0000
     case0      1    D mf100_dx200   3.930962e+05   1.814290e+07   1.771567e+07  -3.4134e+04 -1.88e-03   190.56    187.10
     case0      5    D mf100_dx200   1.117568e+06   9.071450e+07   8.955389e+07  -4.3046e+04 -4.75e-04   178.47    175.37
     case0     20    D mf100_dx200   2.455520e+06   3.628580e+08   3.603584e+08  -4.4130e+04 -1.22e-04   154.73    153.45

Measured: the bed holds over most of the reach (median |dz| against FluvTree 0.0000 to 0.0046 m) but a deposit grows at the outlet (largest change 0.0159 m at 1 yr, 0.0266 m at 20 yr; stored solid volume 2.455520e+06 m3 at 20 yr, 0.68 % of the 3.628580e+08 m3 supplied) and its half-height front moves upstream (190.56 km at 1 yr, 154.73 km at 20 yr). Hypothesis: the outlet node stands above the imposed level because the boundary is placed outside it (`Izbndpos = 0`), so the flow there is slightly deeper than normal and carries less. Test: the same run with `Izbndpos = 1` (`tag=izb1 izbndpos=1`), started.

### 9. Results (2026-12-03)

All runs finished with "dflowfm exit code 0" (`delft_*_output.txt`). Comparison: `python compare_bedchange.py`,
full output `compare_bedchange_output.txt` (column definitions printed above each table there). The baseline is
D-Flow FM at MorFac 100 and 200 m nodes to 50 yr (`*_mf100_dx200_y50`) against FluvTree at 500 m cells; FluvTree at
2 km, D-Flow FM at MorFac 1000 (to 200 yr), at 100 m nodes (case A, 5 yr) and with `Izbndpos = 1` (case 0, 20 yr)
are the sensitivity runs. No D-Flow FM result at MorFac 100 exists beyond 50 yr (cost).
D-Flow FM's own diagnostic for case B at MorFac 1000: 2401553 warnings "Bed change exceeds 5.0 % of waterdepth"
(first after 18910 time steps at x = 0), none in any MorFac 100 run (`grep -c` on the dia files; the 302 MB dia
file was compressed to `work_caseB_mf1000_dx200/output/river.dia.gz`).

Table 1, rows of the baseline and the sensitivity pairs (all rows in `compare_bedchange_output.txt`):

      case      t                             A vs B     n   max|dz|   med|dz|    at x  max dz_A  max dz_B
     case0      1     D mf100_dx200_izb1 vs FT dx500   404    0.0078    0.0000   201.5    0.0080    0.0000
     case0      1      D mf100_dx200_y50 vs FT dx500   404    0.0155    0.0000   201.5    0.0159    0.0000
     case0      1 D mf1000_dx200 vs D mf100_dx200_y50  1011    0.0025    0.0000   202.0    0.0184    0.0159
     case0      1              FT dx500 vs FT dx2000   101    0.0000    0.0000     0.0    0.0000    0.0000
     case0      5     D mf100_dx200_izb1 vs FT dx500   404    0.0116    0.0003   201.5    0.0117    0.0000
     case0      5      D mf100_dx200_y50 vs FT dx500   404    0.0231    0.0005   201.5    0.0234    0.0000
     case0      5 D mf1000_dx200 vs D mf100_dx200_y50  1011    0.0639    0.0050   132.2    0.0660    0.0234
     case0      5              FT dx500 vs FT dx2000   101    0.0000    0.0000     0.0    0.0000    0.0000
     case0     20     D mf100_dx200_izb1 vs FT dx500   404    0.0132    0.0023   201.5    0.0133    0.0000
     case0     20      D mf100_dx200_y50 vs FT dx500   404    0.0265    0.0046   201.5    0.0266    0.0000
     case0     20 D mf1000_dx200 vs D mf100_dx200_y50  1011    0.0692    0.0108   148.6    0.0925    0.0266
     case0     20              FT dx500 vs FT dx2000   101    0.0000    0.0000     0.0    0.0000    0.0000
     case0     50      D mf100_dx200_y50 vs FT dx500   404    0.0277    0.0106   201.5    0.0278    0.0000
     case0     50 D mf1000_dx200 vs D mf100_dx200_y50  1011    0.0864    0.0265   131.8    0.0712    0.0278
     case0     50              FT dx500 vs FT dx2000   101    0.0000    0.0000     0.0    0.0000    0.0000
     case0    200              FT dx500 vs FT dx2000   101    0.0000    0.0000     0.0    0.0000    0.0000
     caseA      1      D mf100_dx200_y50 vs FT dx500   404    0.0073    0.0000   189.0    0.2946    0.2946
     caseA      1 D mf1000_dx200 vs D mf100_dx200_y50  1011    0.0175    0.0006   168.8    0.2957    0.2946
     caseA      1 D mf100_dx100 vs D mf100_dx200_y50  1011    0.0012    0.0000   180.8    0.2958    0.2946
     caseA      1              FT dx500 vs FT dx2000   101    0.0110    0.0002   192.0    0.2946    0.2899
     caseA      5      D mf100_dx200_y50 vs FT dx500   404    0.1397    0.0013   198.5    1.4063    1.3864
     caseA      5 D mf1000_dx200 vs D mf100_dx200_y50  1011    0.4790    0.0109   197.2    1.4337    1.4063
     caseA      5 D mf100_dx100 vs D mf100_dx200_y50  1011    0.0433    0.0002   197.2    1.4190    1.4063
     caseA      5              FT dx500 vs FT dx2000   101    0.1532    0.0025   200.0    1.3864    1.3190
     caseA     20      D mf100_dx200_y50 vs FT dx500   404    0.0587    0.0111   201.5    2.5871    2.5108
     caseA     20 D mf1000_dx200 vs D mf100_dx200_y50  1011    0.0998    0.0246   168.6    2.6811    2.5871
     caseA     20              FT dx500 vs FT dx2000   101    0.0468    0.0110   200.0    2.5108    2.4126
     caseA     50      D mf100_dx200_y50 vs FT dx500   404    0.0738    0.0293   201.5    2.7835    2.6985
     caseA     50 D mf1000_dx200 vs D mf100_dx200_y50  1011    0.0796    0.0707   138.8    2.8424    2.7835
     caseA     50              FT dx500 vs FT dx2000   101    0.0643    0.0250   200.0    2.6985    2.6018
     caseA    200              FT dx500 vs FT dx2000   101    0.0820    0.0701   200.0    2.8676    2.7752
     caseB      1      D mf100_dx200_y50 vs FT dx500   404    0.0354    0.0002    15.0    1.3603    1.3368
     caseB      1 D mf1000_dx200 vs D mf100_dx200_y50  1011    0.1311    0.0004    15.0    1.3308    1.3603
     caseB      1              FT dx500 vs FT dx2000   101    0.1044    0.0000     0.0    1.3368    1.2323
     caseB      5      D mf100_dx200_y50 vs FT dx500   404    0.0362    0.0052   201.5    2.7024    2.6719
     caseB      5 D mf1000_dx200 vs D mf100_dx200_y50  1011    0.2321    0.0321    18.6    2.7443    2.7024
     caseB      5              FT dx500 vs FT dx2000   101    0.0944    0.0000     0.0    2.6719    2.5775
     caseB     20      D mf100_dx200_y50 vs FT dx500   404    0.0515    0.0263     0.0    5.1581    5.1066
     caseB     20 D mf1000_dx200 vs D mf100_dx200_y50  1011    0.3667    0.1364    59.2    5.3617    5.1581
     caseB     20              FT dx500 vs FT dx2000   101    0.0906    0.0046     0.0    5.1066    5.0160
     caseB     50      D mf100_dx200_y50 vs FT dx500   404    0.0838    0.0541     0.0    8.0225    7.9387
     caseB     50 D mf1000_dx200 vs D mf100_dx200_y50  1011    0.6282    0.3567    61.4    8.4858    8.0225
     caseB     50              FT dx500 vs FT dx2000   101    0.0893    0.0253     0.0    7.9387    7.8494
     caseB    200              FT dx500 vs FT dx2000   101    0.0782    0.0592     0.0   14.2683   14.1901

Table 2, mass balance and deposit position, FluvTree 500 m and the D-Flow FM baseline (and case 0 with
`Izbndpos = 1`):

      case      t            model         stored       supplied            out     residual      rel.    front  centroid
     case0      1         FT dx500   0.000000e+00   1.814290e+07   1.814290e+07   1.1176e-08  6.16e-16      nan       nan
     case0      1 D mf100_dx200_izb1   1.983571e+05   1.814290e+07   1.792624e+07  -1.8302e+04 -1.01e-03   190.60    187.04
     case0      1 D mf100_dx200_y50   3.930962e+05   1.814290e+07   1.771567e+07  -3.4134e+04 -1.88e-03   190.56    187.10
     case0      5         FT dx500   0.000000e+00   9.071450e+07   9.071450e+07   2.8312e-07  3.12e-15      nan       nan
     case0      5 D mf100_dx200_izb1   5.614271e+05   9.071450e+07   9.013027e+07  -2.2804e+04 -2.51e-04   178.45    175.25
     case0      5 D mf100_dx200_y50   1.117568e+06   9.071450e+07   8.955389e+07  -4.3046e+04 -4.75e-04   178.47    175.37
     case0     20         FT dx500   0.000000e+00   3.628580e+08   3.628580e+08   2.9802e-07  8.21e-16      nan       nan
     case0     20 D mf100_dx200_izb1   1.231755e+06   3.628580e+08   3.616029e+08  -2.3353e+04 -6.44e-05   154.69    153.29
     case0     20 D mf100_dx200_y50   2.455520e+06   3.628580e+08   3.603584e+08  -4.4130e+04 -1.22e-04   154.73    153.45
     case0     50         FT dx500   0.000000e+00   9.071450e+08   9.071450e+08   3.5763e-07  3.94e-16      nan       nan
     case0     50 D mf100_dx200_y50   4.016729e+06   9.071450e+08   9.030833e+08  -4.4950e+04 -4.96e-05   125.85    131.65
     case0    200         FT dx500   0.000000e+00   3.628580e+09   3.628580e+09   0.0000e+00  0.00e+00      nan       nan
     caseA      1         FT dx500   1.672635e+07   1.814290e+07   1.416411e+06  -1.4226e+02 -7.84e-06   162.17    173.16
     caseA      1 D mf100_dx200_y50   1.679874e+07   1.814290e+07   1.359685e+06   1.5527e+04  8.56e-04   161.64    172.88
     caseA      5         FT dx500   8.246259e+07   9.071450e+07   8.251607e+06  -3.0372e+02 -3.35e-06   169.27    171.57
     caseA      5 D mf100_dx200_y50   8.304005e+07   9.071450e+07   7.702761e+06   2.8306e+04  3.12e-04   169.27    171.33
     caseA     20         FT dx500   2.227161e+08   3.628580e+08   1.401421e+08   1.4989e+02  4.13e-07   157.23    154.21
     caseA     20 D mf100_dx200_y50   2.287614e+08   3.628580e+08   1.346269e+08   5.3027e+05  1.46e-03   157.63    154.40
     caseA     50         FT dx500   3.765844e+08   9.071450e+08   5.305609e+08   2.6021e+02  2.87e-07   129.22    132.81
     caseA     50 D mf100_dx200_y50   3.881661e+08   9.071450e+08   5.194316e+08   4.5263e+05  4.99e-04   129.50    132.96
     caseA    200         FT dx500   7.449983e+08   3.628580e+09   2.883582e+09   2.8703e+02  7.91e-08     0.00    106.62
     caseB      1         FT dx500   1.814290e+07   3.628580e+07   1.814290e+07   3.0920e-07  8.52e-15     7.92      5.71
     caseB      1 D mf100_dx200_y50   1.845345e+07   3.628580e+07   1.757386e+07  -2.5850e+05 -7.12e-03     8.06     10.15
     caseB      5         FT dx500   9.071450e+07   1.814290e+08   9.071450e+07  -2.2352e-07 -1.23e-15    18.34     16.20
     caseB      5 D mf100_dx200_y50   9.271981e+07   1.814290e+08   8.823712e+07  -4.7208e+05 -2.60e-03    18.48     19.17
     caseB     20         FT dx500   3.628470e+08   7.257160e+08   3.628690e+08  -3.6743e+00 -5.06e-09    37.30     35.70
     caseB     20 D mf100_dx200_y50   3.698314e+08   7.257160e+08   3.550255e+08  -8.5915e+05 -1.18e-03    37.55     37.16
     caseB     50         FT dx500   8.842813e+08   1.814290e+09   9.300087e+08  -5.6030e+01 -3.09e-08    59.31     54.82
     caseB     50 D mf100_dx200_y50   8.999875e+08   1.814290e+09   9.130012e+08  -1.3013e+06 -7.17e-04    59.79     55.67
     caseB    200         FT dx500   2.248397e+09   7.257160e+09   5.008763e+09   4.8667e+01  6.71e-09    97.58     68.06

Measured, in short:
- Case 0. FluvTree holds the bed exactly on both grids (stored 0, largest change 0.0000 m). D-Flow FM at MorFac
  100 holds it over most of the reach but builds a deposit from the outlet: largest bed difference 0.0155 m
  (1 yr) to 0.0277 m (50 yr), all at the outlet, median 0.0000 to 0.0106 m; stored 4.016729e+06 m3 by 50 yr
  (0.44 % of what was supplied), half-height front at 125.85 km by 50 yr. With `Izbndpos = 1` both the
  difference and the stored volume halve (0.0132 m and 1.231755e+06 m3 at 20 yr against 0.0265 m and
  2.455520e+06 m3). At MorFac 1000 a disturbance of 0.06 to 0.09 m forms mid-reach and the bed falls on average.
- Case A (base level +3 m). Largest bed difference D-Flow FM (MorFac 100) against FluvTree 500 m: 0.0073 m
  (1 yr), 0.1397 m (5 yr, at 198.5 km), 0.0587 m (20 yr), 0.0738 m (50 yr); medians 0.0000 to 0.0293 m.
  Half-height front: 161.64 / 162.17 km (D-Flow FM / FluvTree) at 1 yr, 169.27 / 169.27 km at 5 yr,
  157.63 / 157.23 km at 20 yr, 129.50 / 129.22 km at 50 yr. Deposit (stored solid volume) larger in D-Flow FM by
  0.43 % (1 yr), 0.70 % (5 yr), 2.7 % (20 yr), 3.1 % (50 yr) (ratios of the "stored" column). FluvTree's own grid
  effect (500 m against 2 km) is 0.0110 to 0.1532 m; D-Flow FM's (100 m against 200 m, 5 yr) 0.0433 m; the MorFac
  effect (1000 against 100) 0.0175 m (1 yr) to 0.4790 m (5 yr).
- Case B (supply doubled). Largest bed difference against FluvTree 500 m: 0.0354 m (1 yr), 0.0362 (5 yr),
  0.0515 (20 yr, at the head), 0.0838 m (50 yr, at the head); median 0.0002 to 0.0541 m. Fronts 8.06 / 7.92 km,
  18.48 / 18.34, 37.55 / 37.30, 59.79 / 59.31 km. Stored volume larger in D-Flow FM by 1.7 %, 2.2 %, 1.9 %, 1.8 %.
- Mass balance. FluvTree closes to |relative residual| <= 7.84e-6 (case A) and 1.23e-15 to 8.52e-15 (cases 0, B; 0 at 200 yr in case 0). D-Flow FM's
  balance as computed here (last internal edge, yearly trapezoid) closes to 5e-5 to 7.1e-3; how much of that is
  the coarse time integration of the outflow and how much is the uncounted boundary node was not separated.

Hypotheses for the differences (not tested unless said):
1. The downstream boundary. D-Flow FM's outlet node stands 0.0292 m above the imposed level at the end of the
   spin-up (200 m, `Izbndpos = 0`) and 0.0147 m with `Izbndpos = 1` (tested: halves the case 0 deposit), while
   FluvTree imposes the level exactly at x_bl with the bed fixed there. This drives the case 0 outlet deposit
   and plausibly the excess deposit near the outlet in case A (largest differences at 198.5 to 201.5 km) and the
   lower outflow in case B.
2. Different domain ends: FluvTree's head cell reaches 1 km above x = 0 (2 km cells) and its last cell ends 1 km
   above x_bl; D-Flow FM's first and last nodes carry half cells and its bed at x_bl is free. Candidate for the
   head differences in case B (largest at x = 0 to 15 km).
3. Flow equations: energy (FluvTree) against momentum (D-Flow FM) over the backwater; not quantified for this
   in-bank case.
4. Transport at depth: D-Flow FM's transport is up to 0.36 % larger at 7.9 m depth (section 6, measured), a
   candidate for part of the 3 % larger deposit in case A.
5. Time stepping: MorFac 100 against FluvTree's implicit steps; the MorFac 1000 runs show the effect grows with
   MorFac.

What could not be done:
- D-Flow FM at MorFac 100 to 200 yr (cost under the shared machine load); only MorFac 1000 reaches 200 yr, and
  that MorFac is not usable here (case 0 does not hold; D-Flow FM's own bed-change warning in case B).
- D-Flow FM node spacing beyond one comparison (100 m against 200 m, case A to 5 yr).
- Locating why D-Flow FM's transport is 0.992242 of the formula with ACal = 1 (hypothesis: the log-law Chezy
  at nodes).
- A D-Flow FM downstream boundary that imposes the level exactly at x_bl: not found among the options tried.

## Files

- Scripts: `verify_formulas.py`, `fluvtree_bedchange.py`, `delft_bedchange.py`, `run_delft_all.sh`,
  `compare_bedchange.py`. Outputs: `*_output.txt`, `transport_ratio_caseA_output.txt`.
- Results as JSON (x, bed and water surface at the output times, volumes): `fluvtree_<case>_dx<2000|500>.json`,
  `delft_<case>_mf<M>_dx<DX>[_tag].json`.
- D-Flow FM inputs: `work_*/` (map files and logs in `work_*/output/` are ignored by `.gitignore`).
- D-Flow FM source changes since the flow benchmark: `~/models/Delft3D-build/gnu-patches.diff` (the map/restart
  writer fix of section 2), binary `~/models/Delft3D-install/bin/dflowfm`.
