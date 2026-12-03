STATUS: COMPLETE

# implicit1d (SOBEK-RE Preissmann) in D-Flow FM: does it run here, and is it a closer comparison for FluvTree?

## Q1. Can implicit1d be switched on in this build? (log, 2026-12-03)

- Source (clone `~/models/Delft3D-build/src-gnu`, commit 5102fa8e plus GNU patches): MDU `[numerics] FlowSolver = implicit1d`
  (`unstruc_model.f90:1318-1326`); its parameters in an MDU block `[implicit1d]` (keys omega, psi, theta, epsh, epsq, flitmx,
  epsqrl, lambda, relstr, dhstru, cflpse, iterbc, resid, overlp, lconv, omcfl, dhtyp, exrstp; `unstruc_model.f90:1331-1348`).
- The gfortran build INCLUDES it: `nm ~/models/Delft3D-install/lib/libdflowfm.so` lists `soflow_wrap_`, `soflow_`, `flnorm_`,
  `flboch_`, `soconv_` (T, defined); the ninja build has `flow1d_implicit/libflow1d_implicit.a`. The executable
  `~/models/Delft3D-install/bin/dflowfm` is self-contained (no libdflowfm.so in `ldd`); used here through a renamed copy
  (`cmp` identical) in the session scratchpad, `bin/fm1dsre`.
- Extra input needed: one cross-section location within half a cell of EVERY computational node
  (`oned_functions.f90` set_cross_sections_to_gridpoints, active when FlowSolver = implicit1d; otherwise
  `m_initialize_flow1d_implicit.f90:308-323` stops with "There is a node without cross-section."). The benchmark's two
  locations with interpolation are therefore replaced by one per node, absolute levels, shift 0 (`sre_flow.py`).
  Also required by its init (read, not triggered): the same friction TYPE in all sections (`:1262-1269`); every open boundary
  an H or Q boundary (`:220-224`); only structures converted to General Structure (`:1855`).
- No source patch was needed. No example MDU with implicit1d exists in the tree (`grep -rli implicit1d --include=*.mdu`: none).
- FIRST RUN (`python sre_flow.py sre_normal_flow`, 10 steps of DtMax = 3600 s): exit code 0, 3 s of computation. It does
  NOT converge: `FM1DIMP.dia` has 11 lines "SOFLOW No convergence" (one per step), and the largest change of water level
  between consecutive maps is 4.6 to 21.6 mm (the run's own output line). Investigated below.
- First trials, all three flow cases and four [implicit1d] key sets (`python sre_flow.py ...`, output
  `out_sre_trials1.txt`, pasted in part): with defaults every case reports "SOFLOW No convergence" at all 11 steps and the
  water level still moves by 0.6 to 27 mm between steps; `flitmx = 1000` and `omega = 0.2` runs moved as much and ended in a
  segmentation fault at finalization (`unc_close`, after all maps were written; exit -11); `epsh = 1e-3, epsq = 0.1`
  (the SRE GUI defaults quoted in `m_f1dimp.f90`) reported non-convergence at 8 of 11 steps and moved 0.25 to 2.7 mm.
- CAUSE FOUND IN THE SOURCE (read, 2026-12-03): `SOFLOW.f90` passes four locals to `SOCONV` that it never sets:
  `ker` (error flag; only passed, never initialized), `lconv` (declared logical at :264, its assignment from the input
  commented out at :246; the MDU key `[implicit1d] lconv`, read into `f1dimppar%lconv`, never reaches it), `inocon`,
  `juresi` (implicitly typed, unset), and `itstat(4)`. Also `ibuf` is declared `ibuf(3)` (:396) while `SOCONV` writes
  `ibuf(4) = inocon` when `lconv` is true (`SOCONV.f90:274-279`): an out-of-bounds stack write.
  Consequences: (a) the message "SOFLOW No convergence" is written ONLY in the branch `lconv = .false.`
  (`SOCONV.f90:280-283`), so the default runs had a garbage `lconv` that was false: each step stopped at flitmx with
  `ker = fatal`, which in turn skips `flnp1` (the update of the section quantities at the new levels,
  `SOFLOW.f90:1089-1102`) for that step; (b) where the garbage `lconv` was true, the out-of-bounds write to `ibuf(4)`
  corrupts the stack, a plausible cause of the segmentation faults at exit (hypothesis, consistent with which runs crashed).
  These are defects of this commit's SRE wrapper, not of gfortran; with another compiler the values would be equally
  undefined.
- Patch, in a COPY only: `~/models/Delft3D-build/sre-patch/SOFLOW.f90` (initialize ker = 0, lconv from
  `fm1dimp%lconv`, inocon = 0, juresi = juer, itstat; ibuf(4)) and `SOCONV.f90` (one line per iteration to
  FM1DIMP.dia: iteration, largest |dh| and |dQ| increment and where); diffs `sre-patch/SOFLOW.patch`, `SOCONV.patch`.
  Build: copy of the build directory `~/models/Delft3D-build/dflowfm-ninja-sre` (paths rewritten, the two sources pointed
  at sre-patch), `~/models/Delft3D-build/build_ninja_sre.sh`, log `build_ninja_sre.log`. `src-gnu` and the installed
  binaries are untouched.
- Patched binary, per-iteration log (`out_srep_trials1.txt` to `out_srep_trials3.txt`; one 'ITER' line per iteration in each
  run's FM1DIMP.dia). With the locals initialized the solver still does not meet its default criteria in 100 or 1000
  iterations. The log of the default run (drawdown, step 2, `work_srep_drawdown/FM1DIMP.dia`) shows why: the largest level
  increment falls to about 3e-4 m in 50 iterations, then a kick of 1 to 4 cm appears at one node (iterations 54, 96) and the
  decay starts again; each iteration moves the disturbance about 10 nodes. Settings tried on the drawdown case (1000
  iterations per step, 10 steps), last largest increment per step and largest change of level between the last maps:
  default pseudo-time adaptation (it1000): increments 3e-4 to 1.7e-2 m, level change 3 to 16 mm; omega = 1: 2e-4 to 2.5e-2 m,
  0.4 to 27 mm; cflpse 10 or 100: 3.5e-4 to 2.9e-2 m, 0.8 to 28 mm; epsh 1e-3, epsq 0.1 (GUI): meets these looser criteria
  in 20 to 58 iterations at 8 of 11 steps, level change 0.2 to 14 mm; FIXED pseudo-time step (`dhtyp = 0`, which takes the
  pseudo Courant number from cflpse without adaptation, `flnorm.f90:281-290`): cflpse 1: increments 2e-6 to 7e-5 m and a
  monotone drift 10.8, 4.4, ..., 1.06 mm per step; cflpse 10: 0.1 to 7 mm; cflpse 100: 0.28 to 1.2 mm; cflpse 1000 diverged
  (increment 5e4 m, run kept the first-step state).
- Every crash in these runs (exit -11, one -6) is in `unc_close` during `flowfinalize`, after the last map was written
  (backtraces in each `run.log`); the map files read normally.

## Q2. Flow only: implicit1d against the default solver, FluvTree and continuous references (2026-12-03)

Runs: `python sre_flow.py nstep=40 srep_<case>+dhtyp0cfl100 srep_<case>+dhtyp0cfl10` for the three cases (patched binary,
fixed pseudo-time step, 1000 iterations per step, 40 steps of 3600 s; output `out_srep_runs40.txt`). No step met the
default criteria (epsh = epsq = 1e-5); the level wanders between maps by 0.05 to 2.5 mm after the first steps (same file).
So the SRE profile is the mean of the last 20 maps and its spread ("band") is stated. Comparison:
`python compare_sre_flow.py` (output `compare_sre_flow_output.txt`, columns and inputs defined in its header: S = implicit1d
mean profile; D = default D-Flow FM, the flow benchmark's stored `delft_<case>.json`; FT = FluvTree `case_<case>_m<m>.json`
at its cell centers, the benchmark's `compare.py` method; EA, M1, MB = continuous energy-alpha (sharp bank), momentum
coefficient 1 and momentum Boussinesq beta (bank step 0.001 m), from `../analysis-delft-overbank/independent_gvf.py`).
Pasted (cflpse 10 run; the cflpse 100 run gives the same numbers to 0.0002 m, see the output file):

```
NLAST = 20
              case                      A - B     n   max|d|    at x  d(181.5)   med|d|
-- srep_normal_flow+dhtyp0cfl10: 41 maps, last t = 144010 s; band over the last 20 maps: max 0.0012 m at 15.8 km, median 0.0001 m
       normal_flow                      S - D  2001   0.0012  200.00    0.0001   0.0003
       normal_flow              S - FT (2 km)   101   0.0004   80.00    0.0003   0.0003
       normal_flow              D - FT (2 km)   101   0.0014  200.00    0.0002   0.0000
       normal_flow             S - FT (500 m)   404   0.0004   80.50    0.0003   0.0003
       normal_flow             D - FT (500 m)   404   0.0017  201.50    0.0002   0.0000
-- srep_drawdown+dhtyp0cfl10: 41 maps, last t = 144010 s; band over the last 20 maps: max 0.0009 m at 131.1 km, median 0.0002 m
          drawdown                      S - D  2001   0.0166  200.00    0.0009   0.0004
          drawdown              S - FT (2 km)   101   0.0362  200.00    0.0067   0.0004
          drawdown              D - FT (2 km)   101   0.0528  200.00    0.0058   0.0000
          drawdown             S - FT (500 m)   404   0.0038  200.00    0.0009   0.0004
          drawdown             D - FT (500 m)   404   0.0382  201.50   -0.0000   0.0000
-- srep_backwater_overbank+dhtyp0cfl10: 41 maps, last t = 144010 s; band over the last 20 maps: max 0.0012 m at 21.1 km, median 0.0001 m
backwater_overbank                      S - D  2001   0.0064  181.50   -0.0064   0.0004
backwater_overbank              S - FT (2 km)   101   0.0085  182.00    0.0082   0.0003
backwater_overbank              D - FT (2 km)   101   0.0149  182.00    0.0145   0.0000
backwater_overbank             S - FT (500 m)   404   0.0057  181.00    0.0057   0.0004
backwater_overbank             D - FT (500 m)   404   0.0121  181.50    0.0121   0.0000
backwater_overbank                     S - EA  2001   0.0056  180.80    0.0055   0.0004
backwater_overbank                     D - EA  2001   0.0119  181.20    0.0119   0.0000
backwater_overbank                     S - M1  2001   0.0049  163.70   -0.0037   0.0004
backwater_overbank                     D - M1  2001   0.0028  179.30    0.0027   0.0000
backwater_overbank                     S - MB  2001   0.0004   68.80    0.0001   0.0003
backwater_overbank                     D - MB  2001   0.0065  181.50    0.0065   0.0000
backwater_overbank                    MB - M1  2001   0.0046  163.80   -0.0038   0.0000
backwater_overbank                    MB - EA  2001   0.0055  180.90    0.0054   0.0000
```

Measured:
- Overbank: implicit1d minus FluvTree is 0.0057 m at most on 500-m cells (0.0085 m on 2-km cells), against 0.0121 m
  (0.0149 m) for the default solver. Implicit1d matches the continuous MOMENTUM equation WITH the Boussinesq beta to
  0.0004 m (max over 2001 nodes, inside its own 0.0012 m band), and differs from the coefficient-1 momentum solution by
  up to 0.0049 m. So yes, it uses a velocity-distribution coefficient in practice, and its remaining difference from
  FluvTree, 0.0055 m at 181.5 km, is MB - EA (momentum with beta against energy with alpha, 0.0054 m in the continuous
  references): a difference of the governing statement, not of discretization. The default solver's first-order
  upwind depth (0.0027 m at 100 m) and the missing coefficient are both gone.
- Drawdown: largest implicit1d - FluvTree (500 m) 0.0038 m at 200 km, against 0.0382 m for the default; the default's
  outlet offset (water-level boundary outside the last node, Izbndpos = 0) does not arise. Away from the outlet the
  median is 0.0004 m (the size of the SRE's wander).
- Normal flow: 0.0004 to 0.0005 m at most against FluvTree (both grids).
- Cost: 40 steps x 1000 iterations on 2021 nodes took about 25 s per 10 steps (wall time in the dia files of the
  10-step runs: 0.0068 h), against 1029 to 1211 s for the default solver's 30 days.
- Control, the INSTALLED (unpatched) binary with the same setting (`sre_flow.py nstep=40 "sre_backwater_overbank+dhtyp0cfl10"`,
  output `out_sre_unpatched_bw_dhtyp0cfl10.txt`; `python compare_sre_flow.py "sre_backwater_overbank+dhtyp0cfl10"`, output
  `compare_sre_flow_unpatched_output.txt`): S - FT (500 m) 0.0057 m, S - MB 0.0004 m, S - EA 0.0056 m, band 0.0012 m:
  the same numbers. The patch matters for the diagnosis and for the reported convergence state, not for these profiles
  (in that run the undefined `lconv` happened to be true, as no "No convergence" line was written).

## Q3. Morphology with implicit1d as the flow solver (2026-12-03)

- The source supports it: `m_initialize_flow1d_implicit.f90:284-287` (forces `Pure1D` in the morphology when
  `jased > 0`), `:740-900` (morphology arrays for the SRE nodes), `m_fm_update_crosssections.f90:218-235` (junction ghost
  nodes); `flow_run_single_timestep.f90:73-77` calls `step_reduce_transport_morpho` after `SOFLOW_wrap` as after the default
  solver. The morphology is D-Flow FM's own (explicit Exner after each flow solve), not SOBEK-RE's.
- It runs in this build. `sre_bedchange.py` writes the bed-change benchmark's input with the benchmark's own
  `delft_bedchange.write` (read-only import) and changes only: FlowSolver = implicit1d with the [implicit1d] setting of Q2
  (dhtyp 0, cflpse 10, flitmx 100); MorFac 1 and DtMax = DtUser = 1 yr / 400 (78894 s), MorStt = 2 steps (a steady flow
  needs no 30-day spin-up). Smoke runs, 1 yr, 200-m nodes (patched binary, exit -11 at finalization as in Q1, maps
  complete): case 0, bed change max 1.5e-05 m, min -2.4e-05 m; case A, largest rise 0.2962 m (FluvTree 500 m: 0.2946 m,
  default D-Flow FM: 0.2946 m, `../analysis-bedchange-benchmark/compare_bedchange_output.txt`). 39 s of wall time per
  model year; all 402 flow solves stopped at flitmx (none met epsh = epsq = 1e-5).
- 50-yr runs and step-size checks: `run_sre_bed_all.sh` (started 2026-12-03, results below).

## Q4. SOBEK-RE's own morphology (utils_gpl/flow1d_implicit/morpho): reachable? (2026-12-03)

- Not from any executable here: the installed library has no `morph_` symbol (`nm`), and only
  `flow1d_implicit/flow1d_implicit` has a CMakeLists.txt; `morpho/`, `sobeksim/` (the standalone SOBEK-RE driver, the only
  caller of `MORPH`: `SORIMO.f90`, `SOESMO.f90`), `kalman/`, `salt/`, `grased/`, `watqual/`, `rob/` have no build files.
- Compile test (scratch, `~/models/Delft3D-build/sre-morpho-try/`, gfortran 15, Windows-style include names
  `'..\include\x.i'` satisfied by symlinks with those literal names): `morpho/src` 72 of 74 files compile (failing
  `MOWRHH.f90`, `MOWRHM.f90`), `sobeksim/src` 77 of 84 (failing ESTMORF, GSINRES, MAFINA, sobeksim, SODECL, SOGARG,
  soini1; errors: malformed type specs, REAL/CHARACTER comparisons, assignment to a named constant, a missing
  `sobeksim_version_module`; `errs_morpho.txt`, `errs_sobeksim.txt` there).
- The standalone driver reads its model from NEFIS files (`SOINIT.f90:331-335`, `soofil`, `SOGETL.f90` getlel; file
  names in `filsim.i`) written by the SOBEK-RE user interface's preprocessor, which is not in the tree (grep for writers
  of its groups finds only result writers). So a SOBEK-RE morphology run needs: the nine compile fixes, build files for
  seven sub-libraries plus NEFIS, and a writer for an undocumented NEFIS input layout; or, alternatively, a new call of
  `MORPH` from D-Flow FM's SRE wrapper with the SRE arrays mapped in. Either is a porting effort, not a cheap build.
  Not attempted further.

### Q1 addendum: memory errors (2026-12-03)

- The first 50-yr bed-change runs with the first patch aborted after about 1.6 model years: "malloc(): unaligned tcache
  chunk detected" (`work_bed_case0_dx200_spy400/run.log` of that attempt, since replaced), i.e. heap corruption. valgrind on a
  2-step flow run (`work_srep_normal_flow/valgrind.txt`): one invalid write, `SOFLOW.f90:747`, `strhis(9,1)=1`, with
  `strhis(dmstrh,nstru)` empty because the model has no structures (nstru = 0). This is also the cause of the crashes at
  finalization in Q1. valgrind also showed SRE routines (FLINAW.f90:109, FLPERI.f90:128, FLHYPA, FLNP1) branching on an
  uninitialised value: `prslot(3,nbran)`, a local of SOFLOW never set, read by FLAWN1 to decide whether a branch has a
  Preissmann slot.
- Second patch (same copy, `sre-patch/SOFLOW.patch` now holds all changes): `prslot = 0`, and `strhis(9,1)` set only if
  nstru > 0. Rebuilt (`build_ninja_sre3.log`), binary copied to the scratchpad as `fm1dsrep2` (md5 b4d913c69946eeda10dc1dc2b8c9f4b1,
  equal to `dflowfm-ninja-sre/dflowfm_cli_exe/dflowfm`). valgrind with --track-origins on the same run
  (`work_srep_normal_flow/valgrind2.txt`): no invalid write, no uninitialised value originating in the SRE (the remaining
  reports originate in D-Flow FM's network and netCDF readers). Runs now exit 0.
- The second patch does not change the flow results: `out_srp2_trials.txt` (default settings, 100 iterations; drawdown with
  1000 iterations; drawdown with the GUI criteria) repeats the first patch's largest changes between maps digit for digit
  (e.g. normal flow 2.6684 2.0142 2.2812 1.3313 38.1088 ... mm, as in `out_srep_trials1.txt`). So the non-convergence is a
  property of the SRE iteration on these cases, not of the memory errors, and the Q2 numbers (first patch) stand.
- Control of the input change (one cross-section per node, absolute levels, shift 0), default solver, 30 days
  (`python sre_flow.py fm_pernode_backwater_overbank`, output `out_fm_pernode_backwater_overbank.txt`; row "Dp - D (control)"
  in `compare_sre_flow_output.txt`): max |Dp - D| 0.0000 m over 2001 nodes. The geometry change alone moves nothing; the
  differences above are the solver's.

### Q3 results: 50-yr bed-change runs on implicit1d (2026-12-03)

Runs: `./run_sre_bed_all.sh` (second patched binary; 200-m nodes; MorFac 1; 400 bed steps per year; flitmx 100;
dflowfm exit code 0 for all, `sre_bed_*_output.txt`). Every flow solve stopped at flitmx (20002 of 20002), as in Q1-Q2.
Wall time 0.54 h per 50-yr run (`river.dia`, "total time in timeloop"). Comparison: `python compare_sre_bedchange.py`
(output `compare_sre_bedchange_output.txt`; method and columns copied from `../analysis-bedchange-benchmark/compare_bedchange.py`,
stated in its header; S = implicit1d, D = the benchmark's default-solver baseline at MorFac 100, FT = FluvTree).
Rows pasted from that file:

```
  case      t                                   A vs B     n   max|dz|   med|dz|    at x  max dz_A  max dz_B
 case0     50               S dx200_spy400 vs FT dx500   404    0.0001    0.0000     0.0    0.0001    0.0000
 case0     50            D mf100_dx200_y50 vs FT dx500   404    0.0277    0.0106   201.5    0.0278    0.0000
 caseA      1               S dx200_spy400 vs FT dx500   404    0.0023    0.0000   176.0    0.2955    0.2946
 caseA      1            D mf100_dx200_y50 vs FT dx500   404    0.0073    0.0000   189.0    0.2946    0.2946
 caseA      5               S dx200_spy400 vs FT dx500   404    0.0668    0.0005   199.0    1.4109    1.3864
 caseA      5            D mf100_dx200_y50 vs FT dx500   404    0.1397    0.0013   198.5    1.4063    1.3864
 caseA     20               S dx200_spy400 vs FT dx500   404    0.0308    0.0039   201.5    2.5519    2.5108
 caseA     20            D mf100_dx200_y50 vs FT dx500   404    0.0587    0.0111   201.5    2.5871    2.5108
 caseA     50               S dx200_spy400 vs FT dx500   404    0.0422    0.0128   201.5    2.7471    2.6985
 caseA     50            D mf100_dx200_y50 vs FT dx500   404    0.0738    0.0293   201.5    2.7835    2.6985
 caseB      1               S dx200_spy400 vs FT dx500   404    0.0358    0.0000    15.0    1.3422    1.3368
 caseB      1            D mf100_dx200_y50 vs FT dx500   404    0.0354    0.0002    15.0    1.3603    1.3368
 caseB     20               S dx200_spy400 vs FT dx500   404    0.0237    0.0010     0.0    5.1139    5.1066
 caseB     20            D mf100_dx200_y50 vs FT dx500   404    0.0515    0.0263     0.0    5.1581    5.1066
 caseB     50               S dx200_spy400 vs FT dx500   404    0.0264    0.0055     0.0    7.9490    7.9387
 caseB     50            D mf100_dx200_y50 vs FT dx500   404    0.0838    0.0541     0.0    8.0225    7.9387
 caseA      5   S dx200_spy200_y5 vs S dx200_spy400_y5  1011    0.0026    0.0000   197.0    1.4122    1.4109
 caseA      5 S dx200_spy400_y5it300 vs S dx200_spy400_y5  1011    0.0010    0.0000   198.4    1.4108    1.4109
 caseA      5   S dx200_spy800_y5 vs S dx200_spy400_y5  1011    0.0013    0.0000   197.0    1.4102    1.4109
Table 3: stored solid volume relative to FluvTree 500 m, (V_model / V_FT - 1) [%], volumes as in table 2
 caseA      1   D mf100_dx200_y50    0.43 %   S dx200_spy400    0.20 %
 caseA     50   D mf100_dx200_y50    3.08 %   S dx200_spy400    1.54 %
 caseB      1   D mf100_dx200_y50    1.71 %   S dx200_spy400   -1.03 %
 caseB     50   D mf100_dx200_y50    1.78 %   S dx200_spy400   -0.04 %
```

Measured:
- Case 0 (equilibrium): implicit1d holds the bed to 0.0001 m over 50 yr; the default solver builds a 0.0278 m outlet
  deposit (its boundary offset). Implicit1d's water-level boundary sits on the last node, as in FluvTree.
- Case A (base level +3 m): largest bed difference from FluvTree 0.0023 / 0.0668 / 0.0308 / 0.0422 m at 1 / 5 / 20 / 50 yr
  (default: 0.0073 / 0.1397 / 0.0587 / 0.0738 m); medians 0.0000 to 0.0128 m (default 0.0000 to 0.0293 m); deposit
  1.54 % larger than FluvTree's at 50 yr (default 3.08 %); half-height front 129.62 km against FluvTree 129.22 km
  (default 129.50 km, table 2).
- Case B (supply doubled): largest difference 0.0358 m at 1 yr (at 15 km, as the default's 0.0354 m), then 0.0225 to
  0.0264 m (default 0.0362 to 0.0838 m); stored volume within 1.03 % at 1 yr and 0.04 % at 50 yr (default 1.71 to 2.21 %).
- Numerical checks of the implicit1d runs (case A, 5 yr): 200 or 800 bed steps per year against 400 move the bed by at
  most 0.0026 / 0.0013 m; 300 flow iterations per step against 100 by 0.0010 m. So the non-converged flow solves cost
  about a millimeter of bed.
- Mass balance of the implicit1d runs, by the benchmark's D-Flow FM definition (table 2): relative residual 1.0e-5 to
  5.0e-3 in magnitude, the same order as the default solver's (5e-5 to 7.1e-3); not separated further.
- Remaining differences from FluvTree, untested hypotheses: momentum-equation flow (in-bank, beta = 1, so momentum and
  energy agree to the drawdown case's 0.4 mm median); D-Flow FM's explicit Exner step and donor-cell faces against
  FluvTree's implicit BDF2; the 0.36 % larger transport at depth measured in the benchmark (log-law Chezy at nodes, ACal
  compensated only at the normal depth); domain ends (half cells; free outlet bed).

## Q5. Judgment (interpretation, separate from the measurements above)

- implicit1d is the closer comparison for FluvTree for FLOW, with two provisos. It is a quasi-steady solve like FluvTree,
  its boundary level sits on the last node, it has no first-order upwind depth, and it carries the compound section's
  Boussinesq coefficient in practice (matches the continuous momentum-beta solution to 0.4 mm). What remains against
  FluvTree overbank (5.5 mm at 181.5 km on a 3-m backwater) is the physics choice momentum-with-beta against
  energy-with-alpha, which no discretization will remove; that is a known, sized, irreducible benchmark difference.
  Proviso 1: in this commit it is "work in progress" (manual) with real defects: four undefined locals, an undefined
  Preissmann-slot flag, and a heap overwrite when the model has no structures; with the installed binary the runs give the
  same profiles but crash at exit and, for morphology, abort after about 1.6 model years. Proviso 2: it never meets its own
  convergence criteria here; the profile wanders by about 1 mm, so it is a millimeter-class benchmark, not a 1e-5 m one,
  and every result must be read with its band.
- For BED CHANGE it is also the better comparison: with the same D-Flow FM morphology it halves the case-A disagreement
  with FluvTree (deposit +1.5 % against +3.1 %; median 0.013 against 0.029 m at 50 yr), removes the case-0 outlet deposit,
  and brings the case-B volume within 0.04 %, at MorFac 1 in half an hour per 50-yr run on one core. It is not an
  independent morphology: the Exner step, transport at nodes and donor-cell faces are D-Flow FM's, explicit, and its
  convergence and memory defects are the same as for flow. SOBEK-RE's own morphology (limited, celerity-upwinded flux)
  is in the tree but not reachable without a porting effort (Q4).
- So: both, with the patched build (`~/models/Delft3D-build/dflowfm-ninja-sre`, patches in `~/models/Delft3D-build/sre-patch/`)
  and with each result stated with its wander band; and neither as a reference finer than about a millimeter of water level
  or bed.

## Files

- Scripts: `sre_flow.py` (writes and runs the flow cases, json per run), `compare_sre_flow.py`, `sre_bedchange.py`,
  `run_sre_bed_all.sh`, `compare_sre_bedchange.py`. Outputs: `out_*.txt`, `sre_bed_*_output.txt`, `compare_*_output.txt`;
  results `sre*_*.json`, `srep_*.json`, `srp2_*.json` (water level at every map), `bed_*.json` (bed and water at yearly
  maps, benchmark layout), `reference_profiles.json` (EA, M1, MB continuous profiles).
- Run inputs in `work_*/`. Map files (`river_map.nc`) and the large per-iteration logs (`FM1DIMP.dia` over 3 MB) were moved,
  with their relative paths, to the session scratchpad `sre_large/` (not in the repository); the json files hold what the
  comparisons use.
- Outside this directory: `~/models/Delft3D-build/sre-patch/` (patched SOFLOW.f90, SOCONV.f90, diffs `SOFLOW.patch`,
  `SOCONV.patch`), `~/models/Delft3D-build/dflowfm-ninja-sre/` (patched build copy), `build_ninja_sre.sh` and logs,
  `~/models/Delft3D-build/sre-morpho-try/` (Q4 compile test). Binaries used (session scratchpad `bin/`): `fm1dsre` (copy of
  the installed dflowfm), `fm1dsrep` (first patch), `fm1dsrep2` (second patch). `src-gnu` and `~/models/Delft3D-install`
  were not modified.
