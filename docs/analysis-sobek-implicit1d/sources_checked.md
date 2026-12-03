# Sources checked (files, keys, attempts; dead ends included)

## Background read (2026-12-03)
- docs/analysis-outside-solvers/dflowfm_flow/REPORT.md (implicit1d description; leads: unstruc_model.f90:1318-1326 FlowSolver key; m_initialize_flow1d_implicit.f90:190 steady=.true.; m_f1dimp.f90 defaults; FLBOCH.f90:764-776 alpha_B)
- docs/analysis-outside-solvers/dflowfm_morphology/REPORT.md (m_initialize_flow1d_implicit.f90:285,954 forces Pure1D in mor; m_fm_bott3d.f90:1363 "1D implicit solver does not yet support mormerge"; SOBEK-RE morpho in utils_gpl/flow1d_implicit/morpho/src called only by sobeksim/src)
- docs/analysis-delft-benchmark/REPORT.md (build: conda env delft3d, ninja build dir ~/models/Delft3D-build/dflowfm-ninja, patches incl. form='binary' and trailing commas in utils_gpl/flow1d_implicit)
- docs/analysis-delft-overbank/REPORT.md (0.0119 m = 0.0091 coef + 0.0027 upwind + 0.0002 eps at 181.5 km, 100 m nodes)
- docs/analysis-bedchange-benchmark/REPORT.md (case0/A/B, MorFac 100, 200 m, compare_bedchange.py)
## Q1 (switching on)
- unstruc_model.f90:1318-1348 (FlowSolver key; [implicit1d] block keys)
- flow_run_single_timestep.f90:70-78 (SRE branch), flow_single_timestep.f90:70 (time advance), setdt.f90:157 (dts = dt_max), flow_modelinit.F90:567 (initialize_flow1d_implicit)
- m_initialize_flow1d_implicit.f90:48-330, grep of its error messages (lines 221, 321, 518, 1267, 1608, 1617, 1718, 1732, 1855)
- oned_functions.f90:120-140, 325-433 (gridpoint2cross needs a location within half a cell of every node)
- nm on libdflowfm.so: soflow_wrap_, soflow_, flnorm_, flboch_, soconv_ present; no morph_ symbol
- utils_gpl/flow1d_implicit/flow1d_implicit/CMakeLists.txt: only that subdirectory is a cmake target (morpho/, sobeksim/ etc. have no CMakeLists)
- grep for an implicit1d example MDU in the tree: none (dead end)
- run sre_normal_flow (default [implicit1d] keys, DT 3600 s x 10): exit 0, "SOFLOW No convergence" every step
- m_f1dimp.f90:168-206 default_fm1dimp (omega .5, psi .5, theta 1, epsh 1e-5, epsq 1e-5, flitmx 100, epsqrl 1e-10, lconv .true., omcfl .9, cflpse 1, dhtyp .1)
- SOCONV.f90:190-330 (criteria; "SOFLOW No convergence" written only when lconv is false; ibuf(4) written when lconv true)
- SOFLOW.f90:240-264 (lconv local, assignment commented), :396 ibuf(3), :805-830 init block, :869-1007 iteration loop, :1089-1102 flnp1 skipped when ker = fatal
- SOFLOW_wrap.f90:150-325 (lconv not passed; debug_wr hard-set 0)
- build flags of flow1d_implicit (build.ninja): no -fdefault-real-8; intel.cmake real_size_64_flag used only by polypack -> SRE h, Q are single precision in Deltares' builds too
- trials: it1000, om02, gui, epsq01it1000 on normal flow; it1000 on drawdown and backwater (out_sre_trials1.txt)
- attempt: patched copy build (dflowfm-ninja-sre), full rebuild needed (ninja -n: 1343 steps because command paths changed)
- flnorm.f90:270-470 (pseudo-time: cflpsa adapted from dh/dq when dhtyp /= 0, fixed (|u|+c)/cflpse when dhtyp = 0; Froude flag lfrou)
- FLSOEQ.f90:295-340 (nodal matrix: BiCGstab then LU; nnode = 2 here, not a source of trouble)
- patched runs: drawdown with it1000, dhtyp0it1000, om1it1000, cfl10it1000, cfl100it1000, gui, dhtyp0cfl10, dhtyp0cfl100, dhtyp0cfl1000 (diverged)
- crashes: all in unstruc_netcdf unc_close at finalization (run.log backtraces)
## Q2-Q4
- compare method: ../analysis-delft-benchmark/compare.py (FluvTree cell centers), ../analysis-delft-overbank/compare_variants.py and independent_gvf.py (continuous refs; integrate(form, which, eps, x_out))
- unpatched control on overbank (dhtyp0cfl10): same profile
- m_initialize_flow1d_implicit.f90:284-287, 735-900 (morphology with SRE); m_fm_update_crosssections.f90:205-235
- ../analysis-bedchange-benchmark/delft_bedchange.py (write/extract reused read-only, HERE redirected), compare_bedchange.py (method copied)
- SOBEK-RE morpho: no CMakeLists in morpho, sobeksim, kalman, salt, grased, watqual, rob; compile test in ~/models/Delft3D-build/sre-morpho-try (morpho 72/74, sobeksim 77/84)
- sobeksim input: NEFIS (SOINIT.f90:331-335, SOGETL.f90); no input writer in tree (dead end for a cheap build)
- valgrind (work_srep_normal_flow/valgrind.txt, valgrind2.txt): invalid write SOFLOW.f90:747 strhis(9,1) with nstru = 0; uninitialised prslot read in FLAWN1/FLINAW/FLPERI
- second patch (prslot = 0, strhis guard): numbers unchanged (out_srp2_trials.txt), exits 0
- updateRoughnessInterval must be >= DtUser (spy200 run first failed; set only when DT > 86400 s)
- bed runs: case0/A/B 50 yr spy400; caseA 5 yr spy200/400/800 and flitmx 300
STATUS: COMPLETE
