# Sources checked (D-Flow FM 1D flow study)

Every file or manual section read, dead ends included. Appended as read.

## Earlier records (read first, not repeated)
- `docs/analysis-delft-overbank/REPORT.md` (whole): no velocity-distribution coefficient in D-Flow FM 1D; upwind link depth (`sethu.f90`, Limtyphu 0); Limtyphu 21 (central) did not settle in 30 days; default advection (33) did not settle at 50 m and 25 m spacing; first-order error halves with dx.
- `docs/analysis-delft-benchmark/REPORT.md` sections 5 and 7 (setup, Izbndpos = 0 places the level boundary outside the last node), and the correction at its end.
- `docs/analysis-bedchange-benchmark/REPORT.md` headings only (morphology settings; not flow-solver material).
- `docs/analysis-outside-solvers/hecras/REPORT.md` head (format of the sibling study).

## FluvTree (for comparison)
- `src/fluvtree/solvers/evolving_channel.py` module docstring (lines 1 to about 190).
- `docs/FRAME.md` lines 1-60.

## D-Flow FM source, pristine tree `~/models/Delft3D/src` at 5102fa8e6a (same commit as the gnu clone)
Paths below relative to `engines_gpl/dflowfm/packages/dflowfm_kernel/src/dflowfm_kernel/` unless given.
- `main/flow_single_timestep.f90` (whole): two solvers, `FLOW_SOLVER_FM` and `FLOW_SOLVER_SRE` (SOBEK River Engine, implicit 1D), lines 64-78.
- `main/flow_run_single_timestep.f90` (whole): dispatch at lines 70-78 (step_reduce_hydro vs SOFLOW_wrap).
- `../dflowfm_data/m_flowparameters.f90:392-393`: FLOW_SOLVER_FM = 1, FLOW_SOLVER_SRE = 2.
- `compute/step_reduce_hydro.f90` (whole): setback / wetdry / nonlincont loops.
- `compute/furu.f90` lines 33-400: momentum reduced to u1 = ru - fu (s1(k2) - s1(k1)); 4-pass friction loop.
- `compute/s1ini.f90` (whole): matrix assembly from fu, ru, au.
- `compute/s1nod.f90` (whole): Newton on storage volume; boundary rows (Dirichlet, Neumann, Riemann, outflow, QH).
- `compute/flow_initimestep.f90` lines 40-240: hu, au, cfuhi, advection set once per step from s0.
- Manuals: not at ~/models/Delft3D-build/*.txt as the brief said (dead end); found in `docs/analysis-delft-overbank/manuals/` (git-ignored): D-Flow_FM_Technical_Reference_Manual.txt, D-Flow1D_Technical_Reference_Manual.txt, D-Flow_FM_User_Manual.txt, D-Flow_FM_User_Manual_1D2D.txt.
- `../dflowfm_data/unstruc_model.f90:1318-1326` (FlowSolver key).
- `../dflowfm_data/m_initialize_flow1d_implicit.f90:170-215` (SRE always steady = .true.).
- `utils_gpl/flow1d_implicit/flow1d_implicit/src/` (SRE, 231 files): `FLOWIT.f90` header; `SOFLOW.f90` (iteration loop 869-1008); `FLOW.f90:366-421` (steady -> theta = 1; omega for all relaxations); `flabcd.f90` (calls FLNORM, FLSTRU, FLQLAB); `flnorm.f90` (whole: ABCDE coefficients, Froude flag, pseudo time); `m_f1dimp.f90:160-206` (defaults); `FLBOCH.f90` (header, 700-820: alpha_B, C^2R, under-relaxation); `FLHYPA.f90` header; `SOCONV.f90` (whole); `FLSOEQ.f90`, `DSWEEP.f90`, `FLBRAN.f90`, `FLSBCO.f90` headers; `FLBOUN.f90:191-252` (boundary relaxation omboun).
- `compute_sediment/m_fm_update_crosssections.f90:205-230` (SRE junction node handling for morphology).
- UM1D2D section 17.12 (manual lines 20073-20150): implicit 1D solver purpose and status.
- TRM section 6.3 and 6.3.1-6.3.3 (manual lines 5455-6130): time discretization, furu, s1ini, s1nod, Newton on volume, poshcheck, CG, CFL.
- `compute/advec.f90:120-300` (uqcx, sqa), `:340-550` (AdvecType 33, 44, 3, Pure1D FM, Pure1D SOBEK).
- `compute/setiadvpure1d.f90` (whole), `prepost/iadvecini.f90` (whole), `compute/setuc1d.f90:100-244` (alpha_mom_1D, alpha_ene_1D).
- `compute/sethigherorderadvectionvelocities.f90:40-170` (MC limiter, chkadvd cutoff).
- grep `froude|supercrit` over `dflowfm_kernel/compute/*.f90`: only advec.f90:744 and sethu.f90:275.
- `compute/sethu.f90:120-300` (upwind depth, epshu closing, weir 2/3 E).
- `compute/poshcheck.f90` (whole), `compute/setkfs.f90` (whole).
- `compute/getprof_1d.f90:60-180` (conveyance at hu, cfuhi).
- `compute/oned_functions.f90:95-115` (nonlin1D forced to 1 for networks); `prepost/flow_flowinit.f90:300-325`.
- `../dflowfm_data/m_flowparameters.f90` defaults (lines 40-969 grepped): iadvec 33, iadvec1D 33, maxNonlinearIterations 100, cflmx 0.7, teta0 0.55, limtyphu 0, limtypmom 4, epshu 1e-4, chkadvd 0.1, jposhchk 2, jaPure1D 0, izbndpos 0, Drop1D false.
- `../dflowfm_data/m_flow.f90:476-477` (epsmaxlev = epsmaxlevm = 1e-8 m); `m_flowtimes.f90:227` (dtmin 1e-4 s).
- `utils_gpl/flow1d/packages/flow1d_io/src/readCrossSections.f90:864-876`; `flow1d_core/src/CrossSections.f90` grep lumped/segmented.
- TRM 6.2.1 (manual lines 3500-3545, eq. 6.14-6.15, remarks 6.2.1-6.2.2); TRM 6.6 (lines 7133-7521, flooding and drying).
- UM1D2D 3.3.1.9 (lines 2540-2660, Pure1D); 3.4.1-3.4.2 (lines 2995-3135, conveyance); 17.4-17.5 (lines 18895-18990, Dpuopt, epshu); lines 11025-11050 (upwind level at boundary, normal-flow test); line 19413 "Advection treatment of Pure1D: To be filled in" (dead end).
- D-Flow1D TRM 2.1-2.4 (lines 9012-9780: staggered grid, upwind h eq. 2.12, theta 0.55 recommendation after eq. 2.43, tridiagonal system eq. 2.47); 2.6 (lines 10629-10946: junctions, eq. 2.112, 2.117-2.121).
- `utils_gpl/flow1d_implicit/flow1d_implicit/src/ASNDMX.f90` header (nodal matrix).
- TRM 6.4 (lines 6130-6320: boundary types eq. 6.147-6.158, izbndpos Algorithm 27); TRM 6.10 (lines 10797-10970, nested Newton).
- `compute/setdtorg.f90` (grep: CFL from outgoing flux); `../dflowfm_data/m_flowtimes.f90:226-234` (dt_max 30 s, autotimestep).
- `m_flowparameters.f90:251-253, 876-877` (jafilter, checkerboard monitor); `compute/filter.F90` head (3D filter); UM1D2D line 33431 (checkerboard monitor output); grep wiggle/checkerboard/spurious over TRM and UM1D2D (only 1D2D-coupling wiggle analysis and the his-file entry: dead ends for 1D).
- D-Flow FM User Manual (non-1D2D) `D-Flow_FM_User_Manual.txt`: not read beyond the grep for FlowSolver (line 27233); the 1D2D manual covers the same keywords.
