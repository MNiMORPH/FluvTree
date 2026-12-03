STATUS: COMPLETE

# Delft3D one-dimensional benchmark of FluvTree flow

Started 2026-12-03. Log of every path checked, command run and result, in order.

**Outcome.** The Delft3D tree (commit 5102fa8e, May 2026; Delft3D 4 and Delft3D FM engines) was not built
(no build products found; `find / -xdev`). D-Flow FM is now built with gfortran 15 in user space (conda env `delft3d`, out-of-tree clone with
51 patched files, `~/models/Delft3D-install/bin/run_dflowfm.sh`). One-dimensional flow runs: the tree's own 1D
test model runs to its end, and the three MASCARET-check cases (normal flow, M2 drawdown in bank, M1 backwater
overbank) run to a steady state. Against FluvTree (divided channel, 2-km cells) the largest depth differences
are 1.4 mm (normal), 52.8 mm (drawdown, at the outlet, where D-Flow FM's boundary sits outside the last node),
and 14.9 mm (backwater); the medians are 0.0000 m (section 7). One-dimensional morphology runs (smoke test,
section 6). The bed-change benchmark is feasible with this build; what it needs and what is unsettled is in
section 8.

## Log

### 1. What the tree is, and whether it was built (checked 2026-12-03)

- `~/models/Delft3D`: Deltares' open-source Delft3D repository (Delft3D 4 and Delft3D FM engines together;
  README.md). `git log -1`: commit 5102fa8e6a4fda73d5cc429ff46ddc67da07f729, Mon May 18 13:31:23 2026 +0200,
  "Merge pull request #877 from Deltares/tc/task/DEVOPSDSC-958-copy-failed-cases". Working tree clean.
- Not built. No `build_*` or `install_*` directory in the tree (`ls`, `find -maxdepth 3 -name 'build*'`).
  `find / -xdev -name dflowfm -o -name dimr -o -name 'libdflowfm*' -o -name d_hydro -type f`: nothing.
  `which dflowfm dimr d_hydro`: nothing. No conda environment for Delft3D (`ls ~/anaconda3/envs`).
- Build system: `build.sh <config>` runs `cmake ./src/cmake -D CONFIGURATION_TYPE=<config>` with build in
  `build_<config>` and install in `install_<config>` (both inside the tree; so `build.sh` was not used, and cmake was called directly with build and install
  directories outside the tree, section 2). Deltares' supported Linux route is Docker containers with Intel
  oneAPI (`doc/compiling_Linux.md`, `ci/dockerfiles/linux/`). No docker, podman, apptainer or singularity on
  this machine (`which`). A GNU compiler file exists: `src/cmake/compiler_options/gnu.cmake`.
- Dependencies required on Linux for dflowfm (from `src/cmake/CMakeLists.txt`, `dflowfm_kernel/CMakeLists.txt`,
  `third_party_open/fortrangis/cmake_deltares/CMakeLists.txt`): MPI, pkg-config modules `netcdf`,
  `netcdf-fortran`, `PETSc`, `proj`, `gdal`, library `uuid`. METIS, shapelib, expat, getopt, sqlite are
  vendored in `src/third_party_open`. Deltares' container pins PETSc 3.24.5, netcdf-c 4.9.2,
  netcdf-fortran 4.6.1 (`ci/dockerfiles/linux/third-party-libs.Dockerfile`).
- Present on the system: gfortran 13.3.0 (Ubuntu), Open MPI `mpif90` wrapping gfortran, cmake 3.28.3, gcc/g++;
  pkg-config modules netcdf, PETSc (3.19.6, Ubuntu), proj (9.4.0), gdal (3.8.4), uuid. No Intel compilers
  (`which ifx ifort`: nothing). MISSING: netcdf-fortran (`nf-config` absent, no `libnetcdff-dev`).
  System PETSc 3.19 is older than the pinned 3.24.5 (Fortran API changed in between; risk).
- Machine: 16 cores, 46 GB RAM, 80 GB free on / (`nproc`, `free -g`, `df -h`).
- Decision: build in a dedicated user-space conda environment `delft3d` (conda-forge: compilers, openmpi,
  netcdf-fortran, petsc 3.24, proj, gdal, libuuid, cmake, pkg-config) so the whole toolchain is consistent;
  build and install directories outside the tree and outside the FluvTree repository:
  `~/models/Delft3D-build/` (build) and `~/models/Delft3D-install/` (install).

### 2. Build environment (2026-12-03)

Command (log `~/models/Delft3D-conda-create.log`, exit 0):

    conda create -y -n delft3d -c conda-forge --override-channels "petsc=3.24" "mpi=*=openmpi" openmpi \
      "netcdf-fortran=*=mpi_openmpi*" "libnetcdf=*=mpi_openmpi*" proj gdal libuuid cmake=3.30 make pkg-config \
      fortran-compiler c-compiler cxx-compiler python=3.12

Resolved (`conda list -n delft3d`): gfortran 15.3.0, openmpi 5.0.10, petsc 3.24.6, libnetcdf 4.10.1,
netcdf-fortran 4.6.4, hdf5 2.2.0, proj 9.9.0, gdal 3.13.3, libuuid 2.42.4, cmake 3.30.5.
- First configure failed: `src/third_party_open/precice/CMakeLists.txt` requires pkg-config `libprecice` (plus
  Boost log/log_setup/program_options/thread and LibXml2) on Unix, unconditionally for dflowfm. Added:
  `conda install -n delft3d -c conda-forge --override-channels "precice>=3" "mpi=*=openmpi" "petsc=3.24" libboost-devel libxml2`
  (conda-forge name is `precice`, not `libprecice`); resolved precice 3.4.0, libboost-devel 1.88.0.
- Second configure failed at `dflowfm_kernel/CMakeLists.txt:262` (`set_target_properties ... COMPILE_FLAGS
  ${openmp_flag}`): `openmp_flag` is set only in `compiler_options/intel.cmake`, not in `gnu.cmake`. Passed it
  as a cache variable, no source edit: `-D openmp_flag=-fopenmp`.
- Configure succeeded with `~/models/Delft3D-build/configure.sh` (script kept there; log `configure.log`):

      source ~/anaconda3/etc/profile.d/conda.sh; conda activate delft3d
      export FC=mpifort CC=mpicc CXX=mpicxx PKG_CONFIG_PATH=$CONDA_PREFIX/lib/pkgconfig CMAKE_PREFIX_PATH=$CONDA_PREFIX
      export CMAKE_INCLUDE_PATH=$CONDA_PREFIX/include CMAKE_LIBRARY_PATH=$CONDA_PREFIX/lib
      cmake ~/models/Delft3D/src/cmake -G "Unix Makefiles" -B ~/models/Delft3D-build/dflowfm \
        -D CONFIGURATION_TYPE=dflowfm -D CMAKE_BUILD_TYPE=Release \
        -D CMAKE_INSTALL_PREFIX=$HOME/models/Delft3D-install -D openmp_flag=-fopenmp
- First build (`cmake --build . --parallel --target install`) failed in C: GCC 15 defaults to C23, which
  rejects old prototypes in `third_party_open/triangle/triangle.c` and a pointer type in
  `deltares_common_c/src/bmi_shared_lib_fortran_api.c`. Added to the configure line (no source edit):
  `-D "CMAKE_C_FLAGS=-std=gnu17 -Wno-error=incompatible-pointer-types"`.
- Second build failed in the unit-test framework only (`third_party_open/f90tw`: its Fortran flags are joined
  with a `;`, so the shell sees `-ffree-line-length-none` as a command). Not needed to run the model; the build
  now names its targets: `cmake --build . --parallel 12 --target dflowfm-cli dflowfm_dll`
  (`~/models/Delft3D-build/build.sh`, log `build.log`).
- Third build failed in `deltares_common/src/m_alloc.f90:32`: `use m_alloc_handwritten, only: ..., reallocP, ...`
  but `reallocP` is defined only in the generated `m_alloc_generated.f90` (gfortran: "Symbol 'reallocp'
  referenced at (1) not found in module 'm_alloc_handwritten'"). A source error at this commit (from
  586d8816a2 "refactor malloc cmake (#772)"); needs a one-word source change. To keep `~/models/Delft3D`
  untouched, the build now uses a separate local clone at the same commit,
  `git clone ~/models/Delft3D ~/models/Delft3D-build/src-gnu`, with patches recorded by `git diff` in that
  clone (`~/models/Delft3D-build/gnu-patches.diff`). Patch 1: drop `reallocP` from that `use ... only` list.
  `configure.sh` now points cmake at `~/models/Delft3D-build/src-gnu/src/cmake`.
- Further GNU-only source fixes in the clone (all Intel extensions or non-standard code that ifx accepts and
  gfortran 15 rejects): patch 2, `unit_utils.f90` character array constructors of unequal lengths, typed as
  `[character(len=IdLen) :: ...]`; patch 3, `== .true.` / `== .false.` on logicals (`properties.f90:1795`,
  `fm_external_forcings_init.f90:969`); patch 4, `character(len=*), value` dummies
  (`flow1d_core/src/structures.f90` GetStrucType_from_string, `dflowfm_data/m_map_his_precision.f90`);
  patch 5, `form='binary'` -> `form='unformatted', access='stream'` (36 places in `utils_gpl/flow1d_implicit`);
  patch 6, trailing comma before `)` in argument lists (4 places in `utils_gpl/flow1d_implicit`).
  Build loop: `~/models/Delft3D-build/build_k.sh` (`make -k`, to list errors).

### 3. The cases (2026-12-03)

The SAME cases as `docs/analysis-mascaret-check` (geometry, discharge, roughness, downstream boundary); FluvTree
side regenerated here at FluvTree HEAD d93f59f by running that check's own script from this directory:

    cd docs/analysis-delft-benchmark
    PYTHONPATH=../../src python ../analysis-mascaret-check/ours.py        > fluvtree_output.txt
    PYTHONPATH=../../src python ../analysis-mascaret-check/ours.py debord > fluvtree_debord_output.txt

It writes `case_<name>_m<m>[_debord].json` here (m = 1, 2, 4: cells of 2 km, 1 km, 500 m). Cases: `normal_flow`
(level at base level = normal level, 0.0 m), `drawdown` (-1.5 m, in bank, M2), `backwater_overbank` (+3.0 m,
overbank, M1). The normal flow is bankfull, so an in-bank M1 or an overbank M2 does not exist in this geometry:
any backwater goes overbank and any drawdown stays in bank.

MASCARET rerun with whole profiles saved (`mascaret_profiles.py`, same set-up as
`../analysis-mascaret-check/mascaret_side.py`; `conda run -n mascaret python mascaret_profiles.py`, output
`mascaret_profiles_output.txt`): water level at x = 0 is 30.2967 m in all three cases (as in the earlier check's
`mascaret_side_output.txt`), and the imposed levels 0.0000, -1.5000, 3.0000 m at x = 202000 m.

### 4. Alternatives checked for the bed-change benchmark (2026-12-03)

- BASEMENT 4.2 (`~/models/BASEMENT_v4.2.0_linux64_ubuntu24`): HAS a one-dimensional module. The package
  ships `doc/basement/doc_BASECHAIN_GEOMETRY.html` and the BASEMD binaries (`BMv4_BASEMD_setup`,
  `BMv4_BASEMD_omp`, `BMv4_BASEMD_results`), already installed in `/usr/bin` (`ls /usr/bin`;
  `BMv4_BASEMD_omp --help` prints "BASEMENT v4.2.0 (v4.2.0) BASEMD omp binary"). The reference manual
  `/usr/share/doc/basement/50_Reference_Manual_BASEMD.pdf` (pdftotext) describes BASEchain: Saint-Venant
  equations, one-dimensional bed-load transport per grain class (section 1.2.3.1), Meyer-Peter and Mueller among
  the closures. The clinic folder has a 1D morphodynamic example:
  `Clinic_BASEMENT/hands-on/Morphodynamics_200d/model.json` (`"BASEMD": {"BASECHAIN_1D": ...}`, geometry
  `AR_geometry.bmg` with cross-sections given as (y, z) node lists, friction slices, a soil definition on the
  bottom slice). Not run here. Conda env `basement` exists (`conda env list`) but has no `bin` directory.

### 5. How one-dimensional flow is set up in D-Flow FM (from the source at 5102fa8e)

- Input: an `.mdu` with `NetFile` (UGRID netCDF holding a `network` topology of branches and a `mesh1d` of
  computational nodes along them), `CrossDefFile` (`crsdef.ini`), `CrossLocFile` (`crsloc.ini`), `FrictFile`
  (one roughness `.ini` per friction section), `IniFieldFile`, `ExtForceFileNew` (`[Boundary]` blocks with
  `nodeId` = a network end node, forcing in a `.bc` file). Run by `dflowfm --autostartstop <mdu>` (or through
  `dimr`). File formats taken from `src/test/engines_gpl/dflowfm/packages/test_dflowfm/test_data/IniField1dField*`
  and the readers `utils_gpl/flow1d/packages/flow1d_io/src/readCrossSections.f90`.
- Compound section: a tabulated (`type = zw`) definition with `mainWidth` and `fp1Width` and
  `frictionIds = Main;FloodPlain1`. `GetTabulatedSizes` (`flow1d_core/src/CrossSections.f90:1855`) splits the area
  and wetted perimeter into main and floodplain by width (vertical split; the interface is not wetted
  perimeter; valley walls above the table top are added to the floodplain's perimeter). `getprof_1d.f90:130-170`:
  the conveyance is summed over sections and the friction is `cfuhi = g / (K / A)**2`, i.e. S_f = (Q / K)**2:
  the divided-channel method, the same composition as FluvTree's default, NOT MASCARET's Debord formula.
  Measurement of what that means for the profiles is in the table below; this paragraph is reading of code.
- One-dimensional morphology: present in this version. `compute_sediment/m_fm_update_crosssections.f90`
  (`fm_update_crosssections`, called from `m_fm_bott3d.f90:1873`) converts the bed change of a 1D node into a
  change of its tabulated cross-section: below the level where the flow width first exceeds the main-section
  width, levels move proportionally to their depth below that level; deposition beyond that fills upward level
  by level. Only `zw` (tabulated) sections are updated; any other type prints "Bed level updating has not yet
  implemented for cross section type". Transport formulas come from the shared morphology library
  (`utils_lgpl/morphology`, the same `.sed`/`.mor` input as Delft3D 4; e.g. `plugin_delftflow_traform` compiles
  `engelund_hansen.f90`, `general_engelund_hansen.f90`).

Choices made for the Delft cases (proposals, to be confirmed or changed):
- node spacing DX = 100 m, the spacing of MASCARET's sections in the earlier check;
- the width steps from b to B over EPS = 0.001 m above the bank top, because the table's levels must increase;
- initial condition: water depth = bank height everywhere; constant boundaries; run 30 days; steady state judged
  by the largest change of water level between the last two daily map outputs (printed, not thresholded).
- The Makefile build spent more than 20 min of one core in `cmake -E cmake_depends` for `dflowfm_kernel`
  (`ps`). Switched to Ninja (`conda install -n delft3d -c conda-forge ninja`): `configure_ninja.sh` (same as
  `configure.sh` with `-G Ninja -B ~/models/Delft3D-build/dflowfm-ninja`) and `build_ninja.sh`
  (`cmake --build . --parallel 12 --target dflowfm-cli dflowfm_dll -- -k 0`), log `build_ninja.log`.
- Ninja rounds, more GNU-only fixes in the clone: patch 7, a C-comment opener `*.tim/*.bc` inside a Fortran
  comment that gfortran's cpp reads as an unterminated `/*` (`fm_external_forcings_data.f90:421`); patch 8,
  `.not.` on an integer function (`m_fm_icecover.f90:201`, `== 0` instead); patch 9, `!$OMP SIMD ASSERT`
  (Intel clause) -> `!$OMP SIMD` (`links_to_centers.f90`); patch 10, an indented `#if` that traditional cpp
  does not see (`dflowfm_gui/intini.F90`); patch 11, another `character(*), value` dummy
  (`read_statistical_output.f90`); patch 12, `if (jampi)` on an integer (`partition.F90:6402`, `== 1`);
  patch 13, a character array constructor of unequal lengths (`caching.f90:61`). Flag: a 512-character line
  limit is exceeded in `flow_f0isf1.f90`; added `-D "CMAKE_Fortran_FLAGS_RELEASE=-O2 -ffree-line-length-none"`.
- More GNU-only fixes (patch 14 onward): integer used as logical, `if (x)` -> `if (x /= 0)` or `== 1`
  (`unstruc_netcdf.f90:9587,11096` ja_icecover; `unstruc_model.f90:3570` jaspacevarcharn; `setumod.f90:897`
  jasfer3D); submodules re-importing `dp` that the host already gives (`m_dambreak_breach_submodule.f90`,
  `fm_external_forcings_init.f90`); `import t_dambreak` inside module procedures (3 lines removed); a
  duplicate wrong import `use time_class, only: ..., ecgetvalues` (`fm_external_forcings_update.f90:58`);
  `c_loc` not visible in `flow_init_structurecontrol_implementation.f90` (added
  `use, intrinsic :: iso_c_binding, only: c_loc, c_f_pointer`); implied-do loops with a type spec
  `[(..., integer :: i=1, n)]` (34 places, `unc_write_his.F90`, `fm_external_forcings_init.f90`), type spec
  removed and `integer :: i` declared in the 4 routines.
- Last GNU fixes: a generic interface named like its own module procedure, which gfortran then cannot resolve
  as a type-bound procedure (`laterals.f90`, interfaces `initialize_flow_parameter`, `update_flow_parameter`
  made nameless); `'(I)'` format without a width (`unstruc_bmi.F90:1491`, list-directed read instead); a
  rank-3 pointer given a rank-2 shape (`bmi_set_var.inc:158`, qqlat; a source bug); `integer, external ::
  irand` -> `intrinsic :: irand` (`saadf.F90`); eight private procedures of `fm_external_forcings` used only by
  its submodule, which gfortran drops at compile time (undefined at link), made public.
- BUILD SUCCEEDED 2026-12-03 06:13: `~/models/Delft3D-build/dflowfm-ninja/dflowfm_cli_exe/dflowfm` and
  `dflowfm_lib/libdflowfm.so`. `dflowfm --version` prints "Deltares, D-Flow FM Version 1.2.184.Unknown";
  "Compiled with support for: OpenMP yes, MPI yes, PETSc yes, METIS yes, PROJ yes, Shapelib yes, GDAL yes".
  Installed by copying (the `install` target would build everything, tests included):
  `~/models/Delft3D-install/bin/dflowfm`, `~/models/Delft3D-install/lib/libdflowfm.so`, and the wrapper
  `~/models/Delft3D-install/bin/run_dflowfm.sh` (activates conda env `delft3d`, OMP_NUM_THREADS=1 default).
  All source changes: `~/models/Delft3D-build/gnu-patches.diff` (`git diff` in the clone; 46 files,
  115 insertions, 108 deletions). `~/models/Delft3D` itself is unchanged (`git status --short`: empty).
- First run of the tree's own 1D test model (`src/test/engines_gpl/dflowfm/packages/test_dflowfm/test_data/
  IniField1dField_waterdepth_cross_section`, copied to the scratchpad) stopped: "Cannot create output directory
  "DFM_OUTPUT_dflow1d\"". Cause: `deltares_common/src/system_utils.F90` chooses `FILESEP = '/'` only
  `#if defined(__linux__)`, and gfortran's preprocessor does not define `__linux__` (checked with a 9-line test
  program: it printed "notlinux"); ifx does. Fix by flag, not source: Fortran release flags now
  `-O2 -ffree-line-length-none -D__linux__` (full rebuild). `__linux__` is tested in that one file only
  (`grep -rl __linux__`).
- Runtime crashes (segmentation faults) with gfortran, found with a debug-symbol build
  (`configure_ninja_dbg.sh` / `build_ninja_dbg.sh`, flags `-O0 -g -fbacktrace`, directory
  `~/models/Delft3D-build/dflowfm-ninja-dbg`) and `gdb -batch -ex run -ex bt`. All are code that is undefined
  in Fortran but that the Intel runtime tolerates: a scalar assigned to, or `size()` taken of, an unallocated
  array or a null pointer, and undefined local pointers handed to `reallocP` (which tests `associated`). Fixed
  by guards in the clone: `nearfield.f90` (reset of nf_entr_start/end), `ini_transport.f90` (ndeltasteps,
  jaupdatehorflux, jaupdateconst without constituents), `inifcori.f90` (size of fcori), `icecover_module.f90`
  (size of ice_area_fraction), `caching.f90` (thin dams), `unstruc_netcdf.f90` (nodeidx_inverse; four remap
  pointers given `=> null()`), `set_model_boundingbox.F90` (`nullify (lonn, latn)`), and in
  `unc_write_his.F90` 8 zero-trip character array constructors `[(trimexact(...), i=1, n)]` that gfortran
  evaluates once even when n = 0 (wrapped in `if (n > 0)`). Input fix in the cases: `Conveyance2D = -1`
  (the default gave "bed-level type and conveyance type do not match"; the tree's 1D test mdu sets -1).
- PROOF OF THE BUILD (2026-12-03 06:30): the tree's own 1D model
  `src/test/engines_gpl/dflowfm/packages/test_dflowfm/test_data/IniField1dField_waterdepth_cross_section/dflow1d.mdu`
  (5 branches, 168 1D nodes, tabulated sections, Chezy 45), copied to the scratchpad and run with
  `dflowfm --autostartstop dflow1d.mdu` (debug binary under gdb): "exited normally"; dia file: "simulation
  period (s) : 86400.0000000000", "total computation time (s) : 0.3182133150"; map and his files written.
  No reference output for it is in the tree (the testbench data are fetched from Deltares' MinIO store), so this
  proves that the 1D path runs, not that its numbers match Deltares' builds.
- Cross-section type: `type = zw` takes a single `frictionId` (the run warned "Incorrect keyword 'frictionIds'
  ... Did you mean 'frictionId'?"; it then falls back to the default section names Main, FloodPlain1, so the
  roughness was the same). The cases now use `type = zwRiver`, the river variant that reads `frictionIds`
  (`readCrossSections.f90:361`).

### 6. One-dimensional morphology: smoke test (2026-12-03)

`delft_morphology_smoke.py` (output `delft_morphology_smoke_output.txt`, run directory
`work_delft_morphology_smoke/`). A SMOKE TEST of whether 1D morphology runs, with arbitrary numbers (stated in
the script's docstring; they are not FluvTree's sand case and are not a benchmark): 20 km channel, nodes every
200 m, compound zwRiver section (b 100 m, bank 4 m, B 1000 m), n 0.03, slope 2e-4, Q 500 m3/s, outlet water level
2 m above the outlet bank top, one bed-load fraction D50 0.5 mm, Engelund-Hansen (`TraFrm = 1`, `ACal = 1`),
MorFac 100, MorStt 1 day, 5 hydrodynamic days, default bed boundary conditions.

What the input needs (learned from the failed attempts, each printed by dflowfm):
- `.sed` with `TraFrm = 1` needs `ACal` ("No value obtained for parameter ACal without default value").
- "A unique cross section definition is needed at every grid point for morphological updating. 100 errors
  detected." The 1D bed update edits the cross-section definitions, so every computational node needs its own
  cross-section location with its own definition (101 definitions and locations here). The flow cases do not
  need this (two shared locations suffice).
- MDU `[sediment]`: `Sedimentmodelnr = 4`, `SedFile`, `MorFile`.

Result (measured; `delft_morphology_smoke.py extract`): dflowfm exit code 0; map variables include
`mesh1d_mor_bl`, `mesh1d_sbn`, `mesh1d_sbt`, `mesh1d_mor_crs_z`; morphological time at the end 1.10 yr; bed
change (mesh1d_mor_bl, end minus start) 0.0000 m at x = 0 (the inflow node), +0.3791 m at 2 km, +1.9175 m at
10 km, +3.1266 m at 18 km, +6.0452 m at 20 km; largest rise 7.9200 m at x = 19.6 km. At x = 20 km the bed ends at
2.0452 m, above the floodplain level there (0.0 m): the update filled the channel and went on up, as the
cross-section update routine is written to (section 5). Interpretation of the magnitudes is not attempted: the
inflow sediment boundary was left at its default and was not inspected.

### 7. Flow benchmark results (2026-12-03)

Delft runs: `python delft_cases.py` (output `delft_cases_output.txt`): the three cases in parallel, release
binary, dflowfm exit code 0 for each; computation time (dia files) 1062 s (normal flow), 1211 s (drawdown),
1029 s (backwater). Steady state: the largest change of water level between the maps at t = 2505600 s and
t = 2592000 s (days 29 and 30) is 0.0000 mm in all three cases (map output is single precision; at 30 m one
unit in the last place is about 2e-6 m). History of the normal-flow run (daily largest change, mm): 178.1, 180.6,
75.9, 75.9, 1.78, 1.42, 1.03, 0.95, 0.90, 0.88, 0.86, 0.85, 0.82, 0.52 for days 1 to 14 (a disturbance of about
1 mm traveling downstream about 17 km per day, by the node of the largest change).

Comparison: `python compare.py` (output `compare_output.txt`), pasted:

    Columns:
      case      : case name (level at base level relative to the normal level: normal 0, drawdown -1.5 m, backwater +3.0 m)
      A - B     : the two water surfaces differenced; FT = FluvTree divided channel, FTd = FluvTree with Debord,
                  D = D-Flow FM 1D, M = MASCARET; (2 km) / (500 m) = FluvTree cell size, which sets the comparison points
      n         : number of comparison points
      max|dh|   : largest absolute difference in flow depth (= in water level) over the points [m]
      med|dh|   : median absolute difference in flow depth over the points [m]
      at x      : position of the largest difference [km]
    
                    case            A - B     n  max|dh| [m]  med|dh| [m]  at x [km]
             normal_flow    D - FT (2 km)   101       0.0014       0.0000      200.0
             normal_flow   D - FTd (2 km)   101       0.0014       0.0000      200.0
             normal_flow     D - M (2 km)   101       0.0033       0.0033        4.0
             normal_flow    FT - M (2 km)   101       0.0033       0.0033        0.0
             normal_flow   FTd - M (2 km)   101       0.0033       0.0033        0.0
             normal_flow   D - FT (500 m)   404       0.0017       0.0000      201.5
             normal_flow  D - FTd (500 m)   404       0.0017       0.0000      201.5
             normal_flow    D - M (500 m)   404       0.0033       0.0033        1.5
             normal_flow   FT - M (500 m)   404       0.0033       0.0033        0.0
             normal_flow  FTd - M (500 m)   404       0.0033       0.0033        0.0
    
                drawdown    D - FT (2 km)   101       0.0528       0.0000      200.0
                drawdown   D - FTd (2 km)   101       0.0528       0.0000      200.0
                drawdown     D - M (2 km)   101       0.0192       0.0036      200.0
                drawdown    FT - M (2 km)   101       0.0336       0.0035      200.0
                drawdown   FTd - M (2 km)   101       0.0336       0.0035      200.0
                drawdown   D - FT (500 m)   404       0.0382       0.0000      201.5
                drawdown  D - FTd (500 m)   404       0.0382       0.0000      201.5
                drawdown    D - M (500 m)   404       0.0367       0.0036      201.5
                drawdown   FT - M (500 m)   404       0.0078       0.0035      156.5
                drawdown  FTd - M (500 m)   404       0.0078       0.0035      156.5
    
      backwater_overbank    D - FT (2 km)   101       0.0149       0.0000      182.0
      backwater_overbank   D - FTd (2 km)   101       0.0109       0.0000      172.0
      backwater_overbank     D - M (2 km)   101       0.0137       0.0032      182.0
      backwater_overbank    FT - M (2 km)   101       0.0286       0.0032      182.0
      backwater_overbank   FTd - M (2 km)   101       0.0061       0.0032      184.0
      backwater_overbank   D - FT (500 m)   404       0.0121       0.0000      181.5
      backwater_overbank  D - FTd (500 m)   404       0.0106       0.0000      180.5
      backwater_overbank    D - M (500 m)   404       0.0137       0.0032      181.5
      backwater_overbank   FT - M (500 m)   404       0.0258       0.0032      181.5
      backwater_overbank  FTd - M (500 m)   404       0.0050       0.0031      160.5
    

Measured at the downstream end (D-Flow FM node at x = 202000 m, the base level, against the imposed level;
`delft_<case>.json`): normal flow 0.0018 m vs 0.0 m; drawdown -1.4501 m vs -1.5 m; backwater 3.0002 m vs 3.0 m.
MASCARET's last section is at the imposed level in all three (0.0, -1.5, 3.0). D-Flow FM's default
`Izbndpos = 0` puts the water-level boundary outside the last node. One test with `Izbndpos = 1`
(drawdown, started from the steady profile as an initial 1dField, 2.5 days, scratchpad, not converged: largest
change 1.3 mm in the last half day) gave -1.4740 m at x = 202000 m. The drawdown maxima at x = 200 km and
201.5 km in the table sit where this boundary offset acts.

Measurements only, no thresholds applied. The FluvTree-vs-MASCARET rows reproduce the earlier check
(`../analysis-mascaret-check/README.md`: 3.3 mm normal; 33.6 / 7.8 mm drawdown on 2-km / 500-m cells; 28.6 /
25.8 mm overbank, and 6.1 / 5.0 mm with Debord), so the regenerated FluvTree side at d93f59f is unchanged.

Interpretation (hypotheses, not tested):
- D-Flow FM composes the compound section by the divided-channel method (section 5), as FluvTree's default
  does. In the backwater case its largest difference from FluvTree (14.9 mm on 2-km cells, 12.1 mm on 500-m
  cells, near x = 182 km where flow leaves the channel) is smaller than FluvTree's from MASCARET (28.6, 25.8 mm),
  and close to its difference from MASCARET (13.7 mm). D-Flow FM sits between the two there; a momentum
  equation without a velocity-distribution coefficient against FluvTree's energy equation with one is a
  candidate for the remainder, not checked.
- Away from the outlet the median differences D - FT are 0.0000 m in all cases (to 0.05 mm), i.e. the two
  resistance laws and sections are the same; the 3.3 mm median against MASCARET is the offset already present
  at normal flow (MASCARET's section tabulation, per the earlier check's hypothesis).

### 8. The later bed-change benchmark (fixed width, under a backwater): feasibility (report only)

Feasible with this build. What exists and was run: 1D flow on a compound section (section 7) and 1D bed update
with Engelund-Hansen (section 6). What the benchmark input needs (from the source and from the smoke test):
- one zwRiver cross-section definition per computational node (required for morphological updating);
- `.sed`: one fraction, `SedTyp = bedload`, `SedDia`, `RhoSol`, `CDryB` (sets porosity), `IniSedThick`, and the
  formula: `TraFrm = 1` Engelund-Hansen (`ACal`, `RouKs` default 1, `SusFac` default 0), `TraFrm = 2`
  Meyer-Peter-Mueller (`ACal`), or `TraFrm = 4` the general formula (`ACal`, `PowerB`, `PowerC`, `RipFac`,
  `ThetaC`), from `utils_gpl/morphology/packages/morphology_io/src/rdtrafrm.f90:1316-1346`;
- `.mor`: `MorFac`, `MorStt`, `BedUpd`, `MorUpd`, and per open boundary a `[Boundary]` block with `Name` and
  `IBedCond` (`rdmor.f90:745-771`; default 1 = fixed bed level, `rdmor.f90:128`); `IBedCond = 4` or `5` reads
  a transport time series from the file named by `BcFil` (`m_fm_bott3d.f90:818-826`), which is how a step in
  sediment supply would be imposed; `[Numerics] Pure1D` exists (`rdmor.f90`, read_morphology_numerical_settings);
- a raised base level: a step in the `waterlevelbnd` time series of `boundaries.bc`.
- In 1D the transport is computed with the main-channel velocity and the main section's Chezy
  (`getprof_1d.f90`: `u_to_umain`, `frcu_mor = cz_sub(1)`), and the bed change goes into the main section of
  the node's own cross-section, below the bank-top level first, and into the floodplain only once the channel
  is full (`m_fm_update_crosssections.f90`).

What is missing or unsettled:
- Which width receives the deposit. D-Flow FM puts it in the channel (main section) until the channel is full.
  FluvTree's docstring says the sediment balance moves the valley floor `z` with the thalweg at `z - H`;
  whether its Exner width is b or B was not checked here (UNVERIFIED). The two must be made the same before a
  bed-change comparison means anything. Proposal: start with the case without a floodplain (b = B, a plain
  rectangular section), where both put the deposit over the same width; add the floodplain second.
- The name the morphology `[Boundary]` block must carry for a 1D node boundary (`nodeId` `up`?) was not
  established (UNVERIFIED); the smoke test left the defaults.
- The downstream boundary placement (section 7) should be settled first, since aggradation behind a raised
  base level starts there.
- No reference result from Deltares for this GNU build: the tree's testbench data live on Deltares' MinIO store,
  and their Docker images need docker (not installed; installing needs sudo). The build is gfortran 15 with 51
  patched files (`~/models/Delft3D-build/gnu-patches.diff`), several of them guards around code whose behavior
  is undefined in Fortran. A second, independent model on the same bed-change case would guard against a
  build artifact.
- Cost: a 30-day flow run on 2021 nodes took 1029 to 1211 s of computation (dia files); a morphodynamic run
  would use MorFac to reach decades.

Least-cost alternative, if a second model is wanted: BASEMENT 4.2 BASEchain (section 4) is installed in
`/usr/bin`, is one-dimensional, has bed-load transport per grain class with Meyer-Peter and Mueller among the
closures, and ships a 1D morphodynamic example. Not run here. MASCARET's COURLIS: its Fortran modules are in
the `mascaret` env (`find ~/anaconda3/envs/mascaret -iname '*courlis*'`: `m_profil_courlis_t.mod`,
`m_lecgeomcourlis_i.mod`, ...); the earlier check's README calls it channel-only and single-reach (not verified
here). SOBEK: `which sobek` finds nothing; not searched further. From memory, UNVERIFIED: SOBEK 3 is the
Windows-only predecessor of the D-Flow FM 1D code used here, so it adds little as an independent check.

## Files

- This directory: `REPORT.md`; `delft_cases.py` (writes and runs the Delft cases, writes `delft_<case>.json`);
  `mascaret_profiles.py`; `compare.py`; `delft_morphology_smoke.py`; outputs `*_output.txt`;
  `case_*.json` (FluvTree, by `../analysis-mascaret-check/ours.py`); `work_delft_<case>/` (Delft inputs, and
  `output/river_map.nc` of about 4 MB each), `work_mascaret_<case>/`, `work_delft_morphology_smoke/`.
  Proposal: commit the inputs and scripts, not the `output/` folders (regenerated by `delft_cases.py`).
- Outside the repository: conda env `delft3d`; `~/models/Delft3D-build/` (clone `src-gnu`, build directories
  `dflowfm`, `dflowfm-ninja`, `dflowfm-ninja-dbg`, scripts `configure*.sh`, `build*.sh`, `dbg_try.sh`, logs,
  `gnu-patches.diff`); `~/models/Delft3D-install/` (`bin/dflowfm`, `bin/run_dflowfm.sh`, `lib/libdflowfm.so`).
  The unused Makefile build directory `~/models/Delft3D-build/dflowfm` can be deleted.

Note on binaries: the flow cases (section 7) and the smoke test (section 6) ran with the release build made
before the last patch (`unc_write_his.F90`, zero-trip constructors, needed only when a his file with
structures is written; the cases write no his file). The final release build, with all patches, was copied to
`~/models/Delft3D-install/bin/dflowfm` afterwards; the 1D test model of the tree was proven with the debug build
of that same final source.
Check of the installed final release binary on the same 1D test model (scratchpad copy, `run_dflowfm.sh
--autostartstop dflow1d.mdu`): exit code 0; "simulation period (s) : 86400.0000000000", "total computation
time (s) : 0.3225868081".

### Correction (added 2026-12-03, from `../analysis-bedchange-benchmark/REPORT.md` section 3)

The morphology smoke test of section 6 is invalid as a result. Its cross-sections carried the bed in each
location's `shift`, and D-Flow FM's 1D bed update (`m_fm_update_crosssections.f90`) drops the shift (its own
"TODO"), so the bed was reset toward 0 m from the first step: the reported bed changes (+0.3791 m at 2 km to
+7.92 m at 19.6 km) are that artifact. What section 6 still shows: the morphology input is read and the run
completes. 1D morphology needs absolute section levels with shift 0.
