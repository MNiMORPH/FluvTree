# Tofelde et al. (2019) experiments: transient hydraulic geometry under enhanced supply

STATUS: IN PROGRESS

Started 2026-12-06. Sources checked are logged below as they are checked.

## Source log

### Local (checked 2026-12-06)

- Paper text: `~/projects/alluv-no-knickpoints/agents/text/O/kn/Tofelde et al. - 2019 - ....txt` (1635 lines, read in full for Methods and Results). PDF in `~/Dropbox/references/`.
- `~/Dropbox/Papers/Completed/TerraceAggradationIncision_Experiments/`:
  - `demProcess.py`: raw scans are SICK `*_Composite*.DAT` float32 grids 2401 x 3936 (1 mm), read from `/media/awickert/Elements/Fluvial 2015/15*/Processed/`; cropped to rows 410-2110, cols 300-3700; values > 480 mm and -9999 set NaN; mm -> m; nulls filled bilinearly in GRASS. That external drive is NOT mounted (`/media/awickert` is empty).
  - QGIS projects point to `/data3/TerraceExperiment/DEM_geoTIFF/151111_T_Ref_01__DEM__00{16,22}.tif` (absent: no `/data3`), `../../../151121_T_IWMC_01__DEM__0015.tif` and `../../../151210_T_and_MC_IW_DW_01__DEM__0008.tif` (PRESENT in `~/Dropbox/`, 46.3 MB each), and `../../../../dem_151117_T_DW_IW_01_Scan0014.tif` (absent).
  - `summary_runs.docx`: run log for the Nov 2015 runs (MC_ref_01 3 Nov, MC_DS_01 5 Nov = DQs,in, MC_IW_01 9 Nov = IQw, and the tributary runs T_*). It does NOT contain the increased-supply main-channel run (IQs,in_DQs,in).
  - `MissingDEMs`: DEMs missing for T_IWMC 13-17, T&MC_IW_DW (all but first), T_DW_IW, MC_DW_IW, MC_ref02, MC_IW_IW 1-13.
  - `GRLP_Qs_Qw_Tofelde_Experiments*.py`: Q_0 = 9.5e-5 m3/s, Q_s_0 = 8.385e-7 m3/s (= 1.3 mL/s x 0.645, i.e., solids without pores), B_0 = 0.20 m, S0 = 0.075, empirical transport multiplier 1/4.64; no observational data.
  - `.ods` files are hopper/water calibrations, not run data.
- Filesystem-wide `find` (whole root, time-boxed) for run-name patterns (T_Ref_01, IWMC, MC_IW, T_DW_IW, `_Scan00`, `*Composite*.DAT`, `TerraceExperiment`, `Fluvial 2015`) and for `1511*`/`1512*` files under `~`: only the two Dropbox DEMs above, one raw composite TIF `~/Dropbox/Pictures/2020/08/151130_T_IW&SMC_DSMC_01_Scan0001_Composite...Topo.TIF` (a tributary run, first scan), and SAFLIC_2016 movies of MC_IW_01 (IQw run). No `/data`, `/mnt` empty, no external mounts.
- CONCLUSION (local): no DEM of the increased-supply run exists on this machine. The two local DEMs are of tributary runs (T_IWMC, T_and_MC_IW_DW), not part of the 7 runs in the paper's Table 1 as far as names tell.

