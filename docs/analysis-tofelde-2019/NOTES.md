# Tofelde et al. (2019) experiments: transient hydraulic geometry under enhanced supply

STATUS: COMPLETE (see end)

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

### Online (checked 2026-12-06)

- Paper's Data availability (text line 1221-1230): "Topographic data from laser scans, overhead photographs, time-lapse movies, and experiment documentation have been published through the Sediment Experimentalists Network Project Space to the SEAD Internal Repository", https://doi.org/10.26009/s0ZYPUYN. VERIFIED: the DOI resolves (HTTP 302) to `http://sead-published.ncsa.illinois.edu/seadrepository/api/researchobjects/urn:uuid:5cf95e70e4b0f1efe00d342c`.
- That host: connection timed out (25 s). Live dataset page `https://sead2.ncsa.illinois.edu/datasets/5cf11c3ce4b0d85d81ef840d` (found by web search): connection timed out (40 s, twice). Both hosts unresponsive today.
- Wayback snapshot of the published landing page (2024-08-29, 16 kB) and of the sead2 page (2026-04-13, 101 kB) downloaded to scratch: they hold the description but NOT the file listing (loaded by JavaScript). The Wayback CDX API returned "Temporarily Offline", so the archived API listing could not be queried. File sizes: NOT KNOWN from any listing.
- What the deposit holds (from the archived description): per experiment, an Excel log sheet (Qs,in, Qw, inlet and outlet bed elevation, slope, Qs,out, scan start/stop times); merged laser scans at 1 mm, 1700 x 3400 px; ortho-rectified overhead photos every 20 s (jpg) with image-name/runtime text files; time-lapse movies. The published version is a single BagIt zip ("Download All Files" on sead2).
- SIZE ESTIMATE (mine, not from a listing): one scan of 1700 x 3400 float32 = 23 MB uncompressed; a 720-min run scanned every 30 min has ~25 scans, ~0.6 GB; photos every 20 s over 720 min are ~2160 jpgs per run (the local, unrectified 2020/08 frames are ~45 kB each, so >= ~0.1 GB per run). The increased-supply run alone is therefore likely over the 100 MB cap even if the host were up. NOTHING downloaded from the deposit.
- Paper supplement: https://doi.org/10.5194/esurf-7-609-2019-supplement -> esurf-7-609-2019-supplement.pdf, 215045 bytes (Content-Length, VERIFIED). DOWNLOADED and saved here as `esurf-7-609-2019-supplement.pdf`. It holds, for every run, the manual measurements every 10 min: inlet and outlet bed height [cm], slope, Qs,out [mL/s]. Total downloaded: 215 kB + 117 kB of archived HTML.
- Not the same study: GFZ data publication 10.5880.FIDGEO.2022.021 (Tofelde et al. 2022) turned up in the search; not checked further.

## Experimental setup (paper, pp. 611-614, Table 1; supplement)

- Box 4 m x 2.5 m x 0.4 m, quartz SAND, mean grain size 144 um (not gravel). Channel self-formed in a hand-shaped initial channel; single braided channel; outlet a 20 cm gap onto the basin floor (fixed base level except BLF).
- Reference: Qw = 95 mL/s, Qs,in = 1.3 mL/s for 0-240 min spin-up (supplement: 94.6 and 1.29 mL/s; run log: Qs "incl. pores"). Slope after spin-up "approximately 7 %".
- Runs (Table 1): Ctrl_1, Ctrl_2; IQw (Qw x2 at 240); DQw_IQw (Qw /2 at 240, back at 480); DQs,in (Qs,in to 0.22 at 240); IQs,in_DQs,in (Qs,in to 2.6 at 240, back to 1.3 at 480; Qw constant); BLF (base level 10 cm down over 20 min from 240).
- Measurements: laser DEMs every 30 min (1 mm), overhead photos every 20 s (wetted width from blue dye), manual inlet/outlet bed height and Qs,out every 10 min.
- Width definition used by the paper (p. 612-613, Fig. 6 caption): WETTED width, mean wet-pixel count over 1200 cross sections inside the upstream box of Fig. 2b,d. No active-width or bank-height time series is given.
- The run that matters here, IQs,in_DQs,in, is the ONLY enhanced-supply run, and it was not repeated (p. 625).

## Enhanced-supply transient (IQs,in_DQs,in, 240-480 min)

Script `transient.py`, output `transient_table.txt`, figure `transient.png`/`.pdf`. Slope and inlet/outlet heights are MEASURED (supplement table transcribed to `supplement_IQs_DQs.csv`; my recomputed slope matches the authors' to <= 0.0005 on all 74 rows). Width is READ FROM FIG. 6e by `digitize_fig6e_width.py` (calibrated on the tick marks; output `fig6e_width_digitized.csv`, `fig6e_width_10min.csv`).

Check of the digitizing against something it was not fitted to: the paper's text (p. 619) says width rose "from about 30 to about 55 cm"; the digitized 10-min bins are 30.6 and 29.6 cm at 235 and 245 min and 52.5-55.9 cm at 455-475 min.

Numbers (pasted from `transient_table.txt`; BEFORE = 180-240 min, LATE = 420-480 min):

| quantity | BEFORE | LATE | LATE/BEFORE |
|---|---|---|---|
| slope [m/m] (measured) | 0.070 | 0.077 | 1.103 |
| inlet bed height [cm] (measured) | 30.27 | 33.02 | 1.091 |
| outlet bed height [cm] (measured) | 2.30 | 2.18 | 0.949 |
| Qs,out [mL/s] (measured; scatter large) | 6.43 | 3.75 | 0.583 |
| wetted width [cm] (read from Fig. 6e) | 26.8 | 48.1 | 1.796 |

- Single samples: S = 0.0700 at 240 min, 0.0775 at 480 min (ratio 1.107); inlet bed 30.0 -> 33.0 cm (+3.0 cm), outlet 2.0 -> 2.0 cm. Paper (p. 619): slope 0.070 -> about 0.078 (11 %), width about 30 -> about 55 cm (~83 %).
- Width peak 58.8 cm at 415 min (10-min bin, read from figure).
- Half-response times after 240 min (first 10-min sample past half the change): slope 40 min, inlet bed 40 min, wetted width 35 min (bin midpoints). Within the 10-min sampling, width, slope and aggradation at the inlet rise TOGETHER; none clearly leads.
- Width is not monotonic: abrupt drops > 10 cm between consecutive 10-min bins at 185 min (-17.2 cm, during spin-up, before any change), 425 min (-17.7 cm, during increased supply), and 485 min (-27.1 cm, the restoration of supply). Between drops, width grows over 50-100 min. So the BEFORE value sits in a trough of this cycle (the spin-up had reached ~43 cm at 150-180 min); the supply-driven widening is superposed on an autogenic widen-and-collapse cycle of 15-20 cm amplitude. The paper gives the control width range as "ca. 20 and 35 cm" (p. 614); the increased-supply peaks (55-59 cm) lie outside it.
- Along the flume (Fig. 5f, READ BY EYE, approximate): aggradation is confined to the upstream ~1 m, up to ~3 cm near the inlet; profiles downstream of ~1.5 m overlap. The 480-min profile is convex near the head. The inlet-outlet "slope" therefore averages over an upstream wedge.
- Cross section (Fig. 4f, 480-min profile at the terrace midpoint, upstream part, READ BY EYE, about +-2 cm): the flat valley floor between the cut sand walls spans about 600 to 1155 mm across, i.e., about 55 cm, and the wall tops stand about 6-8 cm above the lowest point. Fig. 4 shows no cross section during 240-480 min for this run.
- Depth, active (vs wetted) width, number of threads: NOT AVAILABLE. No depth or thread count is reported; DEMs of this run are not on this machine and the deposit is offline.
- Qs,out: the paper (p. 619, 622) says no measurable change in Qs,out after doubling Qs,in; the extra supply went into storage upstream. The measured Qs,out exceeds Qs,in even at reference conditions (e.g., 3.7-10.2 mL/s at 220-240 min against 1.29 mL/s), so the absolute Qs,out values should not be used for a mass balance.

### Order of responses (measurement)

At 10-min resolution: inlet aggradation, slope increase and widening begin within the first 10-20 min and reach half their change at 35-40 min. Width then keeps climbing to its peak at ~415 min while slope still creeps up (0.074-0.075 at 340-360 min to 0.078 at 410-430 min) and the inlet rises another ~1 cm; width collapses autogenically twice. After the supply is restored at 480 min, width drops at once (27 cm in one 10-min bin), while slope and inlet bed fall over ~50 min (S 0.0775 at 480, 0.070 at 530).

### Interpretation (HYPOTHESIS, marked)

- The rise in width is fast compared with the rise in slope: width reached 1.8x while slope reached 1.10x. GRLP's width-slope link, b ~ Q S^(7/6), would give only 1.103^(7/6) = 1.121 for the observed slope change. The experiment widened far more than GRLP's threshold width would for that slope.
- GRLP equilibrium ratios for Qs x2, Qw constant (as stated by AW: Qs ~ Q S; b ~ Q S^(7/6)): S2/S1 = 2, b2/b1 = 2^(7/6) = 2.245. Observed after 240 min of doubled supply: S x1.10 (measured), b x1.80 (read from figure). The run was not at a new equilibrium (paper p. 622: "We did not run the experiments long enough to analyze the adjusted steady-state phase"), so these are transient ratios, not equilibrium ones. Width has reached most of GRLP's equilibrium ratio, slope only a tenth of its change.
- At ~470 min the wetted width (~55 cm) about equals the width of the flat valley floor between the sand walls at 480 min (~55 cm, Fig. 4f). That suggests the flow spread wall to wall: the width was capped by the walls that the channel had cut during spin-up, and the collapses may be flow concentrating into one thread on that floor. Not tested: needs the overhead photos or DEMs.
- Caveats for transfer to a gravel threshold channel: 144 um sand, likely much suspended load (AW's 2019 GRLP comparison script notes suspension ~100x bedload in these runs), steep (S ~ 0.07), shallow, single run, no repeat.

## What could not be done

- No DEM of any of the 7 runs in the paper is on this machine (the two local DEMs are from tributary runs). The SEAD deposit (doi:10.26009/s0ZYPUYN) did not respond; its file listing and sizes are unknown; my estimate is ~0.6 GB of scans per run. Therefore no `geometry.py`: no DEM-based depth, bank height, active width, threads, or along-flume width.
- If the deposit comes back: the smallest useful files are the per-run Excel log sheets (scan times) and the IQs,in_DQs,in scans at 240, 270, 300, 360, 420, 480 min (six scans, ~140 MB uncompressed by my estimate). Ask before downloading.

STATUS: COMPLETE (2026-12-06)
