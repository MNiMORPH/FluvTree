# One laser scan of the Tofelde et al. (2019) flume: channel shape and stage

STATUS: COMPLETE (2026-12-06; see end)

Started 2026-12-06. Task: download ONE scan (<= 200 MB) of a reference (steady) state and measure thread relief, width, count, long profile and the stage that conveys 95 mL/s.

## Attempts to reach the deposit (doi:10.26009/s0ZYPUYN)

All on 2026-12-06, curl with --max-time 20-40 s:

- `https://doi.org/10.26009/s0ZYPUYN`: 302 to `http://sead-published.ncsa.illinois.edu/seadrepository/api/researchobjects/urn:uuid:5cf95e70e4b0f1efe00d342c`, which timed out (30 s).
- `https://sead2.ncsa.illinois.edu/datasets/5cf11c3ce4b0d85d81ef840d` and `.../api/datasets/5cf11c3ce4b0d85d81ef840d/files`: timed out (30 s). `http://sead2.ncsa.illinois.edu/`: timed out (20 s); ping: 100 % loss.
- Wayback `available` API for `.../api/datasets/<id>/files`, `.../listFiles`, `.../datasets/<id>/files`, `.../researchobjects/.../metadata`: no snapshots. Wayback CDX: empty / "Temporarily Offline".
- DataONE Solr (`cn.dataone.org`) for the DOI and for "fill-terrace": 0 records.
- Illinois Data Bank search: 403.
- Web search: only the sead2 landing page (unreachable) indexes the dataset; no mirror found. The paper's Data availability names only the SEAD DOI (NOTES.md).

RESULT: the deposit cannot be reached; no file listing; no file sizes; NOTHING downloaded. Total downloaded: 0 bytes of data (only small HTTP headers and JSON query responses).

Equilibrium requirement (Andy, relayed): the scan analyzed must be of an equilibrium state. Since nothing could be downloaded, the fallback below uses a scan already on this machine; whether it is an equilibrium state is assessed from the run log below.

## Fallback: local DEMs (different runs, NOT in the paper's Table 1)

How scans were taken (verified):
- Paper p. 612: "Every 30 min, we stopped the experiments to measure topography using a laser scanner"; DEMs 1 mm horizontal and vertical resolution. Protocol (`SAFL_InitialSettings_Sara&Steffi.docx`): "stop the camera and the experiment every time you perform a scan". So every scan is of a DRAINED bed with the water OFF: no water surface, no flow depth in any DEM.
- Coordinate system of the processed DEMs (gdalinfo): local box frame in meters, x 0.30-3.70 m (long axis, inlet at x = 0.30, outlet at x = 3.70), y 0.41-2.11 m, 1 mm pixels, 3400 x 1700, elevation in m above the box floor.

Candidates on this machine (the only DEMs; neither is a Table 1 run):
1. `~/Dropbox/151210_T_and_MC_IW_DW_01__DEM__0008.tif` (46,254,624 bytes). Run of 10 Dec 2015 with main channel AND tributary. NOT in `summary_runs.docx` (the log ends at T_IWMC_01), so its discharges are NOT recorded on this machine. The protocol's initial settings are main channel Qw = 1.5 gpm = 95 mL/s, Qs = 1.29 mL/s; tributary 1 gpm = 63 mL/s, 2.19 mL/s; but two other tributary runs (T_ref_02, T_IWMC_01) spun up with the main channel at 63 mL/s. Scan time: scan n at 30 (n - 1) min (INFERENCE: T_IWMC_01 ran 480 min and `MissingDEMs` lists its scans up to 17 = 480/30 + 1), so scan 8 at about 210 min, late in a spin-up that the protocol sets at >= 4 h (T runs: 180-300 min).
2. `~/Dropbox/151121_T_IWMC_01__DEM__0015.tif` (46,254,624 bytes). Run log: main channel 63 mL/s for 0-180 min, then "2 gpm" (126 mL/s; the log's "= 63 ml/s" is a typo for 2 gpm) for 180-480 min; tributary 41.6 mL/s, 2.19 mL/s throughout. Scan 15 at about 420 min, 240 min after a Qw step.

EQUILIBRIUM EVIDENCE: NONE for either. No slope or Qs,out time series for any tributary run exists on this machine (the supplement covers only the 7 Table 1 runs; the filesystem search in NOTES.md found no log sheets). Neither scan can be shown to be at equilibrium, so neither meets Andy's requirement. CHOICE (proposal): analyze candidate 1, the late-spin-up scan, because a spin-up near its end is what the paper and EQUILIBRIUM.md treat as the quasi-steady reference state (in the 7 Table 1 runs, the 180-240 min spin-up windows pass the 0.002 slope criterion), and because the tributary enters at x ~ 1.55-1.9 m so the main channel upstream of it carries only the main-channel water. This analysis builds and tests the method; its numbers are NOT a measurement of the equilibrium reference state, and the discharge in that reach is 95 mL/s only if the run used the protocol's settings (63 mL/s is also computed).

## Method (scripts and outputs in this folder)

| script | output | role |
|---|---|---|
| `scan_geometry.py` | `scan_geometry.out`, `scan_sections.csv`, `scan_stage.csv` | sections, threads, long profile, sinuosity, local slopes, stage; every definition printed above its numbers |
| `fig_scan.py` | `fig_scan.png`, `fig_scan.pdf` | map of the reach (elevation above the fitted thalweg line, 0-25 mm gray scale, white = higher) with the 2-cm sections (ticks), thalweg points (white dots) and the four drawn sections; four cross-sections with the computed stage at 95 mL/s (`figcheck` clean) |

DEM: `151210_T_and_MC_IW_DW_01__DEM__0008.tif` (about 210 min, see above). Reach x = 0.45-1.50 m, from below the inlet to above the tributary junction; 53 sections every 2 cm, each across the box (along y), 1 mm spacing, 5 mm running median. PROPOSED definitions (printed in the output): thread = local minimum inside the valley floor with prominence >= 2 mm (2 x the DEM's 1 mm vertical resolution); wall foot = first point outward from the thalweg from which the bed rises >= 10 mm in the next 2 cm; wall height = rise over the 5 cm outward of the foot (a lower bound where the wall is taller); valley width = between the wall feet; thread relief = prominence, i.e. depth below the LOWER of its two adjacent bar tops (the level at which water would spill out of it).

Scan-stitch check: 6 column-to-column jumps > 1 mm in the reach median, all 1.1-1.4 mm, at x = 1.31-1.33 and 1.51 m. At the 1 mm resolution these are at the noise level; no correction applied.

## Results (measurement; pasted from `scan_geometry.out`)

Long profile (least squares on x):
- mean thalweg slope S_t = 0.0769; mean valley-floor slope S_f = 0.0789.
- sinuosity of the thalweg (1 cm steps, 7 of 104 steps are jumps > 2 cm to another thread, given zero lateral length): path 1.137 m over 1.040 m, sinuosity 1.093; slope along the thread = 0.0704.
- local thalweg slope (5 cm fit along x), percentiles 5/25/50/75/95: -0.0097, 0.0545, 0.0811, 0.0951, 0.1900; 10 % of the reach below 0.01, 7 % adverse (<= 0, the closed scour holes).
- pools? Spearman rank correlation of main-thread relief with local slope at the section: rho = +0.23, p = 0.14, n = 42. No sign that the deep places have low local slope.

Cross-sections (53 sections; medians, IQR):

| quantity | median | IQR | range |
|---|---|---|---|
| valley width between wall feet [cm] | 47.70 | 41.00-51.50 | 32.00-63.80 |
| wall height, 5 cm outward of foot [mm] | 34.13 | 26.62-41.74 | 10.63-49.51 |
| thalweg below that wall top [mm] | 44.40 | 29.68-53.39 | 20.22-70.23 |
| valley-floor median minus thalweg [mm] | 4.64 | 2.14-8.82 | 1.47-18.28 |
| valley-floor 90th percentile minus thalweg [mm] | 10.52 | 5.41-13.99 | 3.34-86.52 |
| threads per section (>= 2 mm) | 1 | 1-1 | 0-3 |
| main-thread relief below the lower bar top [mm] (n 44) | 4.36 | 3.04-7.42 | 2.02-17.03 |
| main-thread width at half relief [cm] (n 44) | 8.13 | 3.78-9.92 | 0.77-35.69 |
| main-thread width at the lower bar top [cm] (n 44) | 26.91 | 17.08-34.73 | 3.69-45.53 |

- 9 of 53 sections have no thread of >= 2 mm relief (a flat floor).
- Main thread relief >= 5 mm in 19 sections, >= 10 mm in 8. Sections >= 3 cm wide at half relief: 37; and >= 5 mm relief: 17; and >= 10 mm relief: 7.
- The 8 sections with >= 10 mm relief are at x = 0.47-0.51 m (inlet scour) and x = 1.31-1.47 m, where two closed, downstream-elongate scour holes (about 5 cm long, 3 cm wide, 10-12 mm deep; centers x 1.34, y 1.22 and x 1.47, y 1.33) sit where threads converge (fig_scan map). Elsewhere the floor is a broad surface with 2-9 mm relief.
- The thread hugs the north wall foot for x = 0.71-0.93 m.

Stage that conveys Q in the measured section (computed; water was off). Water fills the connected part of the section around the thalweg; per-column laws; medians over sections (`scan_geometry.out`):

| Q [mL/s] | S | law | n | hmax [mm] | hbar [mm] | W [cm] | U [m/s] | Fr | Re | tau* | spills |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 95 | local / 1.093 (median 0.0776) | MS k_s 6.8 D | 44 | 3.57 | 1.67 | 15.7 | 0.353 | 2.67 | 606 | 0.467 | 5/44 |
| 95 | local | MS k_s 2.5 D | 44 | 3.38 | 1.60 | 14.9 | 0.400 | 3.13 | 641 | 0.437 | 5/44 |
| 95 | local | laminar | 44 | 2.55 | 1.16 | 8.2 | 0.716 | 6.08 | 1163 | 0.339 | 4/44 |
| 95 | mean 0.0704 | MS k_s 6.8 D | 53 | 3.96 | 1.80 | 13.2 | 0.398 | 2.85 | 720 | 0.532 | 8/53 |
| 95 | mean 0.0704 | MS k_s 2.5 D | 53 | 3.70 | 1.68 | 11.7 | 0.451 | 3.29 | 812 | 0.497 | 8/53 |
| 95 | mean 0.0704 | laminar | 53 | 2.70 | 1.52 | 7.0 | 0.906 | 7.54 | 1357 | 0.449 | 4/53 |
| 63 | mean 0.0704 | MS k_s 6.8 D | 53 | 3.34 | 1.65 | 10.6 | 0.347 | 2.77 | 594 | 0.487 | 8/53 |
| 63 | mean 0.0704 | laminar | 53 | 2.47 | 1.39 | 6.6 | 0.757 | 6.43 | 955 | 0.411 | 3/53 |

(hmax = stage minus thalweg; hbar = A/W; Re = Q/(W nu); tau* = hbar S/(R D); "spills" = stage above the main thread's lower bar top.) Sections with local S <= 0.005 (PROPOSED cut) are skipped in the "local" rows. In the deepest sections (relief 10-17 mm, x 1.31-1.47, 95 mL/s, S 0.0704) MS 6.8 D gives hmax 5.7-7.4 mm, W 3.6-7.0 cm, U 0.53-0.65 m/s, tau* 0.76-1.23; the laminar law gives hmax 3.0-3.7 mm, W 1.9-2.7 cm.

Check of the arithmetic in the brief: a rectangular thread 1 cm deep carrying 95 mL/s needs, under MS 6.8 D, S = 0.0072 at 3 cm wide and 0.0026 at 5 cm wide; the measured thread slope is 0.0704 (10-27 x more).

## Answer to the question (for this scan only; it is not an equilibrium scan of a Table 1 run)

- As RELIEF: partly. The deepest thread is 2-9 mm below its lower adjacent bar top in most sections (median 4.4 mm) and 3-10 cm wide at half that relief (median 8.1 cm). Relief reaches 1-1.7 cm only in scour holes and at the inlet (8 of 53 sections; 7 of them also >= 3 cm wide at half relief). Below the valley floor's 90th percentile the thalweg lies 10.5 mm (median), so "1 cm below the surrounding bars, more than 3 cm wide" fits the floor as a whole, not a thread cut into it.
- As WATER DEPTH: not measurable (dry scan). Computed: the measured sections convey 95 mL/s at a maximum depth of 2.5-4.0 mm (medians over laws and slopes), mean depth 1.2-1.8 mm, over 7-16 cm. A 1 cm water depth occurs in no section under any of the three laws (largest hmax: 7.4 mm, MS, in a scour hole).
- INTERPRETATION (hypothesis, marked): the thread Andy remembers as ~1 cm deep and > 3 cm wide is most consistent with relief (bars and scour holes) rather than flow depth; the computed flow is 2.5-4 mm deep at its deepest, supercritical (Fr 2.7-7.5) and laminar-to-transitional (Re 600-1360), with tau* 0.34-0.53, close to the earlier estimates of EQUILIBRIUM.md section 4 (1.0-1.4 mm mean depth, tau* 0.3-0.4).

## What could not be done

- The SEAD deposit could not be reached (all hosts time out; no mirror; no archived file listing), so NO scan was downloaded and no equilibrium scan of a Table 1 run was analyzed. No `scan/` subfolder or `.gitignore` was created because there is no downloaded file to ignore.
- Neither local DEM can be shown to be at equilibrium; the run analyzed has no log on this machine, its discharges are those of the protocol only by assumption, and its scan time (~210 min) is inferred from scan numbering.
- No water depth: scans were taken with the flow stopped. The bed relief also includes what draining and stopping left behind (e.g. closed scour holes).
- Relief and depths of 1-4 mm sit within 1-4 x the DEM's 1 mm vertical resolution.
- When the deposit is reachable: run `scan_geometry.py <path to DEM>` on a late-spin-up or Ctrl scan (e.g. Ctrl_1 or Ctrl_2 at 630-690 min, the steadiest phases in EQUILIBRIUM.md section 2), after checking the file size against the 200 MB cap. The x-window and y-window constants at the top of the script must be checked for that run (no tributary).

STATUS: COMPLETE (2026-12-06)
