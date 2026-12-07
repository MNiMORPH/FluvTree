# Thread life cycle in flume DEMs (Trento, Savi NC2)

STATUS: COMPLETE (2026-12-07)

Task (AW via main session): measure thread width, depth, width/depth, thalweg elevation and slope
against time since carving, and fill at abandonment. Downloads authorized: Trento
(10.5281/zenodo.8014454), then Savi NC2 (10.5281/zenodo.7080126) if under 1 GB.

## Downloads
- 2026-12-07 03:26 UTC, Trento, Zenodo record 8014454 (CC BY 4.0), via
  https://zenodo.org/api/records/8014454/files/<name>/content, curl -C -, md5 checked against the record:
  README.md 1006 B; DEMs.zip 2,468,978 B; SED_FLUX.zip 92,936 B; TOC.ods 16,695 B. Saved in data/trento/,
  unzipped to data/trento/DEMs/DEMs/Q=*/survey_0..9.txt and data/trento/SED_FLUX/SED_FLUX/Q=*/q*.ods.
  Companion 10.5281/zenodo.17018603 NOT downloaded (not authorized).

## Trento: what the DEMs are (read from README.md, TOC.ods, file headers)
- README: 4 runs, 10 DEMs each "at equal timesteps", detrended (initial slope subtracted); ASCII grid.
- TOC.ods: width 0.6 m, slope 0.01, d50 1 mm; intervals 47/25/19/15 min for Q = 0.7/1.0/1.5/2.0 L/s;
  survey resolution 0.05 m streamwise by 0.005 m crosswise. No vertical precision, no coordinate system,
  no feed rate, no photographs, no statement whether the bed was wet or dry when surveyed.
- Files: GRASS-ASCII-style headers. survey_0..8 give north -537.5, south -1247.5 or -1267.5, east 2697 or 2691,
  west -93 (extents that imply 10 mm x 4.93 mm cells); survey_9 (Q 0.7, 1.0, 2.0) gives north 720-740, east
  13950 or 13900, i.e. 50 mm x 5 mm. TOC and survey_9 agree, so I take 50 mm streamwise x 5 mm across
  (surveyed length 13.9 m). The header disagreement is in the data as published.
- Grids 144 x 279 (Q 1.0, 2.0) or 148 x 278 (Q 0.7, 1.5), identical within a run; values mm, 0.1 mm steps;
  6 to 13 % null cells (flume margins). Sediment flux files: Qs (g/s) averaged over each preceding interval
  (e.g. q10: t 550 to 1225 min, Qs 0.36 to 1.55 g/s).
- Times: only the interval; DEM 0 is not time zero of the run (q10 flux series starts at 550 min).

## Trento: can threads be identified and followed? (trento_check.py -> trento_check.out)
See trento_check.out for all numbers. Noise proxy (std of z minus 3-cell median across) 0.77 to 0.96 mm;
thread relief median 5 to 10 mm, so threads are resolved vertically. Consecutive DEMs correlate r 0.82 to
0.91. A thread at a section is found again in the next DEM within half its width 44 to 68 % of the time,
against a chance rate of 15 to 28 % (next DEM, section 2 m away). Verdict: threads can be identified and,
section by section, followed between DEMs above chance; but with 10 snapshots, 15 to 47 min apart and
about half the threads changing per interval, lifetimes are resolved only in units of the interval,
and there are no photos to say which threads were wet.

## Trento: section-by-section tracking (lifecycle.py, analyze_tracks.py, trento_tracks.py -> trento_tracks.out)
Definitions and thresholds are printed at the head of trento_tracks.out. Proposals: running median 3 cells
(15 mm) across; prominence >= 3 mm (about 3 x the noise proxy); time match within 0.5 x width; along-stream
chain within 1 width per 5 cm step; chain filter >= 6 sections (30 cm, about 5 widths) to drop pits.
The unit is a THREAD AT A SECTION (one cross-section through a thread), followed in time at that section.
Results with the 30 cm chain filter (complete tracks = born and gone inside the series):
- Most section-threads are seen in ONE DEM only: 924/1366 (0.7 L/s, 47 min), 887/1257 (1.0, 25 min),
  926/1376 (1.5, 19 min), 976/1267 (2.0, 15 min). Turnover is faster than the sampling; lifetimes are
  resolved only as "one interval or less" for most.
- Births: incision at birth / relief at birth median 0.41 to 0.60; 44 to 57 % "cut" (>= 0.5); previous bed
  above the section median 27 to 32 %; position held a thread earlier (reoccupied) 35 to 40 %.
- Geometry vs normalized age (135 to 198 complete tracks with >= 3 DEMs per run): width at death narrower
  than at birth in every run (e.g. 64 -> 53 mm at 0.7 L/s, 87 -> 53 mm at 2.0 L/s); relief at death within
  -1.7 to +1.6 mm of relief at birth (8.7 to 9.7 mm); w/d falls slightly. No sign of "born deep and narrow, then wide and shallow".
- Local slope minus reach slope at birth: +0.0025, -0.0023, -0.0074, -0.0054 (median, by run): no
  consistent steepening of new threads.
- Death: fill at the last thalweg position / max relief: median 0.35, 0.42, 0.50, 0.49; fraction filled by
  >= 1 relief 0.11 to 0.18. Nearest thread born in the next DEM at that section: median 1.4 to 1.9 widths.
Limits: no photos (wet threads unknown); 10 DEMs per run at 15 to 47 min; 5 cm along x; most life cycles
are shorter than one interval, so "birth" and "death" span up to an interval each; section tracks are
not whole threads; a thread that shifts by more than half its width in one interval reads as death+birth.

## Savi NC2 download
- Size checked first: Zenodo API lists one file, savi2020.zip, 766,918,266 B (< 1 GB, so downloaded).
- 2026-12-07 03:28 to 03:51 UTC, https://zenodo.org/api/records/7080126/files/savi2020.zip/content, curl -C -,
  md5 fb20d7e1209bc55e36a49baadb493f92 = record checksum. Saved in data/savi/; unzipped there:
  T_NC2_scans.nc 393,070,886 B; T_NC2_images.nc 2,399,796,341 B. No readme in the zip; the record
  description is the only metadata (read in full via the API).

## Savi NC2: what the files are (netCDF headers and the record text)
- Scans: eta(time 17, x 3400, y 1700), float32; x, y labeled mm at 1 mm spacing; eta labeled "millimeter"
  but holds 0.23 to 0.47, so it is in METERS (a labeling error in the repackage). Times 0, 30, ..., 480 min
  (every 30 min; the record says a redundant scan was removed). Scan 0 is the bed before the run (no
  threads). Precision: "1 mm in the horizontal and vertical" (record, from the paper). The surfaces are
  smooth: std of z minus a 3 mm running median across the floor is 0.04 to 0.06 mm, so the grid is
  interpolated; the 1 mm is the stated precision, not the noise of the grid. Dry: scans were taken with
  the flow stopped (Tofelde et al. 2019 Methods for this flume).
- Metadata group: MC_Qw 63, MC_Qs 1.3, T_Qw 41.5, T_Qs 2.2 (no units in the file; the paper's units are
  presumably mL/s and g/s, UNVERIFIED).
- Frames: red/green/blue(time 489, x 852, y 480) floats 0-1; time 0..488 labeled minute (every 3rd of 1466
  video frames at 21 fps over 480 min, i.e. about 59 s apart); x, y labeled at 3.77 mm/pixel by the
  repackager's assumption that frame and scan extents coincide (the record says they do not). JPEG-like 8 px
  blocks visible. Not georeferenced; no markers used; registered here by fitting a scale and shift in x
  and y (savi_register.py).
- Pattern: inlet at x = 0, outlet at x = 3400; tributary enters from y = 1700 at x about 1400 and builds a
  fan; the main valley has 2 to 5 threads in a sheet of shallow flow (frames 240, 480). Water is dyed blue.
- Upstream of the fan the floor aggrades: mean floor 376 mm (scan 1) to 411 mm (scan 16); downstream it
  stays at 235 to 243 mm (savi_scan_tracks.out).

## Savi NC2: scans alone (savi_scan_tracks.py -> savi_scan_tracks.out)
Same section tracking as Trento (lifecycle.py, analyze_tracks.py). Proposals: sections every 10 mm in two
reaches that avoid the tributary fan (upstream x 200-1100 mm, downstream x 2000-3200 mm); floor = run
below the section minimum + 20 mm, trimmed 10 mm; running median 5 mm; prominence >= 2 mm (2 x the stated
1 mm, as scan_geometry.py, unchanged); match 0.5 width; chain >= 10 sections (10 cm). Scans 1-16 only.
Changed from scan_geometry.py: the floor is found by a height band above the section minimum instead of
the wall-foot walk (the walls here are 20 to 200 mm tall and the floor is flat, so the band is simpler);
threads are followed in time and along the stream (new).
Results (chain >= 10): complete tracks seen in one scan only: 668/890 upstream, 880/1403 downstream.
Births: incision / relief at birth median 0.25 upstream (aggrading), 0.80 downstream; previous bed above
the section median 0.44 / 0.62; reoccupied 0.50 / 0.48.
Death fill / max relief: median 1.00 (IQR 0.52-1.48, n 981) upstream; 0.45 (0.05-0.93, n 1502) downstream.
Nearest thread born in the next scan at the same section: 1.58 (IQR 0.81-4.19, n 789) and 1.02 (0.65-2.05,
n 1172) mean widths.
Geometry vs normalized age (complete, >= 3 scans; 75 upstream, 308 downstream tracks): width at half
relief 110-200 mm (bin medians) through most of the life, 56-72 mm at the last sighting; relief 4-10 mm, lowest at
the last sighting; no deep-narrow to wide-shallow trend. S - S_reach at birth +0.0059 / +0.0018 (reach
slope 0.059-0.080 upstream, 0.096-0.110 downstream). Figure: fig_width_relief_age.png/.pdf.

## Savi NC2: frames
- Registration (savi_register.py -> .out, savi_register.txt): scale + shift in x and y fitted by IoU of the
  frame wet mask with the scan floor mask, scans 4, 8, 12, 16: a_x 1.115-1.170, a_y 1.235-1.320, IoU
  0.55-0.66 (0.41-0.51 as labeled). Adopted medians a_x 1.163, b_x -25, a_y 1.278, b_y -225 (frame pixels
  are not square: 4.4 x 4.8 mm). Overlay checked by eye (floor edges follow the water edges). Residual
  between scans: a_y and b_y trade off; the four fits differ by about 35 mm at mid-valley.
- Wet classes (savi_common.py, PROPOSED): (R-B)/mean(RGB), median 3 px; 'wet' if 0.12 below the frame's
  75th percentile, 'deep' if 0.25 below. Checked by eye on frames 58, 238, 418 (fig_wet_examples.png):
  'wet' catches the water but also damp sand on the fan and some wall shadow; 'deep' covers most of the
  flowing sheet early (frames 58, 238) and mainly the threads late (418), i.e. it drifts with lighting or
  dye. Neither class is a clean thread mask.
- Frame-only tracking (savi_frames.py -> savi_frames.out): minima of the index flicker (median life 1-2
  min) and sit within 30 mm of a scan thread only 0.21/0.17 of the time against a chance 0.15/0.10.
  Frame minima are not threads at this resolution; NOT used for results.
- Frame activity of scan threads (savi_activity.py -> savi_activity.out): each scan thread looked up in the
  frames at its own thalweg (+-20 mm). At the 'deep' level: births (n 1041 up, 1692 down) were active in a
  run before the scan in 0.58 / 0.55, onset of flow median 9 / 5 min before the first scan showing the
  thread; 0.37 / 0.44 not active at birth. Deaths (n 982 / 1545): abandoned (water left) 0.23 / 0.21,
  filled while still active 0.45 / 0.35, not active at the last scan 0.32 / 0.44. Lifetime from timed birth
  to timed abandonment: median 35 min (IQR 31-41, n 216) up, 32 min (26-39, n 261) down. Fill at
  abandonment / max relief: 0.84 (0.31-1.43, n 229) up, 0.67 (0.28-1.17, n 312) down.
  Geometry against age in minutes ('wet' births, 953 up / 1465 down tracks): downstream width 86 mm at
  0-10 min rising to 141 mm at 120-500 min, relief 6.8 to 9.2 mm, w/d 12.8 to 16.5; upstream relief 3.5
  to 7.9 mm, width 61 to 118 mm. S - S_reach: medians -0.005 to +0.008 with IQRs of +-0.01 to 0.03: no
  measurable steepening of new threads. Older age bins hold only threads that lived that long.
- Map: fig_map_threads.png/.pdf (scans at 210, 240, 270 min, downstream reach; black = thread seen in the
  previous scan, white = new). Many "new" threads lie beside an old one: a thread that moves more than half
  its width in 30 min reads as a death and a birth, so section lifetimes are LOWER bounds.

## Not done
- No whole-thread (2-D) identity: tracking is per section; births by cutoff vs bar-head split were not
  separated (only "beside an older live thread", "reoccupied", "cut").
- The fan reach (x 1100-2000) not analyzed; Savi frames not used for slopes; Trento companion record
  not downloaded (not authorized).
