# Flow regime of threads in a turbulent gravel braided flume (Johannot & Recking 2026)

STATUS: COMPLETE (2026-12-07)

Task (AW via main session): in the Grenoble gravel braided flume (doi:10.57745/QM4ZOO), compute the
transport stage (Shields / critical) and Froude number of the threads, and see whether its threads
behave like the Tofelde/Savi sand flume (migrating scour holes, Shields about 5-6 x critical,
supercritical) or like field gravel braided rivers (near threshold, subcritical, fill and avulse).
Download limit about 0.6 GB; raw data in data/ -> /media/awickert/wakpa/FluvTree-data/analysis-flume-regime/.

## Downloads
- 2026-12-07 07:58 UTC: dataset JSON via Dataverse API
  https://entrepot.recherche.data.gouv.fr/api/datasets/:persistentId/?persistentId=doi:10.57745/QM4ZOO
  (206,866 B; version 1, release 2026-11-18T11:52:03Z) -> data/meta/dataset.json.
- Files via https://entrepot.recherche.data.gouv.fr/api/access/datafile/<id> into data/raw/; md5 checked
  against the dataset JSON (all match unless stated):
  | id | name | size listed [B] | md5 |
  |---|---|---|---|
  | 724109 | README.txt | 3,033 | 3973545c0fe67319e1bc1a44159ed22a |
  | 724103 | Metadata_DEM.txt | 4,961 | f2b4c6d33e219ac6bced782e7e12b1f0 |
  | 724108 | Metadata_DataAvailability.txt | 3,268 | 412c5b6a0918d16ac19da9e9f4005904 |
  | 724107 | Metadata_GCPcoordinnates.txt | 1,583 | ec3a54006089183fe76d65b5ff2b6dd1 |
  | 724105 | Metadata_LSPIV.txt | 3,174 | 18e57bd26277f9d045616f8cde5c9064 |
  | 724104 | Metadata_Msout_TransportedGSD.txt | 7,821 | a629dfe10b3edab4111bbd974168be8d |
  | 724117 | Metadata.tab (original is an .xlsx, 42,749 B; the listed 5,109 B is the ingested tab) | 5,109 | 028598d6a37b2776fd1b64f93d075ad9 |
  | 723022 | UC1_C1_SF_02.txt (run log, 1 s) | 744,574 | da30460798a1a69647d754bd3ae98a24 |
  | 722723 | UC1_C1_SF_02_H1_DEM.tiff | 133,572,193 | d337eb2e96b2729563f11ea3221ec91a |
  | 722799 | UC1_C1_SF_02_H2_DEM.tiff | 134,057,233 | c3fd6d2ae0502559895c4bd2b47a4935 |
  | 722721 | UC1_C1_SF_02_H3_DEM.tiff | 132,980,181 | f1ac555713cba48b9ec06c1efdb6cdf4 |
  | 722769 | UC1_C1_SF_02_H4_DEM.tiff | 127,052,907 | e11378f50524a521db1e63a5dffb329e |
  | 723071 | UC1_C1_SF_02_TopView.mp4 | 36,611,404 | 29cd2cd1df10dcfde5878db8274bc5c8 |
  Planned total 565 MB, under the 0.6 GB limit (the run log, 0.74 MB, was added because it holds the forcing).
- ESSD preprint (open, CC BY): https://essd.copernicus.org/preprints/essd-2026-197/essd-2026-197.pdf,
  2,295,642 B -> data/paper/essd-2026-197.pdf (text: data/paper/essd.txt).

## Forcing and materials (forcing.py -> forcing.out; preprint essd-2026-197)
- Flume 10 m long, 1.5 m wide, structure slope 1.16 % (preprint line 155-156). Froude scale 38 from the
  Severaisse (field D84 108 mm, flume D84 2.8 mm; preprint l. 97-100). Bed-material D50 is NOT GIVEN in the
  preprint or metadata I read. Proxy (PROPOSED): D50 of the sediment caught at the outlet in this run, 1.34 mm
  (pooled; hourly 1.20-1.50 mm; D84 of the catch 2.45 mm, against the stated bed D84 2.8 mm). Transported
  sediment is usually finer than the bed surface, so this D50 likely biases Shields stress HIGH.
- Run UC1_C1_SF_02 is a small flood (SF): no sediment feed (Qs_in column 0 throughout; preprint l. 130).
  Hydrograph (measured, flowmeter): 5-min steps from 1.19 to 1.59 L/s and back to 1.21 L/s over 240.7 min
  of flow, in four 60-min segments with the flow stopped for the dry survey after each (H1..H4). At the end
  of each hour Q_meas = 1.374, 1.573, 1.415, 1.213 L/s (last 5-min step medians). Channel Q for SF =
  Q_in - 0.027 L/s (groundwater loss, preprint l. 198-204). Outlet catch per hour 1.16, 4.24, 3.47, 1.44 kg
  (Metadata_Msout_TransportedGSD.txt); total 10.3 kg in 4 h.
- The run follows the large flood UC1_C1_LF_01 (feed 43.3 g/s during injection, preprint Table 1), so this
  small flood works on the bed the large flood left.
- DEM vertical error (Metadata_DEM.txt, SDE z of GCP check points): H1 1.55, H2 1.41, H3 1.20, H4 0.99 mm.

## DEM frames (tiltcheck.py, dodcheck.py -> .out)
- The four DEMs have different extents (H4 starts at x = 0.24 m, the others at -0.50 m), so every analysis
  averages each DEM onto ONE common grid (x 0.5-7.0 m, y 0.03-1.46 m, 2.1 mm cells; regime.load).
- Flow runs toward +x (inlet fan at x < 0.35 m, outlet structure at x > 7.2 m; overview_H1.out). The DEM is
  smooth: std of z minus a 3-cell median across is 0.08 mm, so the stated SDE z (1.0-1.6 mm) is the error
  that matters, not pixel noise.
- RELATIVE TILT between DEMs: the mode of dz (most populated 0.25 mm bin, unchanged bar surface) in 0.5 m
  bands of x trends with x: H1->H2 -3.5 mm/m (+8.6 mm at x 0.75 m to -9.9 mm at 6.75 m, clipped at the
  +-10 mm bin range), H2->H3 +0.8 mm/m (not linear: -9.9 upstream, ~0 mid, -7.4 downstream), H3->H4
  +3.4 mm/m, H1->H4 -0.06 mm/m. A no-feed small flood cannot raise its upstream bars 9 mm in an hour, so
  these are frame (SfM/GCP) differences of up to about 10 mm over the reach, 6x the stated SDE z.
- Consequence: the reach slope of each DEM (section-median fit, x 0.5-7.0 m) is 0.0070 (H1), 0.0121 (H2),
  0.0107 (H3), 0.0070 (H4); thalweg (section minimum) 0.0057, 0.0109, 0.0086, 0.0055. The structure slope
  is 1.16 % (preprint). The GCP coordinates in Metadata_GCPcoordinnates.txt (z 0.19-0.27 m, flat along x)
  are NOT in the DEM's z frame (DEM z at those points -0.17 to +0.02 m), so I could not test the DEM frame
  against them. Whether the DEM z axis is vertical or tilted with the flume is unknown.

## Thread geometry (regime.py -> regime.out)
Proposals: sections every 2 cm; 5-cell (10.5 mm) running median across; prominence >= 3.1 mm (2 x the worst
SDE z, 1.55 mm); chain filter >= 5 sections (10 cm) along the stream (lifecycle.chain_filter, link within 1
width). Reused: picking and widths from scan_geometry.py / lifecycle.py, one-stage conveyance from
threads_test.py mode (a). Medians [quartiles] by DEM, H1 / H2 / H3 / H4:
- threads per section (mean): 3.79 / 3.34 / 3.74 / 3.41 (H1: 3.36 upstream x < 3.75 m, 4.25 downstream).
- relief below the lower adjacent bar top: 9.7 [5.5-16.0] / 7.1 [4.8-11.3] / 8.3 [5.2-14.3] / 7.7 mm
  (exact quartiles in regime.out).
- width at half relief: 9.1 [6.1-13.9] / 9.0 [5.4-13.5] / 9.1 [5.9-14.7] / about 8.7 cm; width at the lower
  bar top 29 / 24 / 26 / 23 cm. Half-relief width / relief about 10-12.
Interpretation (mine): the bed is braided in the sense of 3-4 threads per section, with one dominant thread
(H1 map: a single wandering channel upstream of x ~ 4 m, several threads below).

## Hydraulics of the main threads (regime.py -> regime.out; per-thread rows regime_main_<H>_S<S>.csv)
One stage across each section carries Q (end-of-hour Q_in minus 0.027 L/s = 1.347, 1.546, 1.388, 1.186 L/s);
threads divided at the highest point between thalwegs; "main" = a thread carrying >= 0.25 of Q (PROPOSED).
Laws: Manning-Strickler q = 8.1 (h/k_s)^(1/6) sqrt(g h S) h with k_s = 2.0, 2.5, 3.0 D84 (5.6-8.4 mm), and,
because h/D84 is only about 3, also Ferguson (2007) VPE (a1 6.5, a2 2.5). D50 1.34 mm (outlet-catch proxy).
Critical Shields: 0.0495 and the slope-corrected Lamb et al. (2008) 0.15 S^0.25 (0.043-0.050 here). Because
the slope is uncertain (above), three slope cases.
- FREE CHECK, bed load: Wong-Parker summed across each section (median over 310 sections) against the outlet
  catch of that hour. With each DEM's own slope, MS 2.5 D84: 0.085 vs 0.32 g/s (H1), 1.96 vs 1.18 (H2),
  1.20 vs 0.96 (H3), 0.017 vs 0.40 (H4); VPE 0.28, 3.33, 2.13, 0.12. With the structure slope 0.0116: MS 1.6,
  1.7, 1.6, 0.95; VPE 2.6, 3.0, 2.8, 1.8 g/s. With "structure + DEM slope" (0.019-0.024, the hypothesis that
  the DEM frame is tilted with the flume): 4-16 g/s, i.e. 8 to 40 x the catch. That hypothesis is rejected;
  slopes of 0.007-0.012 reproduce the catch within a factor of about 3 (transport laws carry that much).
- Main threads, slope 0.007-0.012 (DEM own or structure), medians over sections, ranges over the 4 DEMs
  and the laws:
  mean depth hbar 7.8-10.5 mm; max depth about 15-20 mm; wet width 29-47 cm; hbar/D84 2.8-3.7;
  U 0.19-0.33 m/s; Froude 0.78-1.08 (MS) and 0.62-0.84 (VPE); Reynolds U hbar/nu 1,700-3,000 (medians);
  Shields (hbar, D50) / 0.0495: 0.54-1.01 (MS), 0.59-1.11 (VPE); Shields at the thalweg (hmax) / Lamb:
  1.14-1.82 (MS), 1.30-2.02 (VPE). Fraction of main threads with Fr > 1: 0.05-0.82 (MS; half to 3/4 on the steeper H2, H3)
  and 0.00-0.14 (VPE).
- k_s from 2.0 to 3.0 D84 moves Froude by about 0.05 and Shields by about 1 %; the law (MS vs VPE) and the
  slope matter more.
- D50 sensitivity: every Shields ratio scales as 1.34 mm / D50; a bed D50 of 2 mm would multiply them by 0.67.

## Behavior between hourly DEMs (behavior.py -> behavior.out)
Same thread picking as regime.py; time link lifecycle.link_time (match within 0.5 width, as Trento/Savi).
Frame correction (PROPOSED): for each pair, the mode of dz in 0.25 m bands of x (bins 0.25 mm within +-30 mm),
interpolated in x, subtracted from every elevation difference. Offsets applied: H1->H2 +18.9 mm at x 0.6 m to
-14.6 mm at 6.9 m; H2->H3 -15.4 to -8.1 mm; H3->H4 -7.1 to +15.4 mm. After it, median DoD -0.14, -0.05,
+0.91 mm.
- Section-threads that CONTINUE into the next DEM (60 min of flow later): 0.65 (H1->H2), 0.74 (H2->H3),
  0.72 (H3->H4). Tracks seen in 1/2/3/4 DEMs: 987/365/204/529 of 2085.
  For comparison (docs/analysis-thread-lifecycle/NOTES.md): Savi NC2 lifetime from birth to abandonment
  median 32-35 min at 30-min scans; Trento most section-threads seen in one DEM only at 15-47 min.
- Continuing threads: lateral shift 0.07 [0.03-0.17] widths per hour (n 2360), i.e. a few mm; thalweg
  elevation change -0.2 / 0.0 / +1.0 mm (medians); relief change about 0. The 0.5-width match caps what can
  count as "continuing", so faster migration reads as end + birth.
- Ended threads (n 1011): fill at the old thalweg / old relief 0.29 [-0.04-0.57] (H1->H2), 0.70
  [-0.02-1.36] (H2->H3), 0.44 [-0.03-1.10] (H3->H4); all 0.38 [-0.03-0.94]. Filled >= 0.5 relief: 0.30,
  0.55, 0.46; >= 1 relief: 0.09, 0.39, 0.29; scoured instead (fill < 0): 0.31, 0.27, 0.26. Nearest thread in
  the next DEM 2.3 [1.0-4.5] old widths; within 1.5 widths ("moved", PROPOSED) 0.35-0.41. Ended-and-moved
  fill 0.41 / 0.62 / 0.50; ended-not-moved 0.16 / 0.77 / 0.42.
- Deepest thread of each section: stays put (shift <= 0.5 width) in 0.30 / 0.49 / 0.58 of sections; jumps
  > 3 widths in 0.61 / 0.35 / 0.31 (a jump can be the "deepest" label passing between two persistent threads,
  not only flow switching); fill at the old deepest thalweg 0.08 / 0.03 / 0.24 relief.
- DoD (after frame correction; LoD 2 x sqrt(SDE1^2 + SDE2^2) = 3.1-4.2 mm, PROPOSED): cells changed 0.15 /
  0.22 / 0.32; erosion 0.085 / 0.097 / 0.080, deposition 0.062 / 0.125 / 0.243.

## Time-lapse (UC1_C1_SF_02_TopView.mp4: 236 frames, 60 s apart, 1674 x 1094 px, one fixed window about
1.5 m of the flume; window position in DEM coordinates NOT registered). Looked at by eye, frames every 30 and
every 2 around 11:40-12:06 and 12:06-15:37 (scratchpad tiles, not kept):
- Water is turbid and shallow; visible flow covers broad sheets over bars, not only the incised threads.
  Trains of standing surface waves appear over the upper (upstream) part of the window in most frames from
  10:14 to 11:58, i.e. locally near-critical flow (my reading).
- The window's diagonal main channel and its bar keep the same position and shape for the first ~2.8 h of
  flow. Between 11:56 and 12:04 (late in hour 3, early recession, Q_op 1.45-1.43 L/s) flow spreads over the
  right half of the window into a broad new sheet with a sharp margin, which then holds through hour 4 with
  little minute-to-minute change. One switch in one window in 4 h; whether it is an avulsion or the widening
  of an existing thread I cannot say from the frames alone.

## Figure (fig_regime.py -> fig_regime.png/.pdf, fig_regime.out)
Main threads of all four DEMs (each DEM's own slope, MS k_s 2.5 D84; n 1662 thread-sections): Froude median
0.95 [0.81-1.03], Shields (hbar, D50 1.34 mm) / 0.0495 median 0.69 [0.52-0.92]. Sand flume box: Fr ~2,
5-6 x critical (task brief). Field bar: 1.2-1.8 x critical (FIELD-REPEAT-TOPOGRAPHY.md); field Fr 0.56 is my
arithmetic from that file's mean anabranch velocity 1.09 m/s and depth 0.38 m.

## Answer (interpretation, mine; measurements above)
1. Transport stage: the main threads of this turbulent gravel flume sit AT threshold, not far above it.
   Shields at the mean thread depth is 0.5-1.1 x critical (0.0495 or Lamb's 0.043-0.050) and at the thalweg
   1.1-2.0 x, across 4 DEMs, k_s 2-3 D84, MS or VPE, slope 0.007-0.012. Steeper slopes (0.019-0.024) are
   ruled out by the outlet bed-load catch. This is the field range (about 1.2-1.8), and 3 to 10 x below the
   sand flume (5-6). The proxy D50 (outlet catch) likely biases these HIGH.
2. Froude: near-critical, 0.6-1.1 (VPE 0.62-0.84; MS 0.78-1.08), with standing surface waves in the
   time-lapse. Between field (about 0.5) and the sand flume (about 2). A Froude-scaled model of a 1.6 %
   field reach is expected to be near critical; the flume does not separate the Froude number from the
   transport stage, both being set by slope and depth.
3. Flow: Reynolds U hbar/nu 1,700-3,000 at the thread medians, i.e. transitional to turbulent, versus 100-900
   in the sand flume; grain Reynolds number at D50 1.34 mm is well above 70 for these u* (not computed).
4. Behavior: threads are persistent. Most section-threads (0.65-0.74) survive each hour, shifting 0.07
   widths per hour; ended threads were filled by a median 0.38 of their relief (0.29-0.70 by interval),
   about 30 % scoured instead, and only 35-41 % had a new thread within 1.5 widths. The time-lapse window
   shows one channel held for 2.8 h, then one switch to a new broad flow path late in the peak. This is
   closer to the field picture (slow change, fill then switch) than to the sand flume (most threads gone
   within ~30 min, migrating scour holes), with the caveat that hourly scans cannot see sub-hour events.
5. Laminar vs transport stage: in this flume the flow is turbulent AND near threshold AND near-critical,
   and threads behave field-like. One run therefore agrees with both readings (turbulence matters; transport
   stage matters) and cannot separate them. What would: (a) a turbulent flume run far above threshold
   (Shields 3-5 x critical, e.g. a fine-sand or steep turbulent run; the Grenoble large floods, LF, with feed,
   are a partial step), and (b) a laminar run near threshold (sheet-flow sand at Shields ~1.2 x critical,
   Re < 500). If (a) gives sand-flume behavior and (b) field behavior, transport stage controls; the reverse
   points to flow regime.

## Limits
- DEM frames differ by up to ~10 mm over the reach (relative tilt); slopes from single DEMs are uncertain by
  about 0.005; corrected for in behavior.py by band modes, which assumes most of each band is unchanged.
- Bed-surface D50 not published; proxy from the outlet catch.
- Hydraulics are computed (one stage across each dry section, uniform flow), not measured; LSPIV videos
  (surface velocity, 92-107 MB each for this run) were NOT downloaded (beyond the 0.6 GB limit) and would be
  the direct check on U and Froude.
- One small-flood run (no feed, falling-and-rising hydrograph 1.19-1.59 L/s); four DEMs; time-lapse covers
  one ~1.5 m window that I did not register to DEM coordinates.

STATUS: COMPLETE (2026-12-07)
