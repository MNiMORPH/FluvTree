# Braided flume experiment data: time series of 3-D topography with photos

STATUS: COMPLETE (started and finished 2026-12-07)

Rule: only what was opened today is stated as fact. SNIPPET ONLY = from a search result, not opened. NOT OPENED = not looked at.

## Datasets confirmed (appended as found)

### 1. Johannot and Recking 2026, alpine braided gravel flume (Grenoble)

- Data DOI: https://doi.org/10.57745/QM4ZOO (Recherche Data Gouv, Dataverse). Paper: ESSD preprint doi:10.5194/essd-2026-197 (not read today).
- REACHABLE TODAY: the doi.org landing page via WebFetch returned an Anubis bot-protection "Access Denied". The Dataverse JSON API (curl, one 207 kB metadata call) worked, status OK, version RELEASED (published 2026-03-12, release time 2026-11-18). I opened the file listing and three small text files (README.txt, Metadata_DEM.txt, Metadata_DataAvailability.txt). No data file was downloaded.
- License: Etalab 2.0 (open licence, comparable to CC BY). Not restricted: every file listed as restricted = False. Open download.
- Contents (from the listing, 360 files, total 66.6 GB): 223 .tiff (115 DEMs plus 110 orthomosaics, minus rounding; README says 115 DEM, 110 ortho), 50 .mp4 (time-lapse TopView and FullView, one per run), 45 .MOV (LSPIV tracer videos for surface velocity; README says 46), 34 run .txt files, Metadata_*.txt, Metadata.tab, and Batch_Metashape_process.py.
- Per-DEM size about 130 MB (range 103 to 190 MB); per ortho about 420 MB; time-lapse mp4 20 to 83 MB; LSPIV MOV 50 to 165 MB.
- Vertical precision (Metadata_DEM.txt, SDE z of the flume main part): about 0.4 to 2.2 mm, typically 1 to 1.6 mm. DEM grid spacing 0.7 mm per pixel, orthomosaic 0.355 mm per pixel, mean vertical error 1 mm (from the ESSD preprint PDF essd-2026-197, read today; the preprint is a discussion-stage text).
- Experiment (README + Dataverse description): Froude-scaled from a braided reach in the French Alps; gravel-bed; each "run" is a 4-hour flume flood standing for a 24-hour field flood; large floods (LF) and small floods (SF) alternate in cycles C1..C7 under three upstream configurations UC1..UC3 (34 runs). Inputs: liquid and solid discharge at inlet (Qin sensors; per-run txt), outlet transported mass, 81 transported grain-size distributions, outlet bedload by force sensor. From the preprint (read today): flume 10 m long, 1.5 m wide, slope 1.16 %, Froude scale ratio 38 (prototype D84 108 mm against flume D84 2.8 mm, so fine sand to granule), peak water discharge 2.7 L/s (large flood) and minimum 1.2 L/s; sediment feed by computer-controlled injector (values in the per-run txt files, NOT OPENED). Forcing is a daily flood hydrograph with sediment feed, so unsteady and variable between cycles. Whether the flume bed is braided or confined-then-braided is a design of the entrance (confined stream entering a braided reach); braiding index NOT CHECKED.
- DEM timing (preprint, read today): the bed is surveyed dry, so each flood was stopped every 1, 2 or 4 h; H1..H4 are the hourly stops within a 4 h run, and in cycle UC1_C2 stops every quarter (Q1..Q4 of each hour). The initial condition of each run is the end topography of the previous one, so runs chain into one long series. Snapshots, not continuous; flow stopped at each survey. Time-lapse photographs every 60 s (top and full view).
- Wet/dry: not provided as a map; derivable from the orthomosaics (110 ortho, one per DEM mostly) and time-lapse top-view video.
- Smallest first look: Metadata files (about 25 kB) plus run UC1_C1_SF_02: four DEMs H1..H4 (133.6, 134.1, 133.0, 127.1 MB = about 0.53 GB) and their orthos (about 1.7 GB), plus TopView mp4 (36.6 MB). DEMs only: 0.53 GB. Cheapest single check: Metadata_DEM.txt + one DEM (130 MB).
- Full-time-series candidate: UC1_C2_SF_07 has 16 DEMs (H1..H4 x Q1..Q4) with orthos (about 2.1 GB DEMs, 6.7 GB with orthos).

### 2. Pandrin and Bertoldi, Trento "Pi" flume (sand/fine gravel braided), DEM series per discharge

- Data DOI: https://doi.org/10.5281/zenodo.8014454 (Zenodo v. 2023-06-07). Opened today: Zenodo API record, README.md, TOC.ods (16.7 kB, read fully).
- License CC BY 4.0, open download. Files: DEMs.zip 2.47 MB, SED_FLUX.zip 0.09 MB, TOC.ods, README.md; total 2.6 MB.
- Contents: 4 runs (q07, q10, q15, q20 = 0.7, 1.0, 1.5, 2.0 L/s), each with 10 DEMs (ASCII grids) at equal time steps, detrended (initial slope subtracted), plus sediment-flux time series (.ods) per run.
- From TOC.ods: channel width 0.6 m, slope 0.01, d50 0.001 m, 10 DEMs per run, interval between DEMs 47, 25, 19, 15 min (q07, q10, q15, q20), survey resolution 0.05 m streamwise by 0.005 m crosswise. Steady forcing; braided or bar-pattern regime not stated in what I opened (the Trento group calls these braided-bar experiments; UNVERIFIED here). No photographs in this record. Vertical precision NOT STATED. Water discharge only; feed rate not in TOC columns I saw.
- Smallest first look: the whole record is 2.6 MB. Reachable today: yes (Zenodo API).
- Companion: https://doi.org/10.5281/zenodo.17018603 (Bernard, Pandrin and Bertoldi, 2025-09-01, CC BY 4.0, 3 files, 234.8 MB): DEMs.zip 0.55 MB (10 DEMs of the q05 run, Q = 0.5 L/s, ASCII grids, detrended, "equal timesteps (Exner timescale)") plus Bedload_transport_maps.zip 234.2 MB (.npy stacks of bedload activity maps; short and long runs, long = 5 Exner-time intervals). It "completes the dataset of Capito et al. 2024" (that Capito dataset NOT OPENED, not located).

### 3. Savi et al. 2020 tributary-fan experiment, run NC2 (netCDF repackage)

- Data DOI: https://doi.org/10.5281/zenodo.7080126 (concept 10.5281/zenodo.7047108), published 2022-09-03, v1.1; opened today via the Zenodo API record. License CC BY (as written in the record). Open download.
- One file, savi2020.zip, 766.9 MB (T_NC2_scans.nc: topographic scans, elevation "eta", 1 mm horizontal and vertical resolution; T_NC2_images.nc: 489 overhead RGB frames from the run video at about 1 min intervals). Run duration 480 min; input water and sediment discharge of main channel and tributary given as metadata. Time between scans NOT STATED in the record (the SEAD description for the same flume, via a search snippet, says about 30 min; SNIPPET ONLY). Record warns image and scan pixel extents only approximately coincide.
- Original data: SEAD doi:10.26009/s0ZOQ0S6 (NOT OPENED, SEAD down).
- Experiment: sand, main channel with tributary fan, "No Change 2" (steady forcing). Single-thread to few-thread, not a classic braided river (UNVERIFIED).
- Smallest first look: no subset; 767 MB zip. Can be opened with xarray or the deltametrics toolbox (named in the record).

### 4. Otemma outdoor flume DEMs (Lane group, Lausanne), daily DEMs

- Data DOI: https://doi.org/10.5281/zenodo.8058495 (2023-06-20, CC BY 4.0). Opened today: Zenodo API record, file list (79 files, 2381 MB total).
- Two parallel outdoor flumes (A and B) near the Otemma Glacier forefield imitating floodplain tributary (groundwater-fed channel) conditions; daily DSLR photogrammetry; DEMs at 0.0005 m (0.5 mm) resolution, named mmdd_DEM_A / _B, about 19 to 42 MB each; two orthomosaics (0715). DEMs not corrected for refraction. Companion ADV velocities: 10.5281/zenodo.8278434 (255 MB). Not described as braided in the record (only a search tool said "check it"); this is a low-energy tributary mimic, not a braided river. Daily forcing is natural (discharge not in the record text I opened). Listed as a possible time series of bed topography; low priority for braiding.

### 5. Hull Total Environment Simulator, HYDRALAB RECIPE: flood sequencing in vegetated braided rivers

- Record: https://doi.org/10.5281/zenodo.4917675 (2021-06-09, CC BY 4.0): contains ONLY the Data Storage Report PDF (0.74 MB, read today). The data themselves are on Box links given in the report (universityofhull.box.com/s/...; five links); all five returned HTTP 404 today to curl, so the data are NOT reachable. 
- Report content (read): TES, two 2.5 m wide by 10.25 m long sand channels (D50 458 um, initial slope 0.015), 1.5 L/s channel-forming flow (6 g/s) for 21 to 48 h, then 1 h floods of 2 L/s (8 g/s) and 3 L/s (15.5 g/s), some with sediment deficit; alfalfa vegetation phase; Faro laser scans (3 mm point density at 10 m) after each flood (about 80 scan pairs, E57 point clouds), overhead time-lapse photos (six cameras, 1 to 60 s, 60 s typical), GoPro, continuous sediment output at 1 Hz. This is exactly the kind of data wanted (braided, laser scans, photos, forcing), but not downloadable as found. Contact in report: R. L. Fernandez, University of Hull.

### 6. Cuñez and Yang 2025, biofilm braided to meandering, SAFL

- DOI https://doi.org/10.13020/kr83-8898 (DRUM). Opened today: DataCite metadata only (the DRUM landing page and the doi redirect returned 403/Azure WAF to automated fetch, so no file list seen). License CC0 1.0 (DataCite). Description (DataCite): 3 replicates in a large SAFL flume, sand bed, constant sediment feed, alternating high and low flow cycles; top-view images and videos for each flow cycle, laser-scanner 3-D topography, trained YOLO segmentation model and scripts. Sizes not given. Braided river transitioning to a meandering channel by synthetic biofilm (so not steady braiding). Size and file list NOT SEEN.
- Limaye et al. 2018: DOI 10.13020/D6R088 (DRUM, handle 11299/192516), license CC BY-NC (DataCite). DataCite description: topography, image and flow-model data for 6 subaqueous density-current experiments and 2 subaerial river experiments. Landing page 403 to automated fetch; file list NOT SEEN (a search snippet mentions topography_files.zip; SNIPPET ONLY).

### Not reachable today

- SEAD (sead2.ncsa.illinois.edu and sead-published.ncsa.illinois.edu): connection refused / no response from curl and WebFetch on 2026-12-07. Tofelde et al. 2019 (doi:10.26009/s0ZYPUYN, redirects through doi.org to sead-published.ncsa.illinois.edu) and Chadwick SEAD records could not be opened. A web-search result page title "Physical experiments on fill-terrace formation and sediment-signal disruption" at sead2.ncsa.illinois.edu/datasets/5cf11c3ce4b0d85d81ef840d was returned; the search tool's summary (SNIPPET ONLY) says each run has a log sheet, laser scans, overhead photos and time-lapse movies, scans about every 30 min (10 to 15 min in base-level-fall run), 1 mm horizontal resolution.

### 7. Other records opened and judged not useful

- Zenodo 10.5281/zenodo.17306079 (alternate bars, 24 m flume, fixed banks, 40 and 60 cm wide, SfM DEMs at 0.5 mm, 301 MB, CC BY 4.0): final equilibrium state only, so no time series; not braided.
- Zenodo 10.5281/zenodo.7601496 (submarine braided channels with confinement, 242 MB .rar, CC BY 4.0): density-current analog with videos; not opened beyond the record; no dated topography series stated.
- Zenodo 10.5281/zenodo.23265264 (curvature and bifurcation in braided rivers, Excel and MATLAB, 2026-10-09, CC BY 4.0): record shows 0 files in the API listing; Excel summary data for figures, no DEMs.
- Zenodo 10.5281/zenodo.7075282 (Hull TES washover, 17.5 GB laser scans): washover deposition, not braided.
- NERC EIDC 10.5285/6749d033-cdf4-479b-ba85-015c3dbb476a (Hodge et al., TLS and CT of a flume gravel bed): not braided, 15 runs of bed surface before and after; SNIPPET ONLY for contents.
- Dryad 10.5061/dryad.wm37pvmvf (Greenberg, Chadwick et al.): Landsat channel masks for 80 field rivers, not an experiment.
- Savi-type sibling: Eslami and Radice 2025 (10.5281/zenodo.14883164) not re-opened today.

## Searched, nothing found

- Searched Zenodo API (q = "braided flume", "braided river experiment", "braided laboratory DEM", "braided physical model", "Hull Total Environment Simulator braided", "HYDRALAB braided", "braided river sand flume laser scan photographs", "Capito braided flume", "braided bar flume experiment DEM Bertoldi", "braided"): found Trento, Otemma, Hull report and the records in the list above. No Zenodo record for Leduc/Peirce/Ashmore (UWO), Kleinhans (Utrecht), Limaye, or Tofelde.
- DataCite API queries (braided river flume topography; braided laser scan experiment; braided physical model DEM): only Cuñez and Yang came up.
- Figshare API search: returned a non-JSON response, not usable; PANGAEA search page returned HTTP 200 but I did not parse it (NOT CHECKED). 4TU, DataverseNL, Borealis, Scholarship@Western: no search possible with these tools; web searches found no braided flume record there (negative via web search only).
- Web search for UWO (Ashmore, Peirce, Leduc, Middleton) data deposit: none found; consistent with "available from the corresponding author".
- Web search for Utrecht (Kleinhans) braided flume data: none found (only the Metronome estuary dataset in preprint essd-2026-427, not braided).
- Web search for Chadwick et al. SEAD records: nothing found; SEAD itself is unreachable.
- Web search for Limaye 2020 / Zhao et al. 2024 channel-belt data: no deposit found (SAFL project page says topography was scanned and photographs taken; SNIPPET ONLY).
- SEN data catalog (https://sedexp.net/data-catalog, opened, 63 entries): no entry titled braided; related entries opened: "Experimental alluvial fan evolution: channel dynamics, slope controls, and shoreline growth" (Reitz; Penn Sediment Dynamics Lab; CC-BY; gravel/sand fan with channelization and avulsion, collected 2008 to 2009; catalog entry gives no download link in the text I saw) and Tulane Delta Basin TDB entries (listed, NOT OPENED). The catalog does not list the Tofelde or Savi runs by those names.
- Not searched (no time or tool): Japan (Ikeda, Egashira, Iwasaki, Shimizu), New Zealand Lincoln flume (Hicks, Davies), ETH/EPFL, Exeter/Ashworth, IPGP Metivier microscale, Caltech Lamb/Ganti, Illinois Best/Garcia, Vazquez-Tarrio, Baynes, Wu, NCED DB03-1 and XES02 pages, PANGAEA, GFZ Data Services search beyond Tofelde, HydroShare, OSF, EPOS catalog, re3data.

## Ranking for our purpose (time series of 3-D topography with photos, braided, known forcing, open, small first subset)

1. Johannot and Recking 2026 (Grenoble, 10.57745/QM4ZOO): the only open record I confirmed with DEM time series (hourly, dry-bed), orthomosaics, 60 s time-lapse, input Q and Qs, outlet bedload; Etalab 2.0, reachable via API, but 66.6 GB total and each DEM about 130 MB; unsteady flood hydrographs; braiding degree not checked. First subset: Metadata files plus UC1_C1_SF_02 H1 to H4 DEMs (0.53 GB) and TopView mp4 (37 MB); add orthos (1.7 GB) for wet area.
2. Savi et al. 2020 run NC2 (Zenodo 10.5281/zenodo.7080126): scans (1 mm) plus 489 overhead frames at 1 min over 480 min, steady forcing, CC BY, one 767 MB zip. Pattern is a main channel with a tributary fan, not clearly braided; scan interval not stated in the record.
3. Pandrin and Bertoldi, Trento (10.5281/zenodo.8014454): 2.6 MB for four runs times 10 DEMs, steady discharge, with intervals (15 to 47 min), width, slope, grain size in TOC, plus sediment flux; CC BY; no photos, coarse grid (5 cm by 0.5 cm), channel only 0.6 m wide. Plus companion 10.5281/zenodo.17018603 (q05, 10 DEMs 0.55 MB, bedload activity maps 234 MB). Best for a trivial first download.
4. Hull TES vegetated braided runs (HYDRALAB, 10.5281/zenodo.4917675): ideal content (laser scans after each flood, 60 s overhead photos, sediment output) but data links 404 today; request from the Hull contacts.
5. Tofelde et al. 2019 SEAD: scans about every 30 min plus overhead photos, steady and stepped forcing; SEAD unreachable today (connection refused). Ask Tofelde (University of Potsdam) or retry SEAD later.
6. Cuñez and Yang 2025 (DRUM 10.13020/kr83-8898, CC0): braided to meandering with laser scans and images; file list not visible to me (403 WAF); try in a browser.
7. Limaye 2018 (DRUM D6R088), Otemma flume DEMs (8058495), UWO (on request).

STATUS: COMPLETE (2026-12-07), with the unsearched list above.
