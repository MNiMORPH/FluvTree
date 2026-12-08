# Sources checked (HEC-RAS solver review)

One line per page or file read; dead ends included.

- `~/models/FluvTree-backwater/docs/analysis-hecras-benchmark/REPORT.md` (earlier agent's benchmark record; read in full).
- `~/models/HEC-RAS/` on disk: no manual PDFs (only `Linux_RAS_v66/RAS_v.6.6_Linux.pdf`, `remove_HDF5_Results.pdf`). Dead end for manuals.
- `~/Dropbox/references`: grep for hec/ras/samuels/thomas/copeland/fread/usace: only the HEC-HMS technical reference (Feldman 2000), not relevant. Dead end.
- Downloaded 2026-12-03 with curl to `~/models/HEC-RAS/docs/` (text by `pdftotext -layout`):
  - https://www.hec.usace.army.mil/software/hec-ras/documentation/HEC-RAS%205.0%20Reference%20Manual.pdf (Brunner 2016, CPD-69; 8.67 MB)
  - https://www.hec.usace.army.mil/software/hec-ras/documentation/HEC-RAS%205.0%20Users%20Manual.pdf (CPD-68; 36.7 MB)
  - https://www.hec.usace.army.mil/software/hec-ras/documentation/HEC-RAS_4.1_Reference_Manual.pdf (4.2 MB)
  - https://www.hec.usace.army.mil/publications/ComputerProgramDocumentation/HEC-6_UsersManual_(CPD-6).pdf (HEC-6 user's manual 1993, 288 pp)
- HRM 5.0 text read: ch. 2 pp. 2-2 to 2-17 (steady energy, conveyance, alpha, friction slope, C/E losses, iteration,
  critical depth); pp. 2-26 to 2-48 (unsteady equations, channel/floodplain, box scheme, linearization, flow
  distribution factor, skyline); ch. 3 C/E coefficient table and supercritical note (p. 3-21); ch. 4 pp. 4-3 to 4-18
  (friction equations, Table 4-1, mixed regime, junctions); ch. 14 pp. 14-48 to 14-71 (spacing, Samuels, Fread,
  Courant, steep streams, LPI, drops, low flow, pilot channel).
- UM 5.0 text read: ch. 6 p. 6-171 (pilot channels); ch. 8 pp. 8-29, 8-30, 8-38, 8-39 (mixed flow/LPI, theta,
  tolerances, iterations); ch. 16 pp. 16-1 to 16-3 (LPI Eq. 16-1).
- HRM 5.0 ch. 13 (Sediment Modeling) pp. 13-1 to 13-31 read: quasi-unsteady time steps, Exner, grain classes,
  transport functions, capacity, deposition/erosion limiters, Thomas/Copeland/active layer, bed change, veneer.
- HEC-6 manual (CPD-6) ch. 2 pp. 13-19 read (text, and PDF pages 33-34 as images because the Exner FD equations
  2-33/2-34 are not in the text layer): iteration, representative hydraulic parameter weighting (Table 2-1),
  control volume, Exner FD form, time-step guidance, SPI.
- Confluence (current docs, crawled 2026-12-03 with curl into `~/models/HEC-RAS/docs/confluence/`, 194 pages of
  https://www.hec.usace.army.mil/confluence/rasdocs/rassed1d/ and its children; HTML stripped to text). Read in
  full: sediment-continuity, quasi-unsteady-flow, hydrodynamics-in-a-sediment-model, cross-section-weighting-factors-
  default-recommended, sediment-transport-energy-slope, modeling-headcuts-with-hec-ras-1d-sediment,
  mixed-flow-quasi-unsteady-sediment-simulation, sediment-computational-options, common-sediment-transport-error-
  messages, bed-change (+ volume-change-and-area-change-conversions, end-area, single-CV, Simpson's rule, combining,
  rouse-diffusion), bed-change-options, alternate-erosion-method-cem, floodplain-mass-partition-methods,
  movable-bed-limits, sediment-boundary-conditions, clear-water, junctions-and-flow-splits, set-pass-through-nodes,
  temporal-erosion-limiter, BSTEM overview / steps-in-a-bank-failure-analysis / time-steps-between-failure,
  sediment-computation-run-time-multiplier, flow-data-and-event-conditions.
- Dead end: https://www.hec.usace.army.mil/confluence/rasdocs/ras1dsedtr/latest -> HTTP 404 (guessed URL). The real
  space is .../rasdocs/rassed1d (found from https://www.hec.usace.army.mil/confluence/rasdocs index).
- Web search "HEC-RAS 1D Sediment Transport Technical Reference Manual confluence rasdocs": only mirrors (scribd,
  utexas, sdsu) of the 5.0 manuals; not used.
- HRM current (latest) Confluence: .../ras1dtechref/latest/theoretical-basis-for-one-dimensional-and-two-dimensional-
  hydrodynamic-calculations/1d-steady-flow-water-surface-profiles/computation-procedure: same text as HRM 5.0 p.
  2-11/2-12 on the minimum-error WS, critical-depth default, 0.94 Froude check, 50 % step limit (checked by grep).
  The parent page (.../1d-steady-flow-water-surface-profiles) has no child links in its HTML (dead end for crawling).
