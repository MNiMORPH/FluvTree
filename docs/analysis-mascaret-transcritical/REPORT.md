STATUS: COMPLETE

# MASCARET transcritical kernel against the mixed-regime reference (fixed bed)

Started 2026-12-03. Log of what was tried and found, appended as it happens.

## Log

- Read `docs/analysis-mascaret-check/` (SARAP run through TelApy, conda env `mascaret`) and
  `docs/analysis-partial-inertia/fixed_bed.py` (cases; reference on 2-m nodes).
- MASCARET sources read (`$CONDA_PREFIX/opentelemac/sources/mascaret`): kernel 3 is `<code>3</code>`; boundary types in
  `Modules/m_extremite_t.f90` (1 Q, 2 level, 6 free outflow, 8 level and Q); kernel boundary logic in
  `Mascaret/mascaret.f90` lines 500-700 (a supercritical inflow needs both Q and a level: type 8 with a law of type 3,
  file columns time, level, discharge). `GPES = 9.81` is a compiled parameter (`Modules/m_parametre_c.f90`); the
  reference uses 9.805. Not changeable without a rebuild; not rebuilt.
- Friction: FluvTree's fixed-bed case is `Q = K b h h**(2/3) S**0.5` (GravelClosure, `hydraulic_radius=False`, so
  R = h), K = g**0.5 / (0.17 D**(1/6)) = 33.0436 m^(1/3)/s. That IS a Strickler law. MASCARET's
  `conservFrotVertical = false` leaves vertical walls out of the wetted perimeter (`Planim/papy.f90`), so R = h in
  MASCARET also. The law is matched exactly; what is left is MASCARET's tabulation of the conveyance in level
  (linear interpolation in area, `Mascaret/frotte.f90`).
- `run_mascaret.py` written. The transcritical kernel RUNS in this build through TelApy (no error). First runs,
  2 km at dx = 10 m: uniform 0.396491 m everywhere (normal depth 0.396495); break: head 0.791108, 0.467136 at the
  break (= critical depth for g = 9.81), outlet 0.396491; jump: head 0.396495, outlet 0.791112.
- The variable time step is active through the API: `State.DT` after the run differs from the dt passed to
  `compute`, and (u + c) DT / dx at the final state is 0.800 = nbCourant.
- Seen: in the jump case max |Q - 100| at the nodes is 3.6 m3/s at steady state (one node, at the captured jump).
- `compare.py` written (reads every `mascaret_*.json`; reference read at MASCARET's sections, no interpolation).
  First table, 2 km at dx = 10 m: uniform max 1.26e-05; break max 5.97e-02 at x = 1010 (one section below the
  break, MASCARET 0.374258 against 0.398033, an undershoot below normal depth), far500 1.36e-05, far100 1.24e-03;
  jump max 1.17e-01 at x = 990 (the one section inside the captured jump), far500 = far100 = 1.26e-05, jump at
  1000 against the reference's 992.
- Production runs launched: each bed, 2 km at dx 2, 4, 10 m and 20 km at dx 10, 20, 50 m (spacings chosen so that
  every MASCARET section lies on a 2-m reference node).
- 2 km, all three spacings of "uniform" and "break", and 20 km "uniform" finished (steady to 1e-7 m per chunk in
  4 to 9 chunks; wall 0.1 to 5 s).
- DEAD END / process note: the first `break 20000 10` run gave no result in 9 min of CPU and was stopped (the script
  printed nothing until the end, so its state is unknown). `run_mascaret.py` now appends a line per chunk to
  `progress_<tag>.txt`. `break 20000 50` then converged in 9 chunks (35,600 s of model time, 1.3 s wall), with a
  steady max |Q - 100| of 2.5e-3 m3/s.
- Remaining runs launched in sequence, log in `batch1.log`: break 20 km dx 20; jump 2 km dx 2, 4; jump 20 km dx 50,
  20, 10; break 20 km dx 10 last.
- First full table (single-quiet-chunk stopping rule) seen; numbers superseded by the rerun below, same to the digits
  printed except the 20-km "break" runs.
- FINDING: the 20-km "break" runs do not settle. dx = 10 m: the largest change of depth per chunk (3,956 s) cycles
  2.3e-05, 1.2e-04 to 2.4e-04, the same again, 4.6e-05, 3.0e-05 with a period of 5 chunks for 100 chunks, once
  2.5e-03, with no decay (`progress_break_20000_dx10_first_run_stopped.txt`). dx = 20 m: decays to 1.2e-07, jumps to
  2.2e-04, decays to 6.9e-08 (period 11 chunks); the first run stopped there and called it steady, which it was not
  (`progress_break_20000_dx20_first_run.txt`). So the stopping rule is changed: below 1e-7 m for 12 chunks in a row
  (three transit times), at most 120 chunks. All runs redone with that rule (`run_all.sh`).
- Process note: twice a `pkill`/`kill` pattern matched my own shell and killed the command (exit 144); nothing lost.
- FINDING (rerun with the 12-quiet-chunk rule, in progress): the 2-km "break" runs are not steady by that rule
  either. `progress_break_2000_dx10.txt`: the change per chunk (396 s) falls geometrically to 5e-13 m, then two chunks
  of 1e-05 to 4e-03 m, then falls again, every 9 chunks, for 120 chunks. The kicks' largest change is at the break
  (x = 1000) or in the supercritical reach below it or at the outlet. Largest change per chunk over the last 12
  chunks: dx 2 m 1.32e-06 m, dx 4 m 5.54e-05 m, dx 10 m 2.90e-03 m. "uniform" and "jump" are steady by the rule.
  Hypothesis, NOT tested: the Roe flux at the sonic point (the break, where the flow is critical) switches when the
  state has converged to round-off. The single-quiet-chunk rule of the first runs happened to stop in a quiet phase.
- Decision (mine, a proposal): store the profile of the QUIETEST chunk (smallest change of depth over a chunk), and
  report both that change and the largest change per chunk over the last 12 chunks, so the size of the kicks is
  beside every number.
- Final script: 12 quiet chunks or 60 chunks; the stored profile is that of the quietest chunk; `depth_last` kept.
  All 27 runs redone with `run_all.sh` (log `run_all.log`, no error), `compare.py > compare_output.txt`.
- Fallback (unsteady subcritical kernel with its transcritical options): NOT tried, because the transcritical kernel
  runs.

## Result (numbers copied from `compare_output.txt`)

MASCARET's transcritical kernel (code 3) runs in this build through TelApy and gives, away from the break or jump,
the reference's depths to 1.1e-05 to 1.9e-05 (relative) in "uniform" and "jump"; with the section tabulated every
1 mm of level in place of 5 mm (runs `_p1`) that is 6.03e-07, so it is the tabulation. In "break" at dx = 10 m on
2 km, far500 is 1.36e-05 and stays 1.48e-05 with the 1-mm tabulation: there it is not the tabulation (the M2 curve
500 m above the break at that spacing).

Columns as defined in the header of `compare_output.txt`: max = largest |h_MASCARET - h_ref| / h_ref over all
sections; far500, far100 = the same more than 500 m, 100 m from the break (and from the reference's jump).

| run | steady | max | x_max [m] | far500 | far100 | jump, reference [m] | jump, MASCARET [m] |
|---|---|---|---|---|---|---|---|
| uniform 2 km dx 2 | yes | 1.11e-05 | 76 | 1.11e-05 | 1.11e-05 | none | none |
| uniform 20 km dx 10 | yes | 1.26e-05 | 10 | 1.26e-05 | 1.26e-05 | none | none |
| break 2 km dx 2 | NO | 4.64e-03 | 998 | 1.11e-05 | 1.66e-04 | none | none |
| break 2 km dx 4 | NO | 2.26e-02 | 1004 | 1.11e-05 | 9.98e-05 | none | none |
| break 2 km dx 10 | NO | 5.97e-02 | 1010 | 1.36e-05 | 1.24e-03 | none | none |
| break 20 km dx 10 | NO | 5.97e-02 | 10010 | 1.36e-05 | 1.24e-03 | none | none |
| break 20 km dx 20 | NO | 9.49e-02 | 10020 | 4.74e-05 | 3.75e-03 | none | none |
| break 20 km dx 50 | NO | 1.34e-01 | 10050 | 6.10e-03 | 7.07e-02 | none | none |
| jump 2 km dx 2 | yes | 5.09e-02 | 990 | 1.11e-05 | 1.11e-05 | 992 | 992 (last section below critical: 990) |
| jump 2 km dx 4 | yes | 8.32e-02 | 992 | 1.11e-05 | 1.11e-05 | 992 | 992 (988) |
| jump 2 km dx 10 | yes | 1.17e-01 | 990 | 1.26e-05 | 1.26e-05 | 992 | 1000 (990) |
| jump 20 km dx 10 | yes | 1.17e-01 | 9990 | 1.26e-05 | 1.26e-05 | 9992 | 10000 (9990) |
| jump 20 km dx 20 | yes | 2.46e-01 | 9980 | 1.61e-05 | 1.61e-05 | 9992 | 10000 (9980) |
| jump 20 km dx 50 | yes | 6.45e-01 | 9950 | 1.93e-05 | 1.93e-05 | 9992 | 10000 (9950) |

- Jump: the largest difference is in every run the ONE section inside the captured jump (the last one below
  critical depth); at dx = 2 m the sections on both sides agree with the reference to 4.2e-04 or better (992 m:
  0.593753 against 0.594005), and the jump sits between the same two nodes (990 and 992 m) in both. At coarser
  spacing MASCARET's jump is at the first section at or after the reference's.
- Break: the difference is concentrated within tens of meters of the break and falls with the spacing (max 5.97e-02,
  2.26e-02, 4.64e-03 at dx 10, 4, 2 m). At dx = 10 m the section below the break undershoots normal depth (0.374258
  against the reference's 0.398033); at dx = 2 m there is no undershoot. At the break MASCARET has 0.467136 m, the
  critical depth for ITS g = 9.81; the reference has 0.467216 (g = 9.805): -1.70e-04.
- Same answer from a start at 1.3 times normal depth (`_s1.3`) and at Courant number 0.4 (`_c0.4`), to the digits
  printed.

## Steadiness, time step, run time

- Time step: MASCARET's variable step at Courant number 0.8 (0.4 in `_c0.4`); last steps 0.356 s (dx 2 m) to 8.9 s
  (dx 50 m). Wall time 0.4 to 149 s per run (table 2 of `compare_output.txt`).
- "uniform" and "jump": steady (change of depth per chunk below 1e-7 m for 12 chunks in a row; at the end 1e-14 to
  5e-08 m per chunk).
- "break": NOT steady by that rule in any run. The solution settles to round-off (change per chunk 1e-13 to 5e-13 m
  on 2 km) and is then kicked, again and again: largest change per chunk over the last 12 chunks 7.7e-07 to 9.3e-04 m
  on 2 km, 1.3e-04 (dx 10), 2.0e-04 (dx 20), 4.8e-03 m (dx 50) on 20 km. The stored profile is the quietest chunk's;
  on 20 km at dx = 10 m the quietest chunk still changed by 2.2e-05 m. Largest |depth at the end of the run - stored depth| ("wobble"): 1.6e-08 m or
  less on 2 km; 2.7e-07 (dx 10), 6.2e-05 (dx 20), 1.8e-04 m (dx 50) on 20 km.
  Cause not established (hypothesis, not tested: the Roe flux at the sonic point).
- Discharge at the sections: uniform to 1e-13 relative; MASCARET's nodal discharge in the one section inside the
  jump is off by 1.1e-02 (dx 2 m) to 5.9e-01 (dx 50 m) of Q; every other section carries 100 m3/s.

## Friction and what was matched (item 3)

Matched exactly as a law: Strickler K = 33.0436 m^(1/3)/s = g**0.5 / (0.17 D**(1/6)) (g = 9.805, D = 0.03 m), with the
vertical walls left out of the wetted perimeter so that R = h, as in FluvTree. Normal depth, MASCARET minus
reference, relative: steep reach (slope 0.02, 0.396495 m) -1.1e-05; mild reach (slope 0.002, 0.791112 m) -2.3e-06;
with the 1-mm tabulation -5.3e-07 and +4.6e-08. Not matched: g (9.81 compiled into MASCARET against 9.805), which
moves critical depth by -1.70e-04 and does not enter normal depth.

## Boundaries used

Reference (`fixed_bed.reference`): outlet node at x = length with the normal depth of the downstream reach if that
is subcritical, else critical depth; head at the normal depth of the upstream reach if supercritical. MASCARET:
"uniform" Q and normal level at the head (type 8), free outflow (type 6); "break" Q at the head (type 1), free
outflow (type 6); "jump" Q and normal level at the head (type 8), level of normal depth at the outlet (type 2).

## Files

- `run_mascaret.py` (one run), `run_all.sh` (all 27), `run_all.log`
- `mascaret_<bed>_<length>_dx<dx>[_s1.3|_c0.4|_p1].json`: x, z_bed, depth, discharge, depth_last, settings, history
- `compare.py`, `compare_output.txt`
- `progress_*.txt`: change of depth per chunk of each run; `*_first_run*.txt`, `*_120_chunks.txt` from earlier runs
- `work_*/`: MASCARET's input files of each run

## Reproduce

`cd docs/analysis-mascaret-transcritical && bash run_all.sh > run_all.log 2>&1 && python3 compare.py > compare_output.txt`
(conda env `mascaret`; about 10 min).
