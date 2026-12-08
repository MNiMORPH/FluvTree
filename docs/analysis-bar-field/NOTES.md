STATUS: COMPLETE (2026-12-07)

# Bar field: schematic and scanned bed under ANUGA, and the cross-stream bed-load balance

Started 2026-12-07. ANUGA 4.1.0 (conda env `anuga`, sequential; mpi4py absent).

## Log
- Directory and notes created.
- scan_spectrum.py/.out: scanned floor (x 0.45-1.50, y 1.05-1.52) detrended by a plane; down-valley
  autocorrelation crosses zero at lag 0.283 m (L = 4 x lag = 1.13 m; the reach, 1.05 m, is only
  about one wavelength); |dz/dy| (5 mm smoothed) median 0.045. PROPOSAL from this: L = 1.0 m.
- bars.py: schematic field (AW's staggered rows = Fourier mode m = 2, 3 rows; unit-bar shape: flat
  crowned top, gentle head, lee face 0.2, lobate diagonal front, tapered head, confluence scours).
  Lab defaults (each a PROPOSAL, sources in the file): W 0.48 m, m 2, L 1.0 m, H 5 mm, scour 3 mm,
  b 0.17 m, taper 0.75, a_s 0.30, a_l 0.25 m, S_MARGIN 0.04, S_STOSS 0.02, S_LEE 0.20,
  front recess 0.12 m, crown 0.15, scour sigma 0.10 x 0.05 m, valley slope 0.077.
  A first version with narrower bars (b 0.12, taper 0.5) left wide flat lows; discarded.
- run_anuga.py tests: 10-s coarse run (2 cm mesh) fine; OpenMP 8 threads 3x faster than 1.
  1-cm schematic: steady by about 25 s (outflow within 0.1 % of inflow; dh mean 1e-7 m).
  FINDING (1-cm meshes, to be confirmed at 5 mm): in 2-D the flow does NOT stay in the threads.
  Schematic: depth median 0.8 mm, > 0.3 mm over all the bed; scanned bed: about 37 cm of the
  floor under > 0.1 mm, 17 cm under > 1 mm, 4 cm under > 2 mm. The bar heads rise only 0.02 above
  the valley plane, so the bed still falls at 0.057 down-valley over a bar head: water runs over.
  ANUGA mass balance exact (imbalance 1e-17 m3); cross-section discharges read 0.3 to 1 % high
  (ANUGA's section interpolation).
- Production runs launched (run_all.sh): 5-mm mesh (triangle legs 3.5 mm, area 6.25 mm2), 60 s;
  schematic and scan at Q 63, 95, 143 mL/s (k_s 6.8 D) and 95 mL/s at k_s 2.5 D; hmin 1e-6 check;
  field scale x100; mesh check on a 2-wavelength schematic at 5 mm and 2.5 mm.
- analyze.py written and tested on a 2-cm debug run (deleted). Added a sensitivity the brief did not
  ask for: the near-bed (helical, Engelund-type) deflection of the transport direction from the
  streamline curvature, A = 7 (PROPOSED), because a depth-averaged solver has no secondary flow and
  the classical point-bar balance rests on it. Debug run (2 cm mesh; not a result): on margins the
  depth-averaged flow runs DOWN the flanks (phi_up median -23 deg), against a needed +0.5 to +1.9 deg.

## Reference runs, Q 95 mL/s, k_s 6.8 D (n 0.01242), 5-mm mesh, 60 s (derived/sch_Q95_ks6.8.out, derived/scan_Q95_ks6.8.out)
Numbers pasted from those files; definitions are in analyze.py's docstring, printed at their top.
- Convergence, schematic: discharge at four sections 9.498e-05 to 9.521e-05 against 9.5e-05 in;
  volume change between the last two outputs -1.9e-05 (relative); mean |dh| 6.0e-08 m, max 1.1e-05 m.
  Scan: sections 9.513e-05 to 9.591e-05; volume -1.8e-04; mean |dh| 4.9e-07 m, max 1.5e-04 m.
  ANUGA's own volume integrals balance to round-off in every run (imbalance column in runs/*.log).
- 2-D flow is a sheet over most of the floor: schematic depth median 0.80 mm (p10 0.52, p90 1.53),
  wetted (> 0.1 mm) over all 0.48 m; scan median 0.90 mm (p10 0.17, p90 2.12), wetted width 0.39 m
  (> 0.1 mm), 0.17 m (> 1 mm). Froude median 2.25 and 2.14; Reynolds median 156 and 186.
- Shear stress against rho g h S (S = 0.0704): ratio median 1.18 (schematic), 1.11 (scan); within
  0.5 to 2 on 94 % and 90 % of wet cells. It falls with depth: 1.6 / 1.2 in sheets under 0.5 mm,
  0.6 in 2 to 4 mm deep threads, 0.06 in the scan's > 4 mm pools. Load-weighted (Wong-Parker load from
  ANUGA's stress over that from depth-slope): 1.04 schematic, 0.59 scan.
- Flow angles on margins (transporting, |dz/dy| >= 0.02): flow runs DOWN the flanks, off the bars into
  the threads. phi_up median -24.2 deg (schematic), -16.7 deg (scan); needed +0.57 / +0.75 deg (G 0.25),
  +2.0 / +2.6 deg (G 0.88). Flow climbs the flank on 1.7 % (schematic) and 19 % (scan) of margin cells.
  Advection within a factor of two of the gravity term: 0.1 % / 2.7 % (G 0.25), 0.4 % / 6.3 % (G 0.88).
  Advection and gravity both down the flank on 89 % / 71 %. Advection is 1.1e-06 / 9.8e-07 m2/s
  against gravity 2.7e-09 / 2.0e-08 (G 0.25): advection outweighs gravity by 100s, in the wrong sense.
  Helical (near-bed) correction, A = 7: deflections median 0.3 to 0.4 deg, p90 0.7 (schematic) and
  2.1 deg (scan); margin shares change by at most 1 percentage point.
- Exner tendency (G 0.25, depth-averaged direction; shown similar for the other three cases):
  schematic: bar heads erode (E > 0 on 0.1 % of cells), lee faces erode strongly (median -1.4e-04
  m/s), thalwegs and confluence scours fill (construction classes: E > 0 on 90 % and 60 %);
  corr(E, z') = -0.19 (bars lose, lows gain: decay); fit c_x = -5.1e-04 m/s (UPSTREAM migration),
  growth -5.3e-03 1/s, R2 0.08. Scan: corr(E, z') = -0.14, c_x = +2.6e-04 m/s, growth -6.2e-03 1/s,
  R2 0.025 (the bed tendency is mostly not explained by the bar form).

## Machine shared; queue cut (2026-12-07, about 02:10 to 03:10)
Another session's ANUGA runs share the 16 cores (load 25); a 60-s run took 24 to 47 min. The queue
was cut: Q 143 and k_s 2.5 D runs at 40 s (the 60-s runs were steady by 30 s); the field-scale run
and the hmin 1e-6 run DROPPED (not run); the 2.5-mm mesh check REPLACED by a 10-mm run of the
reference case (so the 5-mm mesh is the "twice as fine" one; 2.5 mm was not run).
- Q 63 mL/s (60 s): converged (schematic sections 6.296e-05 to 6.316e-05 against 6.3e-05; scan
  6.31e-05 to 6.348e-05). Same picture as 95: phi_up median -25.0 / -17.5 deg; flow climbs the
  flank on 0.9 % / 18.6 % of margin; factor-two share 0.2 % / 2.5 % (G 0.25).
- MESH (schematic, Q 95, 10 mm against 5 mm): depth median 0.81 / 0.80 mm, Froude 2.24 / 2.25, tau
  ratio median 1.18 / 1.18, phi_up median -23.7 / -24.2 deg, climbing share 1.0 / 1.7 %. The flow
  answer does not depend on the mesh. The Exner fit does: corr(E, z') -0.24 / -0.19, c_x -0.16 /
  -0.51 mm/s (lee-face derivatives); the sign holds, the speed does not.
- Q 143 mL/s and k_s 2.5 D (40 s): converged (section discharges within 1 % of the inflow; the
  schematic k_s 2.5 D outlet section reads 0.8 % low). All nine analyzed runs: summary.out.

## All runs (summary.out; G 0.25 / 0.88, depth-averaged direction)
Across Q 63 to 143 mL/s and k_s 6.8 D or 2.5 D, on both beds:
- tau / rho g h S median 1.08 to 1.21; load-weighted 1.02 to 1.04 (schematic), 0.52 to 0.64 (scan).
- phi_up median -23.0 to -25.0 deg (schematic), -15.9 to -17.5 deg (scan); needed 0.57 / 2.02 deg
  and 0.74 to 0.80 / 2.60 to 2.82 deg. Flow climbs the flank on 0.9 to 2.7 % (schematic) and 17.5 to
  19.9 % (scan) of margin cells; advection within a factor of two of gravity on 0.1 to 0.6 %
  (schematic) and 2.2 to 6.8 % (scan).
- corr(E, z') -0.18 to -0.21 (schematic), -0.13 to -0.14 (scan).

## Answer (measurement above; interpretation here, as HYPOTHESIS)
- Measured: in depth-averaged shallow-water flow over both beds the flow on bar margins runs DOWN
  the flank, off the bars into the threads, at 16 to 25 deg (median), not up it at the 0.6 to 2.8
  deg needed. Its cross-stream advection of bed load is about 100 times the gravity term and in the
  same direction. Flow steering does NOT supply the missing flux on the schematic (no margin
  balance anywhere but a few cells) or on the scanned bed (a factor-two balance on 2 to 7 % of
  margin cells; about one in five cells with the flow climbing; where these lie was not mapped).
- Measured: the 2-D flow does not stay in the threads: a sheet 0.2 to 2 mm deep covers most of the
  floor (bar tops included), Froude about 2, Reynolds 10 to 600.
- Hypothesis: at Froude 2 and depths of a millimeter the water follows the steepest descent of the
  bed (the valley slope 0.077 plus a flank slope of 0.04 gives atan(0.04/0.077) = 27 deg), so it
  drains off bars, the opposite of the subcritical point-bar balance (where helical flow and
  superelevation drive near-bed flow up the bar). The helical correction (Engelund, A = 7) turns
  the near-bed flow by 0.3 to 2 deg and changes the margin shares by at most 1 percentage point.
- Hypothesis on the bed: the tendency correlates negatively with the bar form on every run: bars
  lose, threads and scours gain: the bars DECAY under this flow and transport law. Schematic: bar
  heads erode on almost every cell; the steep lee faces erode at their brink and deposit at their
  foot (the fronts relax); the fitted migration is upstream (antidune-like, as expected at
  Froude > 1), but its speed is not mesh-converged (-0.16 to -0.51 mm/s). Scan: weak, mostly noise
  from steps (the scan stitch at x 1.31 to 1.33 m, the walls); fit explains 2 to 3 % of the variance.
- So what holds the scanned margins, if anything, is not depth-averaged steering. Candidates not
  tested here: the bars are not steady (the scan is not shown to be at equilibrium; the flume
  cycles of widening and collapse), flow at a lower, effective discharge when water is confined to
  threads, unsteadiness and switching, or physics outside the shallow-water equations at these
  depths (surface tension, laminar sheets, non-hydrostatic flow at the lee faces).

## Not done
- Field-scale run (x100): not run (machine shared). Under undistorted Froude scaling with
  n proportional to lambda^(1/6) and hmin scaled, the shallow-water equations with Manning friction
  are exactly scale-invariant, so it would test the solver, not new physics. bars.scaled(lam) gives
  the field (lambda 100: belt 48 m, bars 0.5 m high, D 14.4 mm, Q 9.5 m3/s, n 0.0268).
- 2.5-mm mesh check: replaced by 10 mm against 5 mm (above). hmin 1e-6 check: not run.
- Streamwise bed-slope term of the transport direction: not included (as before).
- Figures: fig_bed, fig_flow (depth and velocity), fig_shields, fig_ratio_DS, fig_angle, fig_exner
  (G 0.25, depth-averaged), fig_margin_angles; reference runs only. figcheck clean on all.
- Derived gridded fields for the two reference runs, derived/*_fields.npz, 4 to 5 MB each.
