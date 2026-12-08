STATUS: COMPLETE (source located; fix not built, a physics choice for AW)

# Where does the growing width-bed mode come from? (analysis/junction-mode)

Branch analysis/junction-mode from analysis/growing-mode at 3928b5d. Analysis only.

## Log
- jm.py (A = (D - I)/dt at dt = 1e-3 yr, central differences of _newton, tol 1e-12, as
  growing-mode/lin.py). `python jm.py single_on` / `single_off` (out/jm_single_*_output.txt):
  ONE reach, tributary 0's grid (31 nodes, 2 km), Q 6000, valley 10 km, S 1.5e-4, Xi 0.1,
  k_w of 0.07 yr, head at its initial channel's load, normal flow at base level 2 km below.
  The state is exactly steady (rate 0 in z_t, z_f, b). NO junction:
    single_on  (relief floor s = 0.05): 20 of 93 with Re > 0; 6.121 +- 14.36i, 6.118 +- 14.49i, 6.051 +- 14.67i
    single_off (today's default):       22 of 93 with Re > 0; 6.398 +- 13.81i, 6.377 +- 13.64i, 6.373 +- 14.07i
  Leading vector: b (|z_t| 0.009 per m of b, z_f 8e-6), nodes 22-29, H 4.928 m, b 1201 m.
  => The junction is not needed and neither is the relief floor. A steady uniform reach grows.
  Note: Im ~ 14.3/yr ~ 1/(0.07 yr), the widening time (unverified link; test by k_w).
- Instrument check: `python jm.py K256_4` gives 55 of 396 with Re > 0, 6.124 +- 14.4i (lin.py: 6.1237 +- 14.4i).
- Case E's network at t = 0 with nothing stripped (both tributaries intact), exactly steady (rate 0):
    E0_off_intact (no floor): 82 of 396 Re > 0; 6.403 +- 13.8i, 6.397 +- 13.82i
    E0_on_intact  (floor):    78 of 396 Re > 0; 6.13 +- 14.49i, 6.126 +- 14.47i
  Leading vector on BOTH tributaries (b at 26-30 and 57-61). So the cluster is there at t = 0
  in a steady network, with or without the floor, with or without stripping. (E0_off with the
  stripped cells closed was not run: not needed once single reach grows.)
- Single reach, other settings (`python jm.py single:years=0.7` etc.; relief off):
    widening time 0.7 yr (k_w / 10): 0 of 93 Re > 0; largest -0.006483 (b 1077 m, H 5.262 m)
    dx 4 km: 12 of 48 Re > 0; 5.576 +- 11.96i
    dx 2 km: 22 of 93;          6.398 +- 13.81i (single_off)
    dx 1 km: 36 of 183;         7.171 +- 17.65i
  disp.py: fastest wavelength 17 km (4.3 nodes) / 15 km (7.4 nodes) / 9.7 km (9.7 nodes); phase
  turns downstream (wave travels downstream, about 30 km/yr). Growth rises with refinement and the
  fastest wave shortens: not converged to a fixed physical wave, not fixed in nodes either.
- blocks.py single_off (block surgery on A): z_t ALONE (width and floodplain frozen) has
  30 of 31 growing, 53.94 +- 17.37i; A_tt's diagonal is +46.7/yr (raising the thalweg at a node
  raises it further). b alone: all damped (-14.5 slowest). (f,b) alone: damped. (t,b): the
  full growth (6.398 +- 13.81i). Removing db/dt <- z_t gives back 53.94 (the width DAMPS the
  bed's growth from 54 to 6.4/yr). The floodplain plays no part (removing its couplings: no change).
  => The source is the thalweg's own row: d(dz_t/dt)/dz_t > 0 at fixed width.
- Face rule is not it (`jm.py "single:_face_rule=centers"`, `"single:_face_kappa=-1"` (upwind),
  `"single:_face_fit=0"`): 8.747 +- 11.74i, 5.618 +- 13.91i, 6.398 +- 13.81i. Dead end.
- probe_tt.py (out/probe_tt_output.txt): steady single reach is exactly bankfull (h = H = 4.928 m,
  b 1201.5 m, Qc 0.29086 m3/s, Qf 0). Raising z_t at node 15 by 1 m (flow re-solved): depth there
  -0.926 m (the water surface rises 0.074 m: held by the reach below), bank stress up
  (d(R S_c)/dz_t = +3.24e-4), the cell's channel load +0.30 m3/s (the bed itself is stable:
  more leaves). Width within the part: db/dz_t = +0.0013 m per m in 1e-7 yr, i.e. A_bt = +1.28e4 /yr.
- The positive A_tt (+46.7/yr) is not the bed: z_t is not a conserved coordinate. The cell conserves
  M = (b z_t + (B - b) z_f)/B, so a wider channel at fixed M and z_f has its thalweg higher by
  H db / b (its bank's material on its bed). gain.py (out/gain_output.txt): G = A_bb + (H/b) A_bt =
  -46.82 + 52.65 = +5.825 /yr (single_off), tracking max Re of A on every grid:
    single_off 5.825 vs 6.398; single_on 5.504 vs 6.121; dx 4 km 4.079 vs 5.576; dx 1 km 6.773 vs 7.171;
    years 0.7: G 0.4553 but max Re -0.006483 (the bed's own balance damps it there).
- blocks_m.py (out/blocks_m_*_output.txt): block surgery in (M, z_f, b). single_off:
    width block ALONE (M, z_f fixed): 30 of 31 growing, 6.36 +- 1.433i; its diagonal +5.825/yr
    M alone: damped (top -7.3e-6); z_f alone: damped (-0.131)
    remove db/dt <- M: still 5.827 +- 1.433i (growth stays, oscillation goes)
    remove dM/dt <- b: 6.388 +- 1.289i
  single_years0.7: width block alone still grows (0.5076 +- 0.1409i), the full system does not.
  => The growth is in the width equation itself, through the bank's material raising the bed under a
  water surface held from below. The bed (Exner) coupling gives the oscillation (Im ~ 14/yr), not the growth.
- disp.py (out/disp_output.txt): the growing waves are 9-31 km long; the slowest-growing at dx 4 km
  is 31 km (Re 0.624). The backwater length h/S = 4.928 / 1.5e-4 = 32.9 km (arithmetic, not run).

## Answer
The junction is not needed. One uniform reach of tributary 0 (31 nodes, Q 6000, Xi 0.1, banks of
0.07 yr, normal flow below), exactly steady, has the same cluster (6.398 +- 13.81i without the floor,
6.121 +- 14.36i with it); so do the intact twins at t = 0. Face rule, relief floor and stripping do not
matter. The source is the width law at a fixed sediment volume of the cell: widening by db puts the
bank's material on the bed (z_t up by H db / b at fixed M); the water surface, held by the reach below
for waves shorter than the backwater length, rises only 7 % of that, so the channel shallows; at fixed
discharge the bank stress R S_f rises with the shallowing faster than it falls with the widening; so
the bank retreats faster. Width alone at fixed M has rate +5.8/yr (diagonal) and 6.36/yr (block).
The bed's own sediment balance is stable and couples in the oscillation. Slow banks (0.7 yr) leave the
width loop barely positive (+0.46) and the bed's balance damps it. Growth rises on refinement
(5.58, 6.40, 7.17 /yr at dx 4, 2, 1 km) as the shorter waves have the more nearly held surface.
Hypothesis (derivation, not run): with a held surface (fraction p of the rise not followed), the
wide-channel bank stress goes as b^-2 h^-7/3, so the loop gains where (7/3) p H/h > 2, p > 6/7 at bankfull.
