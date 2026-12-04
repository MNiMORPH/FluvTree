# Configuration log

## Step 1: existing floodplain cases (characterize.py -> characterize_output.txt)
- F_uniform_mild, F_uniform_steeper, F_valley_narrows, F_banks_fall, F_backwater, F_break, F_jump; dx 1000, 100, 10; mu 0.1, fit 10/3; depth grid 2001 pts, 0.05-20 hc.
- dx 1000 and 100: no node of any F case has a band with raw n < mu (no h*). Nothing to test there.
- dx 10: two bands at every node of F_uniform_*, F_backwater (H 0.5, B 300), 1845/2000 of F_valley_narrows, 13/2000 of F_banks_fall; one band in F_break, F_jump (H 0.3).
- column.py F_valley_narrows 10 300 -> column_Fvn10_B300_output.txt (line covers both bands, middle band overwritten)
- column.py F_valley_narrows 10 225 -> column_Fvn10_B225_output.txt (line crosses raw E in the middle band; top of the lower band left raw, floored n -0.0026)
## Step 2a: static map (static_map.py -> static_map_output.txt)
- 1680 sections: Q 50/100/400, H/hc 0.6..3, B/b 2..50, L 10..1000. Two-band 'raw' failures at L 10-30 only, B/b >= 2.5, H/hc 1.1-1.75.
- quadrature_check.py 50 0.6 50 10: one band, bankfull below h*: Gauss-16 quadrature error (confirmed with scipy quad).
- quadrature_check.py 400 1.75 50 10: two bands, raw E handed back, exact integration agrees with solver (-2.03).
## Step 2b: flow_cases.py uniform -> flow_cases_uniform_output.txt
- 24 uniform cases (Fr 1.1/1.3/1.5/2 x (H/hc,B/b) in (1.5,20),(1.5,50),(1.75,50),(1.2,5),(1.3,10),(deep 30 m,3)) x dx 10/30/100.
- FAIL (c) on dx 10 in 17 of 20 two-band cases (yN, floor no help); deep control converges yy with floor. dx 30/100 all fine.
- flow_cases.py levels -> flow_cases_levels_output.txt: 12 cases (Fr 1.3/1.5, level 1.2/1.6/2.0 hc, (1.5,20),(1.75,50)) x dx 10/30/100: dx 10 all NN with and without floor; dx 30/100 all yy.
- flow_cases.py breaks -> flow_cases_breaks_output.txt: 8 cases (0.45<->1.5, 0.8<->1.3) x 2 geometries x dx 10/30/100: dx 10 all NN except S2_0.45_to_1.5_H1.5_B20 (yy with floor); dx 30/100 yy with floor.
- flow_cases.py middle (10,30,100) -> flow_cases_middle_output.txt: 18 cases. NOTE: C.reference is NOT usable here: it clamps at the lower-E minimum (overbank critical depth) and returns non-uniform profiles for uniform flow; replaced by gvf_check.ref_profile.
- gvf_check.py -> gvf_check_output.txt: 4 level cases x 3 dx; floor+fit 0.17-0.31 err at dx 10/30, fit 0.001-0.018.
- repro_middle_band.py -> repro_middle_band_output.txt (minimal (b)+(d) repro).
- Outlet: _boundary calls _section with size-1 arrays -> floor not applied to base-level E (read src lines 882-896, 780-795).
- gvf_break.py -> gvf_break_output.txt: 4 slope breaks inside the middle band x dx 10/30/100; floor+fit larger errors at dx 10/30.
- Bands exist only for L <= 30 m (two bands) and L <= 300 m (one band) over the static map (Q <= 400, b 100). dx 1000: no band anywhere.
