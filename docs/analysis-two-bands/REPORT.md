STATUS: COMPLETE

# Two-band floor analysis

## Finding 1 (step 1): the existing floodplain cases already have two bands on 10-m nodes, and the floor handles them in two different wrong ways depending on the valley width

Command: `PYTHONPATH=src:tests python docs/analysis-two-bands/characterize.py` (output `characterize_output.txt`), and
`column.py F_valley_narrows 10 300 0.1 0.2 0.6`, `column.py F_valley_narrows 10 225 0.1 0.2 0.6` (outputs `column_Fvn10_B300_output.txt`, `column_Fvn10_B225_output.txt`).

On 1,000- and 100-m nodes no node of any F case has a depth with raw n < 0.1, so the floor does nothing. On 10-m nodes,
with H = 0.5 m, b = 100 m, Q = 100 m3/s (hc 0.4672 m), raw n < 0.1 in two bands, 0.239-0.474 m (in bank, around critical
depth) and 0.504-0.571 m (just over the banks), with a stable band 0.474-0.504 m between them. h* = 0.5712 m (B 300 m).

- (b) B = 300 m (F_uniform_*, F_backwater, most of F_valley_narrows): E_mu stays below the raw E through the middle band and
  the lower band, so the floor replaces E at every depth below h*, the stable middle band included. All 19 grid depths of
  the middle band are changed; largest |E_floor - E_raw| there 0.00759 m. Floored n is about mu throughout (least 0.0984,
  the shortfall at the kink of the section at bankfull).
- (a) B = 225 m (F_valley_narrows near its throat): E_mu crosses the raw E inside the middle band, so below the crossing the
  floor hands back the raw E, and the top of the lower band (0.452-0.474 m) keeps its raw n: floored n = -0.0026 at
  h = 0.4567 m. Over F_valley_narrows on 10-m nodes 46 nodes have floored n < 0 somewhere; the least is -0.0456 at node 918
  (B 211.5 m) at h = 0.4494 m.
- F_banks_fall on 10 m: 810 nodes with floored n < 0, least -0.2149 at node 1146 (H 0.530, B 300) at 0.4232 m. F_break and
  F_jump (H 0.3, ONE band, 0.239-0.459): floored n = -0.0966 at 0.2621 m, in slices below the bank height. Diagnosed below.

None of these cases fails the test suite: their solved depths lie above h* (flow over the floodplain) or, in F_break /
F_jump, in depths of the band where floored n is mu. Whether a solve can be put on the affected depths is step 2.

## Finding 2 (step 2a, static): two separate ways the floor leaves n < mu, the second one not about two bands

Command: `PYTHONPATH=src:tests python docs/analysis-two-bands/static_map.py` (output `static_map_output.txt`): 1,680
sections (Q 50/100/400 m3/s, b 100 m, H/hc 0.6 to 3, B/b 2 to 50, L 10 to 1000 m), n with the solver's floored E on 2001
depths. Summary pasted from the output (bands with raw n < mu, cause of the least floored n below h*):

```
   (0, '-') 1103
   (1, '-') 280
   (1, 'line') 177
   (1, 'nostar') 2
   (2, '-') 60
   (2, 'line') 28
   (2, 'raw') 30
```

(i) Two bands, lower band left raw ('raw', 30 sections; the two-band failure (a)). The continuation E_mu falls below the raw
E in the stable middle band, so the min hands the raw E back there and through the top of the lower band. Worst:
Q 400, H/hc 1.75, B/b 50, L 10: least floored n -2.2616 at 0.663 hc. `quadrature_check.py 400 1.75 50 10`
(output `quadrature_check_Q400_H1.75_B50_L10_output.txt`) recomputes E_mu with adaptive quadrature: n_exact = n_solver
= -2.0316 at h = 0.8021 m (raw E used from about 0.80 m up to 2.0 m; h* 2.16473 m, H 2.06029 m). Not a quadrature effect.
These sections need B/b >= 2.5 and H/hc 1.1 to 1.75, and L 10 or 30 m.

(ii) The continuation itself misses n = mu where the bank height lies below h* ('line', 177 one-band and 28 two-band
sections). `quadrature_check.py 50 0.6 50 10` (output `quadrature_check_Q50_H0.6_B50_L10_output.txt`): with the solver's
E, n swings from -8.2 to +20.8 at depths below H = 0.1766 m (h* 0.20724 m); with E_mu integrated by
`scipy.integrate.quad` split at H, n = 0.1000 at every depth. The solver's E differs from the exact E_mu by up to
7.8e-3 m there, alternating in sign. Cause: the 16-point Gauss rule of `_section` integrates (psi - 1/2) L s across
bankfull, and the integrand is not smooth there; it rises from 6.04 at H(1 + 1e-6) to 8.87 at H(1 + 1e-3) and 17.2 at
H(1 + 1e-2). This is the source of the floored n of -0.0966 in F_break and F_jump on 10-m nodes (Finding 1). It is a
defect of the floor with ONE band as much as with two; it is reported here because the brief asks for any place where
n < mu remains.

Also: at 2 sections the fine grid finds a band that `_floor_depth` (241 points) does not ('nostar', Q 50, H/hc 1.75,
B/b 50, L 100: least floored n 0.0717), so no floor is applied. Small.

## Finding 3 (step 2b): a real two-band failure of the flow solve, mode (c)

Command: `PYTHONPATH=src:tests python docs/analysis-two-bands/flow_cases.py uniform` (output `flow_cases_uniform_output.txt`).
Uniform in-bank supercritical flow, Q 100 m3/s, b 100 m (hc 0.4672 m), banks H a little above critical depth, a wide
valley; the suite's settings (`_energy_floor = 0.1`, `_friction_fit = 10/3`, `_outlet_fit = True`), two starts.
On 10-m nodes the solve from 1.3 times normal depth does not converge, exactly as with the fitted weight alone, while
the same flow between deep banks (H 30 m, the suite's U cases) converges from both starts with the floor. Pasted:

```
U2_Fr1.3_H1.5_B20 dx 10: uniform, Froude 1.3, H 1.500 hc, B 20 b; ref h/hc 0.840 to 0.840; H/hc 1.500; two minima of E in ref True
  floor+fit conv yN  a-b 1.08e-02  max 0.0000  far 0.0000  nsol -0.4438
  fit       conv yN  a-b 1.08e-02  max 0.0000  far 0.0000  nsol -0.4438
U2_Fr1.3_H64.2102_B3 dx 10: uniform, Froude 1.3, H 64.210 hc, B 3 b; ref h/hc 0.840 to 0.840; H/hc 64.210; two minima of E in ref False
  floor+fit conv yy  a-b 4.42e-11  max 0.0000  far 0.0000  nsol 0.1000
  fit       conv yN  a-b 1.08e-02  max 0.0000  far 0.0000  nsol -0.4438
```

nsol is n at the solved (normal) depth with the solver's own E: -0.4438 with the floor on, identical to the floor off,
i.e. the floor does nothing at the depth of the flow. On 10-m nodes the same fails for Froude 1.1, 1.3, 1.5, 2 with
(H/hc, B/b) = (1.5, 20), (1.5, 50), (1.75, 50), (1.3, 10), and for Froude 1.1 with (1.2, 5); all 24 converge on 30- and
100-m nodes. At Froude 2 with (1.5, 20) and (1.5, 50) nsol is 0.0998 (the normal depth lies below the untreated range)
and the start at 1.3 times normal depth, which lies inside it, still fails.

## Finding 4 (step 2b): failure modes (b) and (d), a correct answer in the stable middle band moved by the floor

Minimal reproduction: `PYTHONPATH=src:tests python docs/analysis-two-bands/repro_middle_band.py` (output
`repro_middle_band_output.txt`). Uniform slope of in-bank Froude 0.9, b 100 m, H 1.2 hc = 0.5607 m, B 5000 m, Q 100 m3/s,
level at base level 1.05 hc = 0.4906 m, 10-m nodes. Bands with raw n < 0.1: 0.2385-0.4750 and 0.5609-0.6136 m; h* 0.6144 m.
The reference (standard step on 1-m nodes without a critical-depth clamp, `gvf_check.ref_profile`; dE/dh > 0 at every
reference depth; 1 m vs 0.5 m differ by 1.9e-5) lies at 0.5009-0.5012 m, inside the stable middle band. Pasted:

```
       x      ref  floor+fit      fit    n_raw  n_floor    dE at ref
   19960   0.5012     0.4955   0.5012   0.1957   0.0908     -0.07680
   19970   0.5012     0.5138   0.5013   0.2730   0.0904     -0.07680
   19980   0.5012     0.4805   0.5009   0.1249   0.0964     -0.07680
   19990   0.5009     0.6541   0.5037   0.8362   0.8362     -0.07676
floor+fit nodes off the reference by more than 1 %: 4 of 2000; largest 0.3058
fit       nodes off the reference by more than 1 %: 0 of 2000; largest 0.0055
```

(b): at the reference depth, where raw n = 0.22 (stable), the floor lowers E by 0.0768 m. (d): the node next to base
level is 0.6541 m against 0.5009 m (relative error 0.306), with an oscillation over the next nodes up; without the floor
the error is 0.0055. Diagnosis: the floor's E_mu lies below the raw E through the whole middle band (Finding 1, B 300 m
case, and `middle_band_100_1.2_50_10_output.txt`: all 110 middle-band grid depths changed, by up to 0.0905 m). The
energy at base level is computed by `_boundary` through `_section` with arrays of length 1, so the floor's guard
`np.size(h) == self._n` leaves it raw; the outlet node, with its E lowered, must rise above h* (to 0.6541 m) before its
floored E meets the raw E of the level. Across 10, 30 and 100 m (`gvf_check.py`, output `gvf_check_output.txt`): all
four level cases (Froude 0.85 and 0.9; level 1.05 and 1.19 hc) give 0.17-0.31 relative error at 10 and 30 m with the
floor, 0.0012-0.0183 without it; at 100 m the section has no band and the two agree.

## Finding 5 (step 2b): mode (d) away from base level, at a change of slope inside the middle band

Command: `PYTHONPATH=src:tests python docs/analysis-two-bands/gvf_break.py` (output `gvf_break_output.txt`). Same section
as Finding 4, normal flow at base level, slope changes at 10 km between in-bank Froude 0.8, 0.85, 0.9 (all depths in the
middle band). On 10-m nodes the floor converges from both starts where the fitted weight alone does not (start 2), but
its largest error at the break is 0.0192-0.0531 against 0.0029-0.0088 for the fitted weight alone (start 1); on 30-m nodes
its error more than 500 m from the break is 0.0139-0.0182 where the fitted weight alone has 0.0000. Pasted, worst case:

```
Froude 0.8 then 0.9, dx 10: reference 0.5012 to 0.5422 m, dE/dh > 0 throughout True
  floor+fit conv yy  a-b 9.9e-12  max 0.0531  far 0.0000
  fit       conv yN  a-b 1.2e-01  max 0.0088  far 0.0000
  largest |h_floor+fit - h_fit| 0.0237 m
```

## Minimal reproductions

- Modes (a) and (c): `PYTHONPATH=src:tests python docs/analysis-two-bands/repro_uniform.py` (output `repro_uniform_output.txt`):
  ```
  H 0.7008 m, B 2000 m: normal depth 0.3922 m; bands n<0.1: 0.2388-0.4743, 0.7085-0.7523; h* 0.7542; floored n < 0 at: 0.3232-0.4562
    n at normal depth: floor off -0.4438, floor on -0.4438
    floor+fit: start 1 converged True, start 2 converged False, largest |h1 - h2| 1.076e-02 m
  H 30.0000 m, B 300 m: normal depth 0.3922 m; bands n<0.1: 0.2388-0.4743; h* 0.4756; floored n < 0 at: none
    n at normal depth: floor off -0.4438, floor on 0.1000
    floor+fit: start 1 converged True, start 2 converged True, largest |h1 - h2| 4.419e-11 m
  ```
- Modes (b) and (d): `repro_middle_band.py` (Finding 4).

## Diagnosis

`_floor_depth` finds one depth h*, the greatest crossing of n = mu, and `_section` takes min(E, E_mu) at every depth below
it. With two bands E_mu continues E down through the middle band with slope n = mu, while the raw E there has n > mu, so:
(1) where E_mu stays below E across the middle band, the floor replaces E in that stable band (mode b; 7.6 mm in the
suite's own F cases on 10-m nodes, up to 0.09 m at H 1.2 hc, B 50 b);
(2) where the raw E falls below E_mu inside the middle band, the min hands the raw E back from that crossing down through
the top of the lower band, which is left with raw n < 0 (mode a; up to -2.26). Which one happens is not a simple
threshold: in the static map (2) occurs at (H/hc, B/b) = (1.05, 2.25), (1.05, 2.5), (1.1, 2.5), (1.1, 3), (1.15, 5),
(1.2, 5), (1.3, 10), (1.3, 20), (1.5, 20), (1.5, 50), (1.75, 50) for some Q and L, and (1) at the other 88 two-band sections.
Supercritical flow sitting in that untreated range does not converge from a perturbed start on 10-m nodes (mode c);
subcritical flow in the middle band is solved with an E that is not the section's, and at base level, where `_boundary`
evaluates E through `_section` with arrays of length 1 that the floor's guard skips, the floored node E meets an unfloored
level (mode d, 0.306 relative error).
A separate defect, with one band as much as two (Finding 2 ii): where the bank height lies below h*, the 16-point Gauss
rule of the integral in E_mu straddles the non-smooth onset of floodplain flow, and n with the floored E swings from
-8.2 to +20.8 below the bank (exact integration gives 0.1000).

## Covered

- Step 1: the 7 F cases (all five flagged two_minima, plus F_break, F_jump) on 1,000, 100, 10 m.
- Static map: Q 50, 100, 400 m3/s; b 100 m; H/hc 0.6-3.0 (14 values); B/b 2-50 (8 values); L 10, 30, 100, 300, 1000 m;
  mu 0.1, fit 10/3. Two bands occur only at L 10 and 30 m.
- Flow solves (Q 100, b 100; dx 10, 30, 100): uniform in-bank Froude 1.1, 1.3, 1.5, 2 on five two-band geometries and a
  deep-bank control (72 solves x 2 settings); slope breaks 0.45/1.5 and 0.8/1.3 both ways on two geometries (48); imposed
  levels 1.2, 1.6, 2.0 hc at Froude 1.3, 1.5 (36); subcritical Froude 0.8, 0.85, 0.9 with normal outlet or levels 1.05,
  1.19 hc on H/hc 1.1 and 1.2, B 50 b (54); slope breaks inside the middle band (12).

## Not covered

- Flow solves at dx 1000 m (the static map shows no band there for these sections) and at Q other than 100 m3/s.
- Channel widths other than 100 m; floodplain relief (`_floodplain_relief` > 0); Debord interaction; mu other than 0.1.
- A mobile bed or changing widths (the floor's cache key is (Hp, b, mu) and omits Q, B and L; not exercised here).
- The reference of `mixed_regime_cases.reference` is not usable for two-minima sections with flow in the middle band: it
  clamps at the lower-E minimum and returns a non-uniform profile for a uniform case (`flow_cases_middle_output.txt`,
  M2_Fr0.85_levNone_H1.2_B50 at 100 m: both settings converge, error 0.2124). Mode (d) was measured against
  `gvf_check.ref_profile` instead, written here (standard step on 1-m nodes, no clamp; same section formulas as the solver).
- The "floored n < mu - 1e-3" counts of Finding 1 include shortfalls of about 0.002 at the bank kink; mode (a) is
  counted only where floored n < 0 or the raw E is used.
