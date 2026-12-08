COMPLETE

# OTTAR reading: widening and narrowing rates

## Log of locations checked
- [read in full] /home/awickert/models/OTTAR/ottar/ottar.py (1220 lines). widen L328-371; widen_cohesive L375-392; widen_noncohesive L394-454; narrow_suspended_load L456-460; narrow_bed_load L462-502; compute__u_star__tau__K_Ey L504-514; narrow L516-555; sed_conc_diff__suspended_load L629-656; get_equilibriumWidth L295-326; dynamic_time_step L223-225 (a stub: `pass`); update__simple_time_step L705-731; FlowDepthDoubleManning L1122-1219.
- [read, L230-1900 + notation appendix] /home/awickert/Dropbox/Apps/Overleaf/Alluvial river-channel width: transient adjustment and dynamic equilibrium/transient_width.tex (2338 lines, mtime 2026-03-05). This is the current OTTAR manuscript (title L93; cites OTTAR as Wickert2026OTTAR L514; Copernicus class).
- Overleaf "Transient widening and d of straight river channels": only copernicus.bst + README; no manuscript (dead end).
- Overleaf "Self-formed gravel-bed channel ...": only AGU template files (dead end, to confirm).

## Findings so far (manuscript = Overleaf transient_width.tex; code = ottar.py)
- Widening cohesive: ms Eq. label eq:bank_erosion_rate__cohesive L599-608; code L380-392. Agree (code adds 2x, dt, intermittency).
- Widening noncohesive: ms eq:bank_erosion_rate__noncohesive L667-679, Delta t_m L661-663, explanatory form L689-693; code L433-449.
  DISAGREEMENT 1: code L433-435 `t_flight = 10.6 * (self.D / ( (self.rho_s - self.rho)/self.rho) * self.g )**.5` evaluates sqrt(D*g/R), not sqrt(D/(R g)) as ms L662.
  DISAGREEMENT 2: code divides noncohesive widening by (1 - porosity) (L442, L449); ms equation has no porosity.
- Narrowing suspended: ms eq:narrowing_sus_sed L921-924, K_Ey L1033-1036, conc L933-936, Delta c L968-980; code L456-460, L629-656.
- Narrowing bed load: ms eq:qsby+ L1084-1087, u_sb L1094-1099, c_sb L1103-1107, eq:qsby+_complete L1119-1125, eq:narrowing_bed_load L1142-1147; code L462-502.
- Double Manning: ms eq:DoubleManning L1304-1311, R_h L1313-1315; code L1155-1174.
- Table of calibrated values: ms Table t:rivers L1372-1423; Table t:typical_values L817-842.
- No explicit e-folding/response-time expression found in ms body (grep exponential|e-fold|time scale|lineariz: only prose at L1844-1852).
- [read] OTTAR README.md (param table L44-58 approx), examples/*.py, examples/MinnesotaJordan/config.yaml, standalone-widening-intuitive/*.py. git log: 228 commits, v0.7.0, tree clean.
- [read] Overleaf "OUTLINE: Transient widening ... detachment-limited banks"/main.tex (292 lines; identical to ChannelWidth/OverleafOUTLINE/main.tex, cmp). Only place the word "exponential" occurs: L289 "an excess-shear-stress argument, which produces an exponential decay towards a new steady state". No exponential EQUATION in it.
- [read L255-425] Overleaf "Transient widening ... cohesive banks (Copy with Flow Depth)"/transient_width.tex (722 lines, 2021): master widening eq (label eq:full, ~L318-330), steady state L410-416; "asymptotic" approach in words, no e-folding time.
- [read] ChannelWidth/Overleaf/template.tex (git: 2 commits 2021-01-11/12): same widening + steady-state eqs; no exponential.
- [read] ChannelWidth/DetachmentLimitedBanks_math_written_20200504.pdf (3 pp) and TransportLimitedBanks_math_written_20200504.pdf (4 pp), handwritten: p.3 of the latter says approach to new equilibrium width "I think asymptotically", integrates to a 2F1 hypergeometric, "b remains implicit". No exponential.
- Dead ends: Overleaf "Time-scales of channel and valley width response..." (template + 3-line note "FOR A LATER PAPER"), "Ray-isovel..." and "Width dynamics..." (templates, title TEXT), "Self-formed gravel-bed..." (AGU template only), "Transient widening and d of..." (no tex).
- [downloaded to preprint/, read via pdftotext] Published preprint: Wickert, Jones, Libby, Larson, Barnhart, Van Wyk de Vries, Schildgen, "Alluvial river-channel width: transient adjustment and dynamic equilibrium", EGUsphere [preprint], https://doi.org/10.5194/egusphere-2026-1018, received 23 Feb 2026, discussion started 6 Mar 2026, 52 pp. Landing page status: "closed (peer review stopped)"; RC1 and RC2 exist (NOT read). Equation/table numbers below are from this PDF; its text matches the Overleaf transient_width.tex (mtime 2026-03-05) wherever I compared (equations 1-32, Tables 1-2, quoted sentences).
- [read] ChannelWidth/Wickert2026-OTTAR-data-examples/{Minnesota/run.197,Cannon/run.360,Green/run.181,DiamondFork/run.1164}/{params.in,results.out,config.yaml,driver.py}: Dakota best fits; reproduce preprint Table 2.
- [read] ChannelWidth/Wickert2026-OTTAR-plots/gravel_2x_equilibrium_202212__with_cohesion.py; ChannelWidth/sand_2x_equilibrium_2026.py.
- [listed only, not extracted] ChannelWidth/dakota_OTTAR.zip (2024 Minnesota config + driver + dakota.in).
- NOT read: ChannelWidth/dakota_* working folders, AGU2021/AGU2022, DevonLibby thesis, github/river-channel-width (pre-OTTAR riverwidth.py), reviewer comments RC1/RC2. No response-to-reviewers file exists in ChannelWidth/.
- Computations (mine): timescales.py -> timescales_out.txt; step_response.py -> step_out.txt; check_formula.py (stdout in this session). All call OTTAR's own methods from /home/awickert/models/OTTAR (v0.7.0, tree clean).

# FINAL REPORT
(see the handback text; identical content is appended below)
# OTTAR: what sets the rates of channel widening and narrowing

Sources, with the labels used below:
- **PP** = published preprint: Wickert, Jones, Libby, Larson, Barnhart, Van Wyk de Vries, and Schildgen, "Alluvial river-channel width: transient adjustment and dynamic equilibrium", EGUsphere [preprint], https://doi.org/10.5194/egusphere-2026-1018, discussion started 6 March 2026, 52 pp. (status on the landing page: "closed (peer review stopped)"; RC1 and RC2 exist, not read). Copy: `<scratch>/preprint/egusphere-2026-1018.pdf`.
- **MS** = `/home/awickert/Dropbox/Apps/Overleaf/Alluvial river-channel width: transient adjustment and dynamic equilibrium/transient_width.tex` (2,338 lines, modified 2026-03-05). This is the OTTAR paper: same title as PP, cites OTTAR at L514, and PP equations 1–32 and Tables 1–2 match it. The other Overleaf folders are relatives or empty (see "Not found").
- **CODE** = `/home/awickert/models/OTTAR/ottar/ottar.py` (v0.7.0, 1,220 lines, tree clean).
- **MINE** = derived or computed by me in this session (scripts and outputs in `<scratch>`), using OTTAR's own methods.
- `<scratch>` = `/tmp/claude-1000/-home-awickert-models-FluvTree/3a19f76b-4432-4709-9390-40d67e5302d9/scratchpad/ottar_reading/`

Symbols (PP notation appendix, p. 38–39; MS L1941–2040): b width [m]; h flow depth [m]; h_β bank height [m]; τ_b = ρ g h S bed stress [Pa] (PP Eq. 7); τ_β = τ_b/(1+ε) bank stress, ε ≈ 0.2 (PP Eq. 6); τ_c,c cohesive critical stress [Pa]; τ* Shields stress, τ*_c critical (default 0.0495); k_d [m Pa⁻¹ s⁻¹]; k_E, k_n, f_ς dimensionless; D grain size [m]; λ_p porosity; K_E,y lateral eddy diffusivity [m² s⁻¹].

## 1. Widening laws

ḃ = ḃ_w + ḃ_n (PP Eq. 2); ḃ_w = 2 ε̇_y (Eq. 3); ε̇_y = ε̇_y,c ∧ ε̇_y,n, the slower of the two (Eq. 5; MS L451–455; CODE L353–368).

Cohesive (PP Eq. 9, p. 14; MS L599–608; CODE L380–392):

    ε̇_y,c = k_d (h/h_β)(τ_β − τ_c,c)   if h < h_β;    k_d (τ_β − τ_c,c) otherwise;   0 if τ_β ≤ τ_c,c

Noncohesive (PP Eq. 11–13, p. 15–16; MS L661–693; CODE L402–449):

    Δt_m = (10.6 ± 0.7) sqrt( D / {[(ρ_s−ρ)/ρ] g} )
    ε̇_y,n = 3.6 k_E (h/h_β)(τ*_β − τ*_c) D/Δt_m   if h < h_β;   without h/h_β otherwise
          = 0.34 k_E (h/h_β)(τ_β − τ_c,n)/sqrt(ρ(ρ_s−ρ) g D)

Both are linear in excess bank stress. The rate is set by the excess stress, the rate coefficient, and h/h_β (taller banks widen more slowly).

**Manuscript–code disagreements (not resolved here):**
(a) CODE L433–435, `t_flight = 10.6 * (self.D / ((self.rho_s - self.rho)/self.rho) * self.g)**.5`, evaluates sqrt(D·g/R), which is g = 9.807 times PP Eq. 11.
(b) CODE L442 and L449 divide noncohesive widening by (1 − porosity); PP Eq. 12 has no porosity. With (a), code rate = 0.157 × the PP rate at equal k_E (MINE, `timescales_out.txt`, last block). Calibrated k_E values belong to the code form.
(c) Porosity: CODE L143 `self.porosity = 0.35`; PP p. 39 (MS L1991) "λ_p Porosity (≈ 0.65)".
(d) Flow: CODE L1173 uses Q_ch = (b/n) R_h^(5/3) S^(1/2) with R_h = hb/(2h+b); PP Eq. 31–32 has n⁻¹ R_h^(2/3) S^(1/2) b h with R_h = bh/(b + 2(h∧h_β)).
(e) `dynamic_time_step` (CODE L223–225) is a stub (`pass`); `get_equilibriumWidth` (L295–326) is never called by `run`.

## 2. Narrowing laws

δ̇_y = δ̇_s,y + δ̇_b,y, a sum (PP Eq. 14); ḃ_n = −2 δ̇_y (Eq. 4).

Suspended load (PP Eq. 15–24, p. 17–20; MS L914–1036; CODE L456–460, L629–656): a concentration difference times a lateral eddy diffusivity.

    q̂_s,s,y = −K_E,y dc_s,s/dy;   δ̇_s,y = −[f_ς/(1−λ_p)] [(h∧h_β)/h_β] q̂_s,s,y
    c_s,s ∝ u_*^3.5;   Δy = h∧h_β;   K_E,y = 0.13 u_*b h
    code: ḃ_n,s = 2 f_ς (0.13 h u_*b)[u_*b^3.5 − u_*β^3.5] / [(1−λ_p) h_β]   (difference capped at its h = h_β value overbank)

The concentration is the bare u_*^3.5; its constant of proportionality is inside f_ς (PP p. 21; MS L1046: "f_ς may not be strictly bounded in the range (0,1]"). The rate ∝ h u_*b^4.5 has no threshold: it falls smoothly to zero with stress and is nonzero whenever water flows.

Bed load (PP Eq. 25–30, p. 21–23; MS L1074–1147; CODE L462–502):

    u_s,b/v_s,b ≈ 4;   q_s,b,y+ = v_s,b (c_s,b/2)(2/3)D
    u_s,b = 4.4 sqrt(R g D)(√τ* − √τ*_c + 0.025);   c_s,b = 3.6(τ* − τ*_c) ≤ 1
    q_s,b,y+ = 1.3 sqrt(R g D³)(τ* − τ*_c)(√τ* − √τ*_c + 0.025)
    δ̇_s,b,y = [k_n/(1−λ_p)] (1/h_β) [q_s,b,y+(τ*_b) − q_s,b,y−(τ*_β)]

"Equation 29 is one eighth of Equation 35 from Lajeunesse et al. (2010)" (PP p. 23; MS L1126). So bed-load narrowing is proportional to a bed-material discharge per unit width: the difference between the mid-channel and near-bank values, scaled by k_n. CODE L470–471 returns zero when τ*_b < τ*_c: the narrowing rate is exactly zero below the threshold of motion on the bed. k_n stands for the smoothed stress step, stable pockets, and vegetation (PP p. 23; MS L1151–1155: "0 ≤ k_n ≤ 1").

## 3. Equilibrium width

OTTAR's running equilibrium is a flux balance, ḃ_w = −ḃ_n, with no closed form in PP. PP p. 25–26 (MS L1352, L1363): "The equilibrium shear stress is slightly higher than this threshold because our flux-based theory must enable enough erosion to balance the lateral depositional flux"; "the equilibrium ratio of τ_β/τ_c is slightly greater than one". MINE: 1.052 for the schematic gravel run and 1.062 for Diamond Fork.

CODE L318–324 gives the noncohesive threshold width b_eq = 0.17 Q S^(7/6) / [g^(1/2) R^(5/3) (1+ε)^(5/3) τ*_c^(5/3) D^(1.5)], which is Parker's threshold channel (bank stress at threshold, bed stress = (1+ε) × threshold); L312–316 gives the cohesive analog, b_eq ∝ n Q S^(7/6) [ρ g/((1+ε)τ_c,c)]^(5/3). Neither is used in a run. For the schematic gravel case at Q = 12 m³/s (MINE): flux-balance b_eq = 8.40 m, threshold width from OTTAR's own flow relation 8.93 m, L320–324 formula 9.88 m.

## 4. Time scales

PP and MS contain **no** response-time or e-folding expression and no linearization. PP p. 35–36 (MS L1844–1852) speaks of "an empirical bank adjustment timescale" and "a width decay term parameterized by a distinct narrowing timescale", but no such parameter exists in the equations or the code. The only "exponential" in any draft is one sentence: `OUTLINE: Transient widening ... detachment-limited banks/main.tex` L289, "an excess-shear-stress argument, which produces an exponential decay towards a new steady state". The handwritten `TransportLimitedBanks_math_written_20200504.pdf` p. 3 says the approach is "I think asymptotically" and integrates the 3/2-power law to a ₂F₁ form with "b remains implicit". The 2021 draft (`...(Copy with Flow Depth)/transient_width.tex` L318–330, L410) has the master widening equation db/dt ∝ (Q/b)^(3/5)[k₂(Q/b)^(3/5) − τ_c] and an "asymptotic" steady state, no time constant.

**MINE (linearization about the threshold width b_thr at steady Q, m ≡ −d ln h/d ln b = 3/5 for a wide channel, = (3/5)(1+2h/b)+2h/b with OTTAR's R_h):**

    widening, cohesive:     db/dt ≈ (b_thr − b)/T_w,   T_w = b_thr h_β / (2 m k_d h τ_c,c)  ≈ 5 b h_β/(6 k_d h τ_c,c)
    widening, noncohesive:  T_w = b_thr h_β Δt_m / (7.2 m k_E h D τ*_c)   [code form: × g(1−λ_p)]
    narrowing, bed load:    db/dt = −k_n [q_sx(τ*_b) − q_sx(τ*_β)] / [4(1−λ_p) h_β],   q_sx ≡ u_s,b c_s,b (2/3)D
                            T_n ≡ b/|ḃ_n| = 4(1−λ_p) b h_β / (k_n Δq_sx)

Checks against OTTAR numerics (`check_formula.py`): cohesive 3.1772 yr analytic against 3.1771 yr numerical; noncohesive 0.01428 against 0.014279 yr; bed-load identity ratio 1.000000 (`step_out.txt`).

Widening is a true exponential relaxation only when one law acts up to its own threshold. Narrowing is not a relaxation: its rate does not vanish at b_eq, so the approach from above is at a nearly constant rate and ends in finite time.

## 5. Provisional T_n = b H/(k_n q_s) against OTTAR

Same form. With OTTAR's factors, T_n = 4(1−λ_p) b h_β/(k_n Δq_sx), so k_n(FluvTree) = k_n(OTTAR) (Δq_sx/q_s) / [4(1−λ_p)] = 0.385 k_n(OTTAR) Δq_sx/q_s for the code's λ_p = 0.35. The 4 is the factor 1/8 (one quarter lateral velocity, half the grains bankward) times 2 banks. Differences: (1) H is bank height h_β, not flow depth; (2) the flux is the difference between bed and near-bank transport, which equals the full bed value only where the bank is at or below threshold (gravel near equilibrium), and is a small fraction for sand far above threshold (Green River example: 4.35×10⁻⁶ of 3.78×10⁻⁵ m² s⁻¹, `step_out.txt`); (3) q_s is the Lajeunesse et al. form with the one-grain-layer cap, not Meyer-Peter–Müller; (4) OTTAR's rate is −b/T_n, not −(b − b_eq)/T_n; (5) suspended load is a second, parallel narrowing term with no counterpart in the provisional rule, and it supplied most of the simulated narrowing on the Cannon River and Diamond Fork.

## 6. Parameter values

| Case (source) | D [m] | S | h_β [m] | τ_c,c [Pa] | k_d [m/(Pa s)] | k_E | f_ς | k_n |
|---|---|---|---|---|---|---|---|---|
| Minnesota R. nr Jordan, sand, widening (PP Table 2 p. 52; MS L1385–1407; `Minnesota/run.197/params.in`) | 0.25e-3 | 1.0e-4 | 5.8 | 4.99 | 0.0101 | 3.66e-5 | 1e-10 | 3.88e-7 |
| Cannon R. at Welch, sand and gravel, widening (same; `Cannon/run.360`) | 9.6e-3 | 9.0e-4 | 2.1 | 13.73 | 1.00e-2 | 1.04e-3 | 0.032 | 3.22e-4 |
| Green R. at Fort Bottom, sand, narrowing (same; `Green/run.181`) | 0.3e-3 | 2.0e-4 | 2.3 | 3.01 | 0.872 | 7.35e-5 | 2.80e-3 | 0.121 |
| Diamond Fork ab. Motherlode, gravel, narrowing (same; `DiamondFork/run.1164`) | 27e-3 | 4.0e-3 | 0.55 | 1.03 | 0.13 | 3.40e-3 | 1.42e-2 | 3.99e-3 |
| Schematic gravel (PP Fig. 9 caption p. 25; MS L1353) | 0.06 | 1e-2 | 1 | 5 | 1e-3 | 8e-3 | 5e-3 | 5e-3 |
| Schematic panels (PP Fig. 8 caption; MS L1283–1287) | 6e-3 | 1e-3 | 1.2 | 1–2 | 1e-6 | 0.1 | 1 | 1e-3 |
| Literature and assumed ranges (PP Table 1 p. 16; MS L825–832) | – | – | – | 0–30 in situ; 0.5–10 lab | 1–200e-6 | >0–1 | >0–≈1 | >0–1 |
| OTTAR example, uncalibrated (`examples/MinnesotaJordan/config.yaml`) | 0.25e-3 | 1e-4 | 5.8 | 5 | 2e-6 | 0.4 | 1e-2 | 2e-5 |
| OTTAR example drivers, uncalibrated (`examples/driverMinnesotaRiverGravel.py` L23–25; `driverCimarronFlood.py` L26–28) | 0.04; – | 1e-3; 5e-4 | 6; 2 | 5; 0.1 | 2e-7; 4e-5 | – | 0; 0.1 | 0.2; 0 |

Calibration: Dakota EGO then NL2SOL on width RMSE (PP p. 27–28). Stated limits: Minnesota narrowing "may be unrealistic ... a poor constraint on channel-narrowing dynamics" (PP p. 29; MS L1531); Cannon narrowing "primarily through deposition of suspended sediment", bed load "negligible" (PP p. 30); Green "narrowing rate is set by accretion of bed material" (PP p. 31); Diamond Fork is "the lowest quality fit" (MS L1580). So k_n is constrained by data only for the Green River (0.121, medium sand); the gravel values (3.2×10⁻⁴ to 5×10⁻³) are weakly constrained or schematic. The calibrated k_d (0.01–0.87) are 50 to about 10⁶ times the Table 1 range; in all four calibrated runs the cohesive law limited none of the widening steps (MINE), so τ_c,c acts as the on-switch and k_E sets the rate, as PP p. 29–31 states.

## 7. Flow depth (`FlowDepthDoubleManning`, CODE L1122–1219; PP Eq. 31–32)

Root of (b/n_ch) R_h^(5/3) S^(1/2) + [h > h_β] k_fp (h − h_β)^P_fp − Q = 0, with R_h = hb/(2h+b) or h; parameters n_ch, k_fp, P_fp, stage offset, h_β, b, S. Normal flow at one fixed slope; the floodplain is an empirical power law fitted to a rating curve, with no geometry or separate roughness; bank height enters only as the depth at which the floodplain term switches on (the channel term keeps growing with full h above the banks) and as the h/h_β and 1/h_β factors of the width laws. Parameters are "assume[d] ... constant even as the channel width evolves" (MS L1316). No backwater, no energy equation.

## 8. Backwater, aggradation, coupling

"Backwater" does not occur in PP or MS. PP p. 6 (MS L344): "we hold bed elevation constant in our analyses and discussion here to focus on and isolate the question of transient channel width." PP p. 9 (MS L383): "Here, we do not address this coupling in order to develop the channel-width theory alone." PP p. 36 (MS L1856): "sediment transport is not explicitly simulated". Flow is steady and uniform (PP p. 13; MS L514). Draft only, commented out at MS L508: "The present theory can accommodate the changes in bank height that these would generate. To do so, however, requires coupling with modules to simulate channel scour and fill, long-profile evolution, and/or floodplain evolution." Stated future work: time-dependent vegetation and biofilm strength as "drop-in replacements for the current scalar parameters" (MS L1802); a Rouse profile for suspended load (MS L483).

## Decision A – the time scale

What the sources say: no formula. Qualitatively, the schematic run widens "over the course of several days" and narrows "more slowly" over hundreds of days (PP p. 25; MS L1361); the Green River loop becomes stationary "After 3–4 cycles" of a 31-year hydrograph (PP p. 33; MS L1645).

MINE, in OTTAR's terms:
- Widening e-folding: T_w = b h_β/(2 m k h Δτ-scale) as in item 4. Depends on b, h_β/h, the rate coefficient, and the critical stress; not on sediment supply. At threshold h = (1+ε)τ_c/(ρ g S) and b_thr ∝ Q S^(7/6), so T_w ∝ Q S^(13/6) h_β (or ∝ Q S^(7/6) if h_β scales with h).
- Narrowing time: T_n = 4(1−λ_p) b h_β/(k_n Δq_sx) for bed load, in parallel with (1−λ_p) b h_β/(2 f_ς K_E,y Δc) for suspended load. At equilibrium the stress is pinned near threshold, so the narrowing rate is independent of Q (2.978 m/yr at all three discharges for the Green River) and T_n ∝ b_eq h_β ∝ Q S^(7/6) h_β.
- As transport goes to zero: bed-load narrowing stops exactly at τ*_b = τ*_c, which for a gravel channel at steady Q is b > (1+ε)^(5/3) b_thr = 1.36 b_thr (wide-channel Manning); T_n → ∞. Suspended-load narrowing never stops but falls as h u_*^4.5.

Sizes (all MINE; inputs printed in `timescales_out.txt` and `step_out.txt`; reference discharges, the factor-of-2 step, and the 63.2 % criterion are my choices):

| River | mean b / mean gross narrowing rate, gauged hydrograph [yr] | mean b / mean gross widening rate [yr] | t63 after Q×0.5 [yr] | t63 after Q×2 [yr] | steady Q: b_eq/N [yr] (Q) |
|---|---|---|---|---|---|
| Minnesota | 3.5e7 (unconstrained) | 138 | none (no narrowing) | 171, not converged | 4.8e7 (Q99 = 1068) |
| Cannon | 57.6 | 34.7 | 224 (baseline still drifting) | 103 (same caveat) | 6.1 (Q99 = 184.6) |
| Green | 46.0 | 51.6 | 28.3 | 37.5 | 33.7 (mean Q = 154); 165 (Q99 = 793) |
| Diamond Fork | 11.9 | 20.8 | 3.96 | 1.00 | 0.17 (mean Q = 3.45); 0.73 (Q99 = 16.1) |
| Schematic gravel | – | – | – | – | 0.17–0.31 (Q = 10–20) |

## Decision B – should widening be non-instantaneous?

What the sources say: widening is tied to floods and narrowing to moderate flows (PP p. 5; MS L269); in the schematic gravel case widening takes days and narrowing takes longer (PP p. 25); the outline draft calls the transport-limited gravel rate "blazing-fast" ("12 mm/second! ... near-instantaneous adjustment", OUTLINE main.tex L68, L282–283) and says it does not match the Cannon River, which is why the cohesive rate limiter exists. The premise of PP's Minnesota and Cannon cases is widening that is still under way after decades.

MINE:
- Steady discharge, time from 0.5 to 0.95 b_eq against time from 2 to 1.05 b_eq: schematic gravel 6–14 d against 1.0–1.6 yr (ratio 44–61); Diamond Fork 30–97 d against 0.4–2.9 yr (5–11); Cannon 0.33–0.42 yr against 12–15 yr (36–37); Green 5.4–28 yr against 37–179 yr (6.5–6.7); Minnesota 8.2 yr against 5×10⁷ yr.
- Under the gauged hydrographs the asymmetry largely disappears, because widening acts on 1–18 % of days (Minnesota 6.3 %, Cannon 1.7 %, Green 18 %, Diamond Fork 1.1 %) while narrowing acts on nearly all. Ratio of widening to narrowing turnover time: Cannon 0.60, Green 1.12, Diamond Fork 1.75. Step response: Green 37.5 yr to widen against 28.3 yr to narrow; Diamond Fork 1.0 against 4.0 yr.
- My conclusion: instantaneous widening is acceptable at 1–100-year steps only for noncohesive gravel with low banks (Diamond Fork, schematic gravel: about a year or less). It is a poor approximation for the three rivers whose widening starts at a cohesive threshold reached only in floods and then proceeds at a small k_E: decades for the Green, a century or more for the Cannon and Minnesota. Those times are comparable to or longer than the narrowing time and longer than a 1–10-year step.

## Is db/dt = (b_eq − b)/T a faithful reduction?

For widening under a single law, yes: OTTAR linearizes to exactly that form with T_w above. For narrowing, only loosely: OTTAR gives a rate, db/dt = −k_n Δq_sx/[4(1−λ_p)h_β] plus the suspended term, that is set by transport and bank height and does not scale with b − b_eq. A faithful narrowing rule is that rate applied while b > b_eq, which is the provisional T_n used as b/T_n with k_n(FluvTree) = 0.385 k_n(OTTAR) Δq_sx/q_s. From the sources, k_n(OTTAR) is 0.12 where data constrain it (Green River sand) and 3×10⁻⁴ to 5×10⁻³ for gravel, weakly constrained; the stated bound is 0 ≤ k_n ≤ 1.

## Not found or not verified

- No explicit exponential-approach equation in any draft on disk; only the OUTLINE L289 sentence. Overleaf version history and Google Docs were not accessible. The two Overleaf git folders under `ChannelWidth/` hold two commits each (January 2021).
- No response-to-reviewers file in `ChannelWidth/`; RC1 and RC2 on EGUsphere not read.
- Empty or template-only Overleaf folders: "Transient widening and d of straight river channels", "Self-formed gravel-bed channel equilibrium width...", "Ray-isovel...", "Width dynamics in bedrock and alluvial channels"; "Time-scales of channel and valley width response..." holds only a three-line note ("FOR A LATER PAPER").
- Not read: `dakota_*` working folders, `dakota_OTTAR.zip` contents (listed only), AGU folders, Libby thesis, pre-OTTAR `github/river-channel-width/riverwidth.py`.
- Lajeunesse et al. (2010) Eq. 35 itself was not opened; "one eighth" is PP's statement.
- The step-response spin-up did not reach a stationary width for the Minnesota (no narrowing) or the Cannon (still rising after 251 yr), so their t63 values are not equilibrium-to-equilibrium.
- Scalings with Q and S are algebra from OTTAR's threshold relations, checked only through b_eq ∝ Q in the Green River outputs.

---

**Summary.** OTTAR widens a channel at a rate linear in the excess bank stress, the slower of a cohesive law (k_d) and a noncohesive law (k_E), and narrows it by the sum of a suspended-load diffusion term (f_ς) and a bed-load term (k_n) that is proportional to the difference in bed-material discharge per unit width between mid-channel and bank, divided by bank height. Neither the preprint nor any draft gives a response time; linearizing gives an exponential widening time T_w = b h_β/(2 m k h τ_c) and a narrowing time T_n = 4(1−λ_p) b h_β/(k_n Δq_s), which has the form of the provisional FluvTree rule with a coefficient of 0.385 k_n times the flux ratio. Narrowing is a transport-set rate and not a relaxation, and it stops when the bed drops below the threshold of motion. With the calibrated values and real hydrographs, widening takes about a year for Diamond Fork but decades to more than a century for the Green, Cannon, and Minnesota Rivers, so instantaneous widening holds only for noncohesive gravel banks. The code and preprint disagree on the noncohesive widening rate by a factor of 0.157 and on porosity (0.35 against 0.65).
