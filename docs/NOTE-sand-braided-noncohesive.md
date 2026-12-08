# Note: the noncohesive sand-bed braided river, and why "sand vs gravel" is a false dichotomy

Status: **idea for Andy, not built** (branch `design/master-equation-capped-width`, 2026-11-25). Companion to
`DESIGN-master-equation-capped-width.md`. Evidence: MississippiTerraces repo, branch `data-corrections`,
`paleoflow/compilations/sand_braided_bank_stress/REPORT.md` (20 sources, access-labeled).

## The point

The closures already say their names are "not a grain-size switch": `GravelClosure` means noncohesive,
grain-threshold banks with no form drag; `SandClosure` means cohesive banks with form drag. The sand-bed *braided*
river shows the two discriminators are really one continuous control, **how strong the banks are relative to the bed
sediment**, plus a second one, **how much of the load is suspended**:

- Noncohesive sand moving as bedload behaves like gravel. Flume channels and braid threads in loose sand put the
  bank at the grain threshold and the center at 1.2-1.5x it (Wolman & Brush 1961; Reitz et al. 2014; Parker 1978
  Part 2's eps = 0.2) -- exactly the GRLP threshold picture, at sand grain size.
- Natural sand rivers, braided ones included, run 20-60x above the sand threshold (bankfull Shields about 1-4; Kosi
  braided threads 1.27-4.07, recomputed from Gaurav et al. 2015). Two causes are proposed: suspended sand diffusing
  to and continually rebuilding eroding banks (Parker 1978 Part 1; Ikeda & Izumi 1991), and bank toes strengthened
  by mud, roots or frost (Dunne & Jerolmack 2018, 2020; Phillips et al. 2022). Dunne & Jerolmack 2020: assuming
  pure sand-threshold banks predicts braiding for 264 of 305 fine-grained rivers.
- So a river's place on the "gravel-like" to "sand-like" axis is set by the ratio of bank strength to bed-grain
  threshold (with suspension shifting the effective bank stress upward), not by D. Gravel rivers sit near ratio 1
  because little gravel is suspended or reaches the banks (Andy, 2026-11-25); sand rivers can sit near 1 (unvegetated,
  bedload-dominated, braided) or far above it (suspension, cohesion, vegetation).

## What it means for FluvTree

- `SandClosure` already accepts any `tau_crit_bank`. Set to the grain threshold (`tau_star_c (rho_s - rho) g D`) it
  is a noncohesive sand river with GRLP-style threshold banks and Engelund-Hansen transport (verified to 1e-16
  against an independent calculation). Set to 3-10 Pa it is the cohesive-toe case; an order-1 bankfull Shields
  number is the empirical field case. These are one closure with one parameter, not three river types.
- A cleaner parameterization might be a **bank-strength ratio** `r = tau_bank / tau_c(D)` (1 for loose grains,
  >1 for suspension-maintained, cohesive or vegetated banks), with the transport law chosen separately (Wong &
  Parker bedload, Engelund-Hansen total load). Gravel/sand then become presets, not types.
- Consequence to keep in view: with `r` near 1 and sand, the threshold width is enormous (tens of km at 1000 m3/s,
  0.5 mm, S 2.7e-4) and depths are 0.1-0.7 m, so the wall-bound regime of the master equation is the normal state
  of an unvegetated sand braidplain in a valley. Raising `r` (vegetation, fines) narrows the channel and raises sand
  capacity about 15x at the same Q and S (20 Pa banks) -- bank strengthening as an incision driver.
- Threshold theory predicts *thread* width; a braidplain's active width is larger (Métivier et al. 2017: braiding at
  about 1.7x the threshold width). A braided preset may need a braiding index or a braidplain-width closure.

## Open questions for Andy

- Rename/re-document the closures around `(bank-strength ratio, transport law)` rather than "gravel"/"sand"?
- Should the docstring of `SandClosure` say explicitly that a grain-threshold `tau_crit_bank` gives the noncohesive
  sand (braided) case?
- Braidplain width: braiding index, or let the wall cap handle it?
