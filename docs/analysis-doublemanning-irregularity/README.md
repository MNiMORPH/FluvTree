# Floodplain and channel irregularities in a rating curve: the Minnesota River near Jordan (2026-11-29)

AW, 2026-11-29: "use the data from my double Manning paper to evaluate the importance of floodplain and channel
irregularities, and see if you can split channel and floodplain for the purposes of morphologic evolution, but
allow them to have irregularities necessary for continuous dispersal of sediment and to avoid these numerical
issues." And: "My worked examples are necessarily simplifying the problem. Look at the data and consider what the
rollover, which I gloss over, may look like."

**What exists.** `irregularity.py` (output `irregularity_output.txt`, figure `rollover.png`): the 1,118
stage-discharge measurements of the `doublemanning` package's example, fitted with the package's own function and
with the same function given relief on the floodplain and on the channel bed; and the rollover read off the data
with no model. The package's fit is reproduced first: n 0.0338, k_fp 138.3, P_fp 1.617, z_b 0.470 m, h_bank
5.796 m, RMSE 44.58 m3/s, against the manuscript's Table 2 (0.034, 138, 1.62, 0.47, 5.8, 44.6).

## Measured

**Relief as a fitted parameter.** Floodplain elevations spread evenly over h_bank ± s_f; channel-bed elevations
over z_b ± s_c.

| Fit | Model | s_f [m] | s_c [m] | h_bank [m] | P_fp | RMSE [m3/s] | rms ln(Q_obs/Q_model) | AIC against the sharp model |
|---|---|---|---|---|---|---|---|---|
| on Q | sharp bank top | | | 5.796 | 1.617 | 44.58 | 0.3240 | 0 |
| on Q | floodplain relief | 1.124 | | 6.537 | 1.127 | 44.27 | 0.3262 | -13.3 |
| on Q | bed relief | | 0.610 | 5.795 | 1.588 | 44.57 | 0.3397 | +1.8 |
| on Q | both | 1.116 | 0.426 | 6.516 | 1.127 | 44.27 | 0.3334 | -11.4 |
| on ln Q | sharp bank top | | | 5.532 | 1.901 | 44.93 | 0.3166 | 0 |
| on ln Q | floodplain relief | 1.141 | | 6.508 | 1.156 | 44.37 | 0.3165 | +1.6 |
| on ln Q | bed relief | | 0.000 | 5.532 | 1.898 | 44.91 | 0.3166 | +2.0 |
| on ln Q | both | 1.141 | 0.000 | 6.508 | 1.155 | 44.37 | 0.3165 | +3.6 |

Bootstrap of the model with both (200 resamples; 16th, 50th, 84th percentile): fit on Q, s_f 0.641, 1.009,
1.181 m and s_c 0.003, 0.346, 0.731 m; fit on ln Q, s_f 0.981, 1.166, 1.326 m and s_c 0.000, 0.000, 0.001 m.

**Residuals of the sharp model** (fit on ln Q) about its bank top, mean of ln(Q_obs/Q_model) with its standard
error: -0.046 ± 0.031 from 0.5 to 0.25 m below; -0.019 ± 0.030 in the last 0.25 m below; +0.038 ± 0.029 in the
first 0.25 m above; +0.061 ± 0.016 from 0.25 to 0.5 m above; -0.024 ± 0.022 from 0.5 to 1 m above. 140 of the
1,118 measurements are above that bank top.

**The rollover with no model.** Slope of ln Q against stage in 0.6-m windows: it falls from 2.67 per m at a stage
of 1.2 m to 0.27 ± 0.08 at 5.7 m, and above the bank top (stage 6.05 m in the sharp fit) it is 0.37, 0.32, 0.41,
0.46, 0.57 per m at 6.3 to 7.5 m, each ± 0.12 to 0.15. Weighted means: 0.389 ± 0.044 per m over windows centered
4.2 to 5.7 m, 0.431 ± 0.046 over 6.6 to 8.1 m. The sharp model's own slope steps from 0.271 to 0.323 per m at its
bank top and reaches 0.47 a meter above.

## Reading (hypotheses)

1. **The record does not resolve the shape of the rollover.** A sharp bank top at 5.5 to 5.8 m and a floodplain
   whose elevations spread over ± 1.1 m about a bank top at 6.5 m (± 17 % of the bank height) fit equally: the two
   differ by 0.0001 in the rms of ln Q, against a scatter of 0.32. The scatter of 87 years of measurements (the
   channel changes; rising and falling limbs differ) is ten times any signal of the rollover's shape. The fit on Q
   prefers the relief (AIC -13.3); the fit on ln Q does not (+1.6).
2. **What the data do say:** the transition is not abrupt in either description. In the sharp model the fit on
   ln Q takes P_fp = 1.90, above the 5/3 of a flat floodplain, which is a floodplain whose flooded width grows as
   the overbank depth to the 0.23; with relief, P_fp falls to 1.15 and the spread carries the gradual onset. The
   discharge runs 4 to 6 % above the sharp model in the first half meter over its bank top (3.8 standard errors in
   the bin from 0.25 to 0.5 m) and 2 to 5 % below it in the half meter under: the floodplain begins to carry water
   sooner than a single bank top allows.
3. **Relief of the channel bed does not show** (fit on ln Q: zero in 99 % of resamples).
4. **For FluvTree:** a floodplain relief of up to about 0.2 of the bank height is consistent with this record and
   is not demanded by it. Its hydraulic effect is a few percent of discharge near bankfull. So relief can be
   chosen for what it does to the dispersal of sediment and to the numerics, within that bound, without
   contradicting the one record that has enough overbank measurements.

## The split in the solver: a rectangular channel and a floodplain with relief

AW, 2026-11-29: "A rectangular channel below and a floodplain with variable relief seems a good possibility, and
allows us to keep the rectangular channel approximation." Built as a trial in `EvolvingChannelSolver`
(`_floodplain_relief`, off by default; the commit after f0ea04c): the two stores and the width law are unchanged;
the floodplain's elevations are spread evenly over the height s above and below the bank top; its area, its
conveyance (closed form) and its load (16-point quadrature) are those of bands each at its own depth. At s = 1e-9 m
the section is the flat one (friction slope to 2e-8, floodplain load to 1e-6).

**Runs** (`../analysis-gravel-threshold/relief_*.txt`; gravel test river, tapered transport, seed from Manning's n,
supply twice the initial channel's load, 1-yr steps halved on a failed solve, 240 s each, six together; bank top
initially 0.588 m above the channel bed at 1e-6 yr):

| Widening time | Relief s | Reached | Failed solves | Head channel at the end: width, bank height |
|---|---|---|---|---|
| 0.07 yr | 0 | 78.260 yr | 270 | |
| 0.07 yr | 0.03 m | 70.141 yr | 64 | |
| 0.07 yr | 0.05 m | 2,000 yr (186 s) | 23 | 114.46 m, 0.460 m |
| 0.07 yr | 0.08 m | 2,000 yr (96 s) | 0 | 104.20 m, 0.513 m |
| 0.07 yr | 0.10 m | 2,000 yr (135 s; 154 s in the first batch) | 32 | 94.99 m, 0.575 m |
| 0.07 yr | 0.12 m | 2,000 yr (85 s) | 0 | 83.89 m, 0.671 m |
| 0.07 yr | 0.15 m | 1,949.004 yr | 60 | 65.31 m, 0.909 m |
| 0.07 yr | 0.20 m | 32.289 yr | 86 | |
| 1e-6 yr | 0 | 980.344 yr | 50 | |
| 1e-6 yr | 0.10 m | 144.156 yr | 60 | |
| 1e-6 yr | 0.20 m | 13.594 yr | 49 | |

Conservation with relief (0.07 yr, s = 0.08 m, 300 steps of 1 yr, none failed): stored volume gained over the
supply less the outflow summed over the steps, 1.0000000414; worst single step 3.6e-7 of its own budget.

Reading (hypotheses): (1) with banks of a realistic speed, a relief of 0.05 to 0.15 m, 0.09 to 0.26 of the initial
bank height, lets the run through; that is the size the Jordan record allows (up to about 0.2). (2) The relief
is not only a numerical device: the channel at 2,000 yr is narrower and deeper the larger the relief (114 m to
65 m), so its size must be chosen on physical grounds. (3) Not explained: why 0.03 m is too little, why 0.2 m
fails (it is about the seed's depth, 0.2045 m, and the channels then become 26 m wide with banks 2.4 to 3.3 m
high), and why instant banks do worse with relief.

## Notes for the manuscript (found on the way; not acted on)

- The example file has 1,118 measurements; the manuscript says 1,131.
- RMSE over mean discharge is 0.205 with the mean of these data (217.7 m3/s); Table 2 has 0.30.
- A fit on ln Q moves the bank top from 5.80 to 5.53 m and P_fp from 1.62 to 1.90.

## Reproduce

`python irregularity.py` (reads `~/dataanalysis/doublemanning`, commit 065f6c9; the package's import of sklearn is
given a stand-in, since sklearn does not load in this Python).
