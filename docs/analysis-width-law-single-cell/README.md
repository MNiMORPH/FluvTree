# The width equation alone, on one cell (plan, stage 1, first trial)

2026-11-27. `width_law.py`, output in `width_law_output.txt`. Gravel test river at a fixed slope and normal flow,
the whole discharge in the channel, bank height equal to flow depth; only the width evolves. The setting is stated
at the top of the script. Numbers below are from the output file.

## Measured

1. **Widening alone relaxes to the closure's width at the predicted time.** E-folding times 99.296, 0.99296 and
   0.068352 yr against $T_w$ = 99.796, 0.99796 and 0.068697 yr; final width 0.999997 of the closure's.
2. **With the narrowing default $k_n = 8\,\Xi$ the equilibrium width depends strongly on $k_w$.**

   | $\Xi$ | $k_w$ = 1.142e-7 (1-yr widening time) | 1.659e-6 (noncohesive, $k_E$ = 3.4e-3) | 4.880e-4 (noncohesive, $k_E$ = 1) |
   |---|---|---|---|
   | 1 | no equilibrium above 0.1 m | no equilibrium above 0.1 m | 0.96642 |
   | 0.15 | no equilibrium above 0.1 m | 0.02523 | 0.99536 |
   | 0.0545 | no equilibrium above 0.1 m | 0.28142 | 0.99833 |
   | 0.0344 | no equilibrium above 0.1 m | 0.51080 | 0.99895 |
   | 0.004 | 0.25222 | 0.95987 | 0.99988 |

   (equilibrium width as a fraction of the closure's.) The first-order estimate $\dot\zeta/U_w$ of
   `analysis-width-equilibrium-offset/` holds only where it is small (0.00099397 predicted against 0.0010016), and
   is far too low elsewhere (0.29238 against 1.1399), because a narrower channel moves more bed load per unit width
   and so narrows faster.
3. **A gravel channel that is too wide for its bed to move keeps its width.** Started at 0.5, 1.1 and 1.3 times the
   closure's width it reaches the same equilibrium; started at 1.5 and 2.0 times (bed Shields stress 0.9409 and
   0.7917 of critical) it has not changed after 1,000 yr.

## Limits of the trial

The slope is fixed. In the full model a narrower channel carries more than its supply and lowers its slope, which
this trial cannot show. Flow is continuous (no intermittency). The bank height follows the depth.

## Reading (hypothesis, not tested)

In $\dot b = W - N$ the default $k_n = 8\,\Xi$ makes both banks build at the migration rate, and the only thing
that can balance it is widening by excess bank stress in a straight channel. A migrating river balances its
building bank with erosion of the opposite bank at a bend, which this one-dimensional law does not hold. If so, the
relation $\Xi = k_n/8$ may describe the building bank of a migrating channel and still be the wrong default for
the net change of width. Decision D3 of the plan; AW's to make.

## AW's reply, 2026-11-27, and what it changes

AW: "The diamond fork data do not constrain widening very well because that river was narrowing. So I would not take
that value actually as representative. I think the problem is not the formulation, but is actually just the value
being unrealistic." The middle column of the table above ($k_E$ = 3.4e-3) is therefore not evidence against the
default. With fast noncohesive widening the default holds the width within 0.5 % of the closure's at field values
of $\Xi$ (last column). The reading above stays a hypothesis without support from this trial; the default
$k_n = 8\,\Xi$ stands, and D3 returns to the end of stage 2. What remains true as a property of the law: the
width equilibrium sits near the closure's only when the bank retreat rate $U_w = k_w\tau_c$ is well above the
migration rate $\dot\zeta$ (the design's "check that ties the two"), so a user's $k_w$ and $\Xi$ must be
consistent with each other. No representative value of $k_E$ for noncohesive gravel is in hand.
