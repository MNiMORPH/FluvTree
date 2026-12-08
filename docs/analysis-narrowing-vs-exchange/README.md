# Narrowing coefficient against the exchange coefficient, with the field values

Written 2026-11-27 in answer to AW: "With these field numbers in hand, how does your narrowing coefficient relate to
the transport/exchange coefficient?" Numbers are from `kn_xi.py` (output in `kn_xi_output.txt`). The field values of
Xi are those of `../analysis-migration-field-data/xi_output.txt` at commit faa128b.

The fuller account, with the origin of the factor of 4, the Fraser 1952–84 rows and the ceiling on Xi, is
`../NOTE-narrowing-and-exchange.md`; where the two differ, that note is the current one.

## The relation

From `DESIGN-channel-width-dynamics.md`: narrowing by bed load is $N_b = k_n\,\Delta q_s / [4(1-\lambda_p)H]$ (both
banks together), and migration is $\dot\zeta = \Xi\,q_s / [(1-\lambda_p)h]$. A channel that migrates at constant
width builds one bank at $\dot\zeta$. If that building is the narrowing process, $\dot\zeta = N_b / c$, with $c = 1$
if all of $N_b$ falls on the one building bank and $c = 2$ if a bank gets half. At bankfull ($h = H$):

$$\Xi = \frac{k_n}{4c}\,\frac{\Delta q_s}{q_s}, \qquad \frac{\Delta q_s}{q_s} = 1 - (1+\varepsilon)^{-p} .$$

For gravel near its threshold the bank carries nothing and the ratio is 1. For sand far above threshold with
$q_s \propto \tau^p$ it is 0.239 ($p = 1.5$) to 0.366 ($p = 2.5$), $\varepsilon = 0.2$.

This identification is a hypothesis, not a result. The choice of $c$ and the use of FluvTree's transport law in place
of OTTAR's lateral bed-load law are mine.

## What the numbers give ($c = 1$; halve Xi or double $k_n$ for $c = 2$)

| | $k_n$ | equivalent $\Xi$ |
|---|---|---|
| Green River, sand (OTTAR; the one case constrained by data) | 0.121 | 0.00724 to 0.0111 |
| Diamond Fork, gravel (OTTAR; weakly constrained) | 3.99e-3 | 0.000997 |
| OTTAR gravel range | 3e-4 to 5e-3 | 7.5e-05 to 0.00125 |

| | field $\Xi$ | equivalent $k_n$ |
|---|---|---|
| Powder, sand and gravel, meandering (formula bed load) | 0.00835 | 0.0912 |
| Chippewa, sand (order of magnitude) | 0.00404 | 0.0441 |
| Tanana, gravel and sand, braided to wandering | 0.0344 to 0.061 | 0.138 to 0.244 |
| Fraser, gravel, wandering | 0.15 | 0.6 |
| Jamuna, sand, braided (second-hand) | 0.0982 | 1.07 |

## Reading (hypothesis)

- Single-thread sand: the Green River's $k_n$ and the field $\Xi$ of the Powder and the Chippewa agree within a
  factor of about three. One coefficient is tenable there. Both field rows are weak.
- Gravel: OTTAR's $k_n$ is about 30 to 2,000 times below what the Tanana and the Fraser ask. OTTAR's gravel values are
  weakly constrained and come from a small single-thread stream; the field values come from multi-thread rivers, where
  the erosion counted includes bars and islands.
- Multi-thread rivers exchange about 4 to 40 times more per unit of bed load than the single-thread sand rivers.

This revises the negative result in `FRAME.md` ("one coefficient for narrowing and migration is not supported"),
which compared laboratory braided $\Xi$ with gravel $k_n$: with the field values it holds for gravel and not for sand.
