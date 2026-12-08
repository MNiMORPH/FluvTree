# How the exchange coefficient and the narrowing coefficient relate

Status: **documentation of a relation that is a hypothesis, adopted by AW as the default** (2026-11-27; Sect. 3a). $\Xi$ is in the code (required input of
`EvolvingChannelSolver`); $k_n$ is designed and not yet built (step 3 of `DESIGN-evolving-channel.md`). Numbers here
are from `analysis-narrowing-vs-exchange/kn_xi.py` and `analysis-migration-field-data/xi_output.txt`.

## 1. The two coefficients

**Exchange coefficient $\Xi$** (Wickert et al., 2013, Eq. 29). The rate at which a channel sweeps sideways, as a
fraction of the downstream bed-material discharge per unit of channel cross section:

$$\dot\zeta = \frac{\Xi}{1-\lambda_p}\,\frac{q_s}{h}, \qquad q_s = \frac{Q_s}{b} .$$

**Narrowing coefficient $k_n$** (OTTAR). The rate at which bed load builds a bank, as a fraction of the sideways
grain flux that reaches it. For one bank,

$$\dot\delta = \frac{k_n}{1-\lambda_p}\,\frac{1}{H}\,\frac{\Delta q_s}{8}, \qquad
\Delta q_s = q_s(\tau_b) - q_s(\tau_\beta),$$

and for the channel, with two banks,

$$N_b = 2\,\dot\delta = \frac{k_n\,\Delta q_s}{4\,(1-\lambda_p)\,H} .$$

Both are dimensionless, both multiply a bed-material discharge per unit width, and both divide by a height over
which the deposit is built. They differ in which flux (all of it, or the part the bank zone does not carry), in
which height (flow depth $h$, or bank height $H$), and in a geometric factor.

## 2. Where the factor of 4 comes from

It is 8 divided by 2.

- **One quarter:** a bed-load grain moves sideways at about one quarter of its downstream speed (OTTAR's
  $u_{s,b}/v_{s,b} \approx 4$, after Lajeunesse et al., 2010).
- **One half:** at any moment half of the moving grains travel towards a given bank and half away from it.
- So the bed-material discharge per unit length directed at one bank is $\tfrac14 \cdot \tfrac12 = \tfrac18$ of the
  downstream discharge per unit width. OTTAR states it this way: its lateral flux "is one eighth of Equation 35 from
  Lajeunesse et al. (2010)".
- **Two banks:** each receives that eighth, and the width falls at the sum, which turns the 8 into a 4.

The net delivery to a bank is the eighth of what arrives from mid-channel less the eighth of what leaves the bank
zone, which is why the flux is the difference $\Delta q_s$. And $k_n$, between 0 and 1, is the fraction of that net
delivery that stays.

## 3. The relation

A channel that migrates at constant width builds one bank at the migration rate while the other retreats. If the
building is OTTAR's bed-load narrowing, $\dot\zeta = N_b / c$, and

$$\boxed{\;\Xi = \frac{k_n}{4c}\,\frac{\Delta q_s}{q_s}\,\frac{h}{H}\;}$$

- $c = 2$: the building bank receives its own eighth, as in OTTAR's straight channel. Then $\Xi = (k_n/8)\,(\Delta
  q_s/q_s)\,(h/H)$: the exchange coefficient is the eighth, times the fraction of it that the bank keeps.
- $c = 1$: all of the delivery goes to the building bank, as it might in a bend that steers the bed load inwards.
- $\Delta q_s/q_s$: 1 for a gravel channel near its threshold, where the bank zone carries nothing. For sand far above
  threshold it depends on the transport law: 0.366 for $q_s \propto \tau^{2.5}$ (Engelund and Hansen), 0.239 for
  $\tau^{1.5}$, and 0.115 in OTTAR's own Green River run (read by an agent from OTTAR's output; OTTAR caps the
  moving layer at one grain, which flattens the law).
- $h/H$: 1 at bankfull.

**A consequence: a ceiling on $\Xi$ for a single channel.** With $k_n \le 1$, a single-thread gravel channel at
bankfull has $\Xi \le 1/8 = 0.125$ ($c = 2$) or $1/4$ ($c = 1$). The sideways grain flux cannot build a bank faster.

What makes this a hypothesis: (1) that the building bank of a migrating channel is built by this process alone, with
no suspended load; (2) the value of $c$; (3) that $k_n$ calibrated with OTTAR's transport law carries over to
FluvTree's.

## 3a. In FluvTree: one coefficient by default (AW, 2026-11-27)

AW: "I like the idea of combining the definitions. Perhaps we can keep the possibility to have them be separate, but
when k_n is not defined, then it defaults to a function of Xi."

So when the width dynamics are built (step 3 of `DESIGN-evolving-channel.md`):

- `Xi` is required, as now.
- `k_n` is optional. **When it is not given, $k_n = 8\,\Xi$**, and the narrowing law becomes

$$\dot\delta = \frac{\Xi\,\Delta q_s}{(1-\lambda_p)\,H} \ \text{(one bank)}, \qquad
N_b = \frac{2\,\Xi\,\Delta q_s}{(1-\lambda_p)\,H} \ \text{(the channel)} .$$

  $\Xi$ is then the share of the downstream bed load that builds a bank, and for a gravel channel at bankfull the
  building bank advances at the migration rate $\dot\zeta$.
- When `k_n` is given, it is used as in Sect. 1 and the two are independent.

Proposals in this that are not AW's words, for him to accept or change:

1. The function is $k_n = 8\,\Xi$ ($c = 2$: each bank receives its own eighth). With $c = 1$ it would be
   $4\,\Xi$.
2. No cap. $\Xi > 1/8$ gives $k_n > 1$, outside OTTAR's stated range of 0 to 1. It is allowed, as the multi-thread
   case in which more than two banks build; at $\Xi = 1$ narrowing is fast, in keeping with GRLP's channel that is
   always at its equilibrium width.
3. The definition of $\Xi$ in the migration and exchange laws does not change (it stays that of Wickert et al.,
   2013, with $q_s$ and $h$). The alternative, to write migration with $\Delta q_s$ and $H$ as well, would draw the
   sand and gravel field values together (Chippewa 0.011, Powder 0.0228, against 0.00404 and 0.00835) and would
   change what $\Xi$ means for sand; held until the sand rows are better.

## 4. Against the numbers

$\Xi$ equivalent to OTTAR's calibrated $k_n$:

| | $k_n$ | $\Delta q_s/q_s$ | $\Xi$, $c = 1$ | $\Xi$, $c = 2$ |
|---|---|---|---|---|
| Green River, sand (the one case constrained by data) | 0.121 | 0.115 (OTTAR's run) | 0.00348 | 0.00174 |
| the same | 0.121 | 0.239 | 0.00724 | 0.00362 |
| the same | 0.121 | 0.366 | 0.0111 | 0.00554 |
| Diamond Fork, gravel (weakly constrained) | 3.99e-3 | 1 | 0.000997 | 0.000499 |
| OTTAR's gravel range | 3e-4 to 5e-3 | 1 | 7.5e-05 to 0.00125 | 3.75e-05 to 0.000625 |

$k_n$ equivalent to the field $\Xi$:

| | field $\Xi$ | $\Delta q_s/q_s$ | $k_n$, $c = 1$ | $k_n$, $c = 2$ |
|---|---|---|---|---|
| Chippewa, sand (order of magnitude) | 0.00404 | 0.366 | 0.0441 | 0.0883 |
| Powder, sand and gravel (formula bed load) | 0.00835 | 0.366 | 0.0912 | 0.182 |
| Tanana, braided to wandering | 0.0344 to 0.061 | 1 | 0.138 to 0.244 | 0.275 to 0.488 |
| Fraser 1952–84, sampled; budget | 0.0545; 0.062 | 1 | 0.218; 0.248 | 0.436; 0.496 |
| Fraser 1943–71 | 0.15 | 1 | 0.6 | 1.2 |
| Jamuna, braided sand (second-hand) | 0.0982 | 0.366 | 1.07 | 2.15 |

## 5. Reading (hypothesis)

- **Single-thread sand.** The Green River's $k_n$ is equivalent to $\Xi$ of 0.002 to 0.011; the Chippewa and the
  Powder give 0.004 and 0.008. They overlap. One coefficient is tenable.
- **Gravel, field.** The Tanana and the Fraser (1952–84) ask for $k_n$ of 0.14 to 0.5: a bank that keeps a seventh
  to a half of what reaches it. All sit under the ceiling of Sect. 3. The Fraser row for 1943–71 reaches or passes
  it, as does the Jamuna.
- **Gravel, OTTAR.** Its calibrated values are 30 to 2,000 times lower than those. They are weakly constrained and
  come from a small single-thread stream.
- **The laboratory.** $\Xi$ of 0.06 to 1.02 (Wickert et al., 2013, Table 2 as printed) runs well past the ceiling.
  Those channels are braided, and the measured rate counts every thread and its bars; the ceiling is for one channel
  with two banks.

So the working picture: $\Xi \approx k_n/8$ for one channel, with $k_n$ the fraction of the sideways grain flux
that a bank keeps, and multi-thread rivers exceeding it in proportion to how many banks and bars are building.

## 6. Not settled

- $c$, and whether a braided river is to be treated as several channels in this relation.
- Whether the field rows' reference flow for $b$ and $h$ (a choice in every row) is the one at which $\Delta q_s/q_s$
  and $h/H$ should be taken.
- Table 2 against Eq. 29 of the 2013 paper (a factor of 0.61 on the laboratory values).
- Which transport law defines $\Delta q_s$ when $k_n$ is built.
- Suspended-load narrowing, which supplied most of the simulated narrowing on two of OTTAR's rivers and has no
  counterpart in $\Xi$.
