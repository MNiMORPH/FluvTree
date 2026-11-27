# The widening coefficient

Status: **documentation of a parameter that is designed and not yet in the code** (2026-11-27). It enters with the
width dynamics, step 3 of `DESIGN-evolving-channel.md`. Until then the evolving channel holds its width at the
threshold value.

AW's name for it, 2026-11-27: the *widening coefficient*, so that it is not confused with migration, "though in some
way, these really should be related" (Sect. 5).

## 1. What it is

The rate at which a channel bank retreats, per unit of stress on the bank in excess of the bank's threshold:

$$E = k_w\,(\tau_\beta - \tau_c)^+\,\frac{h \wedge H}{H}, \qquad [k_w] = \mathrm{m\,s^{-1}\,Pa^{-1}} .$$

- $E$ [m/s]: retreat of one bank. The channel widens at $2E$.
- $\tau_\beta = \tau_b / (1 + \varepsilon)$: the stress on the bank, from the bed stress that the hydraulics give
  ($\varepsilon \approx 0.2$).
- $\tau_c$: the threshold stress of the bank, which the closure already holds. For the sand closure it is the
  critical bank stress given as an input; for the gravel closure it is $\tau^*_c\,(\rho_s - \rho)\,g\,D$.
- $(h \wedge H)/H$: a bank taller than the flow is deep retreats more slowly, in proportion.

It widens a channel that is too narrow for its flow. It does nothing to a channel at or wider than its threshold
width, where the bank stress is at or below $\tau_c$.

## 2. Where it comes from

OTTAR (Wickert et al., "Alluvial river-channel width: transient adjustment and dynamic equilibrium", EGUsphere
preprint, https://doi.org/10.5194/egusphere-2026-1018) has two widening laws, both linear in the excess bank stress,
and takes the slower:

- **cohesive banks:** $E = k_d\,(h/H)\,(\tau_\beta - \tau_{c,c})$. Here $k_w = k_d$.
- **noncohesive banks:** $E = 3.6\,k_E\,(h/H)\,(\tau^*_\beta - \tau^*_c)\,D/\Delta t_m$, which the manuscript also writes
  as $E = 0.34\,k_E\,(h/H)\,(\tau_\beta - \tau_{c,n})/\sqrt{\rho(\rho_s - \rho)\,g\,D}$. Here
  $k_w = 0.34\,k_E/\sqrt{\rho(\rho_s - \rho)\,g\,D}$, with $k_E$ a dimensionless efficiency between 0 and 1.

So one coefficient serves both kinds of bank. For noncohesive banks a user may give $k_E$ and let the closure
convert it.

**A caution.** OTTAR's code and manuscript differ in the noncohesive law: the code's rate is 0.157 of the
manuscript's at equal $k_E$ (note of 2026-11-26 in the OTTAR paper folder). The values of $k_E$ calibrated in OTTAR
belong to the code's form. The conversion above is the manuscript's. FluvTree must say which it follows when this
is built.

## 3. What it controls: the widening time

At a fixed discharge the depth falls as the channel widens, $h \propto b^{-m}$ ($m = 3/5$ for a wide channel with
Manning resistance). Near the threshold width $b_\mathrm{thr}$ the widening law becomes a relaxation,

$$\frac{\mathrm db}{\mathrm dt} = \frac{b_\mathrm{thr} - b}{T_w}, \qquad
T_w = \frac{b_\mathrm{thr}\,H}{2\,m\,h\,k_w\,\tau_c},$$

and with one formative discharge acting for a fraction $I$ of the time, the time is $T_w / I$. The widening time
depends on the banks (their height, threshold and erodibility) and not on the sediment supply.

## 4. Choosing a value

**From a widening time.** $k_w = b\,H / (2\,m\,h\,\tau_c\,T_w)$. For the two test rivers of this branch, at bankfull
($h = H$), computed 2026-11-27:

| | gravel (b = 103.7 m, $\tau_c$ = 24.02 Pa) | sand (b = 2,429.7 m, $\tau_c$ = 6 Pa) |
|---|---|---|
| $k_w$ for $T_w$ = 1 yr | 1.142e-7 m/(Pa s) | 1.071e-5 m/(Pa s) |
| $k_w$ for $T_w$ = 100 yr | 1.142e-9 m/(Pa s) | 1.071e-7 m/(Pa s) |

**From the banks.** For noncohesive gravel banks even a small efficiency widens quickly: on the gravel test river
$k_E = 1$ gives $k_w$ = 4.880e-4 m/(Pa s) and $T_w$ = 0.000234 yr, and $k_E = 3.4\times10^{-3}$ (OTTAR's value for
Diamond Fork) gives 1.659e-6 m/(Pa s) and 0.0688 yr (manuscript form). AW, 2026-11-27: Diamond Fork was
narrowing, so its data constrain widening poorly and this value is not representative. For cohesive banks, on the sand test river,
$k_w$ of 1e-6, 2e-4 and 1e-2 m/(Pa s) give $T_w$ of 10.7, 0.0536 and 0.00107 yr.

**What OTTAR found**, as read by an agent (`analysis-ottar-reading/FINAL.md`; not checked again): a literature range
for $k_d$ of 1e-6 to 2e-4 m/(Pa s) (its Table 1), and calibrated values of 0.01 to 0.87, in runs where the cohesive
law limited none of the widening and so was not constrained. Widening took days for a schematic gravel channel, 30
to 97 days for Diamond Fork, 0.33 to 0.42 yr for the Cannon River and 5.4 to 28 yr for the Green River at steady
discharge; under the gauged hydrographs, where the threshold is exceeded on 1 to 18 % of days, the response to a
doubling of discharge took 37.5 yr for the Green River and a century or more for the Cannon and Minnesota Rivers.

So widening is close to instantaneous at the time steps of a long-profile model only for noncohesive gravel banks.

## 5. Its relation to migration

The widening coefficient does **not** set the migration rate. A straight channel in a one-dimensional model has no
outer bank; the widening law only answers a channel that is too narrow. Migration is set by the exchange
coefficient $\Xi$ of Wickert et al. (2013), $\dot\zeta = \Xi\,Q_s / ((1-\lambda_p)\,b\,h)$ (times the intermittency),
which is what moves sediment between channel and floodplain in `DESIGN-evolving-channel.md`.

They are related all the same. A migrating channel erodes one bank and builds the other: the widening coefficient
says how readily the eroding bank gives way, and $\Xi$ how much sediment there is to build the other. The slower of
the two limits a real river. A check that ties them, with no further input: a bank that retreats at the migration
rate needs an excess stress of $\dot\zeta / k_w$. If that is far above the bank's threshold $\tau_c$, the banks
could not erode as fast as $\Xi$ asks, and one of the two values is not right for the river.

Whether the two should be tied more closely waits on field data for $\Xi$ (rivers with both a bed-load discharge
and a migration rate; being gathered in `analysis-migration-field-data/`).

The field data are now in, and the coefficient that $\Xi$ relates to most directly is the narrowing coefficient,
not this one: see `NOTE-narrowing-and-exchange.md`.

## 6. Not settled

- Which form of the noncohesive law (Sect. 2).
- Whether widening is taken as instantaneous by default for noncohesive banks.
- The narrowing coefficient $k_n$ is a separate parameter (`DESIGN-channel-width-dynamics.md`, Sect. 2), constrained
  by data in OTTAR only for the Green River.
