# DESIGN (draft): channel width that widens and narrows at its own rates, after OTTAR

Status: **draft, 2026-11-26; nothing built.** The mathematics that the evolving-channel case of FluvTree would use,
with OTTAR as its source. Companion to `DESIGN-thalweg-and-floodplain.md` (Sect. 2d and 2e) and to the reading of
OTTAR in `analysis-ottar-reading/FINAL.md`.

Each expression is marked with where it comes from:

- **[OTTAR]** as written in the OTTAR manuscript (Wickert et al., "Alluvial river-channel width: transient
  adjustment and dynamic equilibrium", EGUsphere preprint, https://doi.org/10.5194/egusphere-2026-1018; line numbers
  are those of `transient_width.tex`);
- **[linearized]** derived here from the OTTAR expression, with the step shown;
- **[FluvTree]** a choice made for FluvTree, which OTTAR does not supply.

Symbols: $b$ channel width; $h$ flow depth; $H$ bank height (OTTAR's $h_\beta$); $S$ slope (the friction slope in
FluvTree); $\tau_b = \rho g h S$ bed stress; $\tau_\beta = \tau_b/(1+\varepsilon)$ bank stress; $\tau_c$ the
threshold stress of the banks; $\lambda_p$ porosity; $I$ intermittency; $\Delta t$ the time step.

## 1. OTTAR's laws

**Width changes by widening and narrowing together** [OTTAR, Eq. 2–4]:

$$\dot b = \dot b_w + \dot b_n, \qquad \dot b_w = 2\,\dot\varepsilon_y \ge 0, \qquad \dot b_n = -2\,\dot\delta_y \le 0 .$$

**Widening** is linear in the excess bank stress, and is the slower of a cohesive and a noncohesive law [OTTAR,
L599–608 and L669–680]. For flow within the banks ($h < H$):

$$\dot\varepsilon_{y,c} = k_d\,\frac{h}{H}\,(\tau_\beta - \tau_{c,c}), \qquad
\dot\varepsilon_{y,n} = 3.6\,k_E\,\frac{h}{H}\,(\tau^*_\beta - \tau^*_c)\,\frac{D}{\Delta t_m},$$

and zero at or below the threshold; for $h \ge H$ the factor $h/H$ is dropped.

**Narrowing by bed load** is the difference between the bed-material discharge per unit width in mid-channel and
at the bank, delivered to the bank and built up over the bank height [OTTAR, L1143]:

$$\dot\delta_{b,y} = \frac{k_n}{1-\lambda_p}\,\frac{1}{H}\,\big[q_{y}(\tau^*_b) - q_{y}(\tau^*_\beta)\big],
\qquad q_y = \tfrac18\,q_s ,$$

where $q_s$ is the downstream bed-material discharge per unit width and the eighth is one quarter (lateral against
downstream grain velocity) times one half (the grains moving bankward) [OTTAR, L1126]. It is zero when the bed is
below the threshold of motion.

**Narrowing by suspended load** is lateral eddy diffusion of sediment to the banks [OTTAR, L914–1036]:

$$\dot\delta_{s,y} = \frac{f_\varsigma}{1-\lambda_p}\,\frac{h \wedge H}{H}\,K_{E,y}\,\frac{\Delta c}{\Delta y},
\qquad K_{E,y} = 0.13\,u_* h, \qquad c \propto u_*^{3.5} .$$

It has no threshold: it falls smoothly with the shear velocity.

**Equilibrium** in OTTAR is the balance $\dot b_w = -\dot b_n$, which holds the bank stress a little above its
threshold.

## 2. Reduced forms

**Widening as a relaxation** [linearized]. At a fixed discharge the depth falls as the channel widens,
$h \propto b^{-m}$ ($m = 3/5$ for a wide channel with Manning resistance). Let $b_\mathrm{thr}$ be the threshold
width, at which $\tau_\beta = \tau_c$. Near it,

$$\tau_\beta - \tau_c \;\approx\; \frac{\mathrm d\tau_\beta}{\mathrm db}\,(b - b_\mathrm{thr})
\;=\; \frac{m\,\tau_c}{b_\mathrm{thr}}\,(b_\mathrm{thr} - b),$$

so that, for $b < b_\mathrm{thr}$,

$$\boxed{\;\dot b_w = \frac{b_\mathrm{thr} - b}{T_w}, \qquad
T_w = \frac{b_\mathrm{thr}\,H}{2\,m\,h\,U_w}\;}
\qquad
U_w = \begin{cases} k_d\,\tau_{c,c} & \text{cohesive banks}\\[2pt]
3.6\,k_E\,\tau^*_c\,D/\Delta t_m & \text{noncohesive banks,}\end{cases}$$

and $\dot b_w = 0$ for $b \ge b_\mathrm{thr}$. $U_w$ is a velocity: the rate at which a bank retreats under an
excess stress equal to its own threshold. The widening time depends on the bank height and on the banks' strength
and erodibility, and not on the sediment supply.

**Narrowing as a rate** [OTTAR, rearranged]. With two banks and the factor of one eighth,

$$\boxed{\;\dot b_n = -N, \qquad
N = N_b + N_s, \qquad
N_b = \frac{k_n\,\big[q_s(\tau_b) - q_s(\tau_\beta)\big]}{4\,(1-\lambda_p)\,H}\;}$$

and $N_s = 2\,\dot\delta_{s,y}$ from the suspended-load law above. $N$ does not depend on how far the channel is from
equilibrium. $N_b$ vanishes when the bed falls below the threshold of motion; $N_s$ does not.

**The two together** [linearized]:

$$\dot b = \frac{(b_\mathrm{thr} - b)^+}{T_w} - N .$$

- For $b < b_\mathrm{thr}$ this is a relaxation, with time $T_w$, towards
  $b_\mathrm{eq} = b_\mathrm{thr} - N\,T_w$: OTTAR's equilibrium, where widening balances narrowing, slightly narrower
  than the threshold channel.
- For $b > b_\mathrm{thr}$ the channel narrows at the rate $N$, reaches $b_\mathrm{thr}$ in the finite time
  $(b - b_\mathrm{thr})/N$, and then relaxes to $b_\mathrm{eq}$.
- A narrowing time, for comparison with the step: $T_n = b / N$. For bed load alone,
  $T_n = 4\,(1-\lambda_p)\,b\,H / (k_n\,\Delta q_s)$.

## 3. Their use in FluvTree

**Where.** In the evolving-channel case only (`DESIGN-thalweg-and-floodplain.md`), in every cell, inside the
channel-and-floodplain hydraulics. The equilibrium case (no backwater; GRLP and SRLP) is unchanged: there the width
is $b_\mathrm{thr}$ at every instant.

**The threshold width** [FluvTree]: $b_\mathrm{thr} = $ the closure's self-formed width for the cell's discharge
and *friction* slope, `closure.channel_width(Q, S_f)`. In a backwater the friction slope falls, so $b_\mathrm{thr}$
falls: the channel becomes wider than its threshold width, widening stops, and the cell is on the narrowing branch.

**The fluxes** [FluvTree]: $q_s$ is the closure's own transport rate per unit width, at the bed stress and at the
bank stress $\tau_b / (1+\varepsilon)$. OTTAR uses the bed-load relation of Lajeunesse et al. (2010) here; FluvTree
would use the closure's law (Wong and Parker for gravel, Engelund and Hansen for sand), so that the narrowing and
the long-profile transport rest on one law. A value of $k_n$ calibrated in OTTAR does not carry over unchanged.

**One formative discharge** [OTTAR's code, and FluvTree]: the rates act for the fraction $I$ of the time, so
$T_w \to T_w / I$ and $N \to I\,N$.

**The update over a time step** [FluvTree]. With $r = I\,\Delta t / T_w$, and all quantities at the new time level
(the width enters the Newton solve as a function of the cell's own depth):

$$b^{n+1} = \begin{cases}
\dfrac{b^n + r\,b_\mathrm{eq}}{1 + r} & b^n \le b_\mathrm{thr}\\[10pt]
\max\!\big(b^n - I\,N\,\Delta t,\; b_\mathrm{thr}\big) & b^n > b_\mathrm{thr} .
\end{cases}$$

**Limits.**

- $\Delta t \gg T_w$ and $N\,T_w \ll b_\mathrm{thr}$: $b \to b_\mathrm{thr}$. This is the threshold channel of
  Parker (1978) and of GRLP, recovered by the same formula with nothing switched.
- Backwater: $b > b_\mathrm{thr}$, the bed is below the threshold of motion, $N_b = 0$. The channel keeps its
  width, and its bed fills. With suspended load included, $N_s$ narrows it slowly.
- A channel too small for its flow ($b < b_\mathrm{thr}$): it widens over $T_w$, which is short for noncohesive
  gravel banks and can be decades for cohesive banks.

**The departure from bankfull** [FluvTree]: a cell on the widening branch is short of its equilibrium width by the
fraction $1/(1+r)$ of the gap, which can be reported for each cell.

**Bank height and thalweg** [FluvTree; OTTAR holds the bed fixed and has no rule]. The thalweg moves by
conservation of bed material on the whole cross-section, and the bank height is the valley floor less the thalweg
(`DESIGN-thalweg-and-floodplain.md`).

**The bank height must be free to change, or GRLP is not recovered** (AW's point, 2026-11-26, checked the same day).
In GRLP the hydraulic geometry evolves through the width and, implicitly, through the depth, `h = C / S`. A channel
whose bed is tied rigidly to its floodplain (a fixed bank height) cannot follow that depth. Measured with the frozen
channel of `CompoundChannelFlow` on the sand test river (Q = 12,000 m3/s, initial slope 1.5e-4, channel 2,429.7 m
wide and 4.895 m deep), run to steady state after a change of supply:

| supply | GRLP/SRLP steady slope | self-formed solver | frozen channel | self-formed channel at the GRLP slope |
|---|---|---|---|---|
| x 2 | 3.4461e-04 (2.297 S0) | 3.4461e-04 | 2.2831e-04 (1.522 S0) | 6,411.9 m wide, 2.131 m deep |
| x 0.5 | 6.5291e-05 (0.435 S0) | 6.5291e-05 | 1.0571e-04 (0.705 S0) | 920.7 m wide, 11.247 m deep |

The frozen channel carries its supply at the wrong slope, in bank at 0.882 of its bank height in the first case and
over bank at 1.066 in the second. So in the limit of fast adjustment both the width and the bank height must reach
their self-formed values. The thalweg then moves relative to the valley floor, by meters in these cases, and it does
so at little cost in sediment, because the channel's cross-section `b H` changes only as `S**(1/6)`: a channel that
deepens also narrows. What remains to be chosen is the rate at which the bank height follows, which OTTAR does not
give.

## 4. What is not settled

1. Values. $k_n$ is constrained by data in OTTAR only for the Green River (0.121, medium sand); gravel values are
   3e-4 to 5e-3 and weakly constrained. $U_w$ needs $k_d$ and $\tau_{c,c}$, or $k_E$, per river.
2. The noncohesive widening rate differs between OTTAR's code and its manuscript (the code's is 0.157 of the
   manuscript's at equal $k_E$; note of 2026-11-26 in the OTTAR paper folder). The calibrated $k_E$ belong to the
   code's form. FluvTree must say which form it uses.
3. Suspended-load narrowing needs a concentration and a grain size for the fines; it waits for them.
4. The linearization of the widening law holds near the threshold. Far below the threshold width OTTAR's full law
   widens faster than the relaxation does.
5. The exponent $m$ is 3/5 for a wide channel; with the hydraulic radius it is larger.
