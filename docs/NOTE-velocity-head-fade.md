# NOTE: the fading of the velocity head towards critical flow, and where it comes from

Written 2026-12-03 at AW's request ("Ensure that its provenance is recorded").
Status: REMOVED from `EvolvingChannelSolver` on 2026-12-04 (AW's decision;
last commit with it: a308133). The floor on the step's stability quantity,
`_energy_floor = mu` (last section; `note-stability-limit/`), replaced it.
This note is the record of the removed option `_inertia_fade` and of the
derivation that led to the floor.

## The function

In `_section` (`src/fluvtree/solvers/evolving_channel.py`), with
`_inertia_fade = (m, F_T)`:

    head = alpha u^2 / (2 g)
    Fr^2 = 2 head / h            (so Fr^2 = alpha u^2 / (g h))
    sigma = 1 - (Fr / F_T)^m     for Fr <= F_T
    sigma = 0                    for Fr >  F_T
    E = h + sigma head

`h` is the depth over the thalweg, `u` the mean velocity of the whole section,
`alpha` the velocity-distribution coefficient of the divided channel.

## Source

- **The factor sigma** is the factor of the local partial inertia (LPI)
  technique. Read by me on 2026-12-03 in the HEC-RAS 5.0 User's Manual,
  Chapter 16 ("Advanced Features for Unsteady Flow Routing", "Mixed Flow
  Regime"), Eq. 16-1 and the two lines under it; local copy
  `~/models/HEC-RAS/docs/HEC-RAS_5.0_Users_Manual.txt`, lines 22705 to 22790.
  The manual's statement: the method "applies a reduction factor to the two
  inertia terms in the momentum equation as the Froude number goes towards a
  user entered Froude Number Threshold", with
  sigma = 1.0 - (Fr / F_T)^m (Fr <= F_T; m >= 1) and sigma = 0 (Fr > F_T).
- **Its defaults there:** F_T = 0.8, m = 4. Ranges it gives: F_T from 0 to 2;
  m from 1 to 128, "a practical upper limit would be 32". Its statement of the
  trade: raising either "decrease[s] stability but increase[s] accuracy". At
  F_T = 0 "in affect you have a Diffusion Wave routing scheme".
- **The original paper,** as the manual's reference list gives it (line 36635):
  Fread, D.L., Ming Jin and Janice M. Lewis, 1996. An LPI Numerical Solution
  for Unsteady Mixed Flow Simulation, North American Water Congress, Anaheim
  ("Anehiem" there), CA, June 22-28, 1996, American Society of Civil Engineers. (The manual's
  running text cites it as "Fread, 1986" in Chapter 16 and "Fread, 1996"
  elsewhere.) **I have not read this paper.** It is not in
  `~/Dropbox/references` (searched for "fread" and "jin"). Everything said
  here about the technique rests on the HEC-RAS manual.

## What is mine and not the source's

1. **Where sigma multiplies.** The source multiplies the two inertia terms of
   the unsteady momentum equation. Here sigma multiplies the velocity head in
   the specific energy of the steady energy equation. The reason: the solver's
   energy equation is a difference of a function of the section alone, E, and
   this keeps it one. The two are not the same equation: in steady flow the
   source's form is sigma d(beta Q^2 / A)/dx, and
   d(sigma head)/dx = sigma d(head)/dx + head d(sigma)/dx has a second term.
2. **alpha inside the Froude number.** Here Fr^2 = alpha u^2 / (g h), with the
   depth over the thalweg. The manual does not say how its Froude number is
   formed.
3. **The values tried:** (m, F_T) = (10, 1), (4, 1), (4, 0.8). The last is the
   HEC-RAS default pair. None is chosen.

## What it does to the equation (derived here, 2026-12-03)

For a rectangular channel in bank with alpha = 1, writing F = Fr^2 and
k = m/2 + 1:

    dE/dh = 1 - F + (3k - 1)/2 * F^k / F_T^m     (Fr <= F_T)
    dE/dh = 1                                    (Fr >  F_T)

Without the fading dE/dh = 1 - F, which is zero at critical flow and negative
above it; that zero is where the energy equation stops determining the depth.
With it, the least value over all Froude numbers (computed 2026-12-03 on
200,001 points):

| m | F_T | least dE/dh | at Fr | dE/dh just below F_T |
|---|---|---|---|---|
| 10 | 1.0 | 0.6204 | 0.6749 | 8.5000 |
| 4 | 1.0 | 0.8075 | 0.5373 | 4.0000 |
| 4 | 0.8 | 0.8768 | 0.4298 | 2.9200 |
| 2 | 1.0 | 0.9000 | 0.4472 | 2.5000 |

- Above F_T the energy equation is the diffusive wave: the friction slope
  equals the slope of the water surface. On a uniform reach its solution is
  normal flow at any Froude number.
- It holds no hydraulic jump. Where one belongs the solution is a ramp.
- **E is continuous at Fr = F_T but dE/dh is not** (the last column against 1).
  The Jacobian therefore has a step there. Not yet examined: whether Newton
  notices. A form with a continuous derivative would be a further departure
  from the source and is not built.

## What is measured

`docs/analysis-partial-inertia/README.md` is the record; the fixed-bed tables
are `fixed_bed_table*.txt` there, made by `fixed_bed.py`.

- Fixed bed, flow alone, default friction weight: 11 of 18 solves converge
  without it, 54 of 54 with it; depths within 0.0014 of the reference depth
  more than 500 m from a break or jump on 10-m nodes.
- It does not repair the errors on cells much longer than the backwater
  length; those belong to the averaging of the friction slope.
- On the gravel fill case it does not lower the count of failed solves.
- Not yet done: a comparison with a transcritical solver (MASCARET).

## Where the fading is needed: a derivation (2026-12-03, at AW's request)

AW asked whether the backwater length, against the cell length, can say
beforehand whether the fading is needed. It can.

**The step.** Between an upper node u and a lower node d a distance L apart,
with the weight psi on the upper node's friction slope:

    G = z_u + E(h_u) - z_d - E(h_d) - L [psi S(h_u) + (1 - psi) S(h_d)] = 0 .

The flow solve finds each depth from the one below it, from the outlet up.
Linearize about a uniform state, with e = dE/dh and s = -dS/dh > 0. A
departure delta of the depth passes from d to u as

    delta_u / delta_d = A = [e - (1 - psi) L s] / [e + psi L s] = 1 - r' / (e + psi r') ,   r' = L s .

**The condition.** The solve is well posed where a departure is damped from
node to node, |A| < 1: 0 < r' / (e + psi r') < 2, that is

    e > -r' (psi - 1/2) .

For psi = 1/2 (the mean of two friction slopes) this is e > 0: subcritical
flow, whatever the cell. For psi > 1/2 the friction term carries part of it.

**In numbers.** With all of the velocity head in a rectangular section,
e = 1 - Fr^2. With the friction slope as h^(-10/3) (Manning, wide channel),
s = (10/3) S / h, so r' = r = kappa L S / h with kappa = 10/3: the r of the
fitted weight. With that weight, psi(r) = 1 / (1 - exp(-r)) - 1 / r, and
r (psi - 1/2) = (r / 2) coth(r / 2) - 1. The condition becomes

    Fr^2 < Psi(r) = (r / 2) coth(r / 2) .

- Short cell (r -> 0): Psi -> 1 + r^2 / 12. The limit is critical flow.
- Long cell (r large): Psi -> r / 2. Flow of any Froude number below
  sqrt(r / 2) is solved without fading: with r = 176 (Froude 1.3 on 1,000-m
  nodes) the limit is Froude 9.4.
- h / (kappa S) is the backwater length, so r is the cell length over the
  backwater length: AW's ratio.

**A free prediction, tested** (`analysis-fixed-channel/stability_limit.py`):
for the seven uniform cases on three spacings, whether Fr^2 < Psi(r) at normal
flow, against whether the flow solve with the fitted weight and no fading had
reached one answer in a scorecard written before the derivation. They agree
in 21 of 21, among them Froude 1.05 on 10-m nodes (Fr^2 = 1.1025 against
Psi = 1.074: predicted to grow, and it does not converge) and on 100-m nodes
(Psi = 4.754: converges).

**The fading that follows from it** (`_fade_fit = "limit"`, a trial option,
off by default). The fading ends at the cell's own limit and not at critical
flow:

    sigma = 1 - [Fr^2 / (F_T^2 Psi(r))]^(m/2)   below that limit, 0 above.

On a short cell it is the fading as it was. On a long cell it leaves the
velocity head whole. It has no constant of its own. Measured
(`analysis-fixed-channel/fade_at_stability_limit_output.txt`, m 10, F_T 1,
with the fitted weight): one answer in 36 / 36 / 36 of 36 cases on 1,000 /
100 / 10 m nodes; the gap to the base model on gravel 0.0121 / 0.0243 m, which
is what it is with no fading (0.0200 / 0.0254 m with the fading everywhere).

**What it does not do.** On nodes that resolve the backwater, Psi is 1 and the
fading is what it was: the backwater at Froude 0.95 on 10-m nodes is still off
by 0.079 (0.083). That error belongs to the shape of the fading below its
limit (m), not to where the limit is.
Measured 2026-12-04 (`analysis-fixed-channel/near_critical_miss.py`): all three
forms converge there. The error is in the first nodes above base level: the
reference backwater is over by the third node (30 m), and under the fading the
depth there is 0.5238 m against 0.4837 m, returning to normal over the next
several nodes. At Froude 0.95 the fading (10, 1) keeps 0.4013 of the velocity
head and makes dE/dh 4.6906 where it is 0.0975 without it.

The derivation with its test and this case, in LaTeX:
`docs/note-stability-limit/stability-limit.tex` (and `.pdf`).

**Limits of the derivation.** It is linear, about a uniform state, for a
rectangular section in bank with alpha = 1 and Manning friction in a wide
channel. Over a floodplain e and s are other functions of the depth; the
solver uses the same Psi there with r = kappa L S / h, which the scorecard's
seven floodplain cases pass but the derivation does not cover.

## The fading rebuilt on the condition itself (2026-12-04)

`_energy_floor = mu` (first built as `_fade_fit = ("floor", mu)`), off by
default, replaces the factor sigma (AW, 2026-12-04: it is the fading, with
mu = 0.1): below the greatest depth at which
n = dE/dh + (psi - 1/2) L s falls to mu, the specific energy is continued
with n = mu; above it nothing is changed. It is not the local partial inertia
factor and owes nothing to the HEC-RAS manual. With mu 0.1 every one of the
108 solves of the fixed-channel suite reaches one answer, and the Froude-0.95
backwater on 10-m nodes is off by 0.0109, as with no fading (0.0829 with the
fading (10, 1)). Record: `analysis-fixed-channel/README.md`, last section;
derivation: `note-stability-limit/stability-limit.tex`.
