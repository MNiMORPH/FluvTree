# Design (proposal): one master transport equation, and a valley-wall width cap

Status: **proposal, not built** (branch `design/master-equation-capped-width`).
Motivation: the Lake Wisconsin rerouting problem (MississippiTerraces project, 2026-11-25). A self-formed
threshold-width channel takes extra discharge by widening, so its sediment flux is *linear* in `Q`; once the
channel reaches the valley walls it can only deepen, and the flux becomes *nonlinear* in `Q`. FluvTree cannot
represent the second regime today, because the solver assumes `Q_s = k_Qs * I * Q * S**p` with one scalar `p`.

## What already exists (checked 2026-11-25)

`SandClosure` (SRLP) is exactly "GRLP's threshold-width closure with Engelund & Hansen in place of Wong & Parker":
bed stress fixed at `(1+eps) * tau_crit_bank`, depth `h = (1+eps) tau_crit_bank / (rho g S)`, Manning velocity,
width from continuity, Engelund-Hansen flux. With `tau_crit_bank` set to the grain-motion threshold
(`tau_star_c (rho_s - rho) g D`, 1.602 Pa for 2 mm) it reproduces an independent threshold-width + Engelund-Hansen
calculation to 1e-16 in width, depth and `Q_s` (three `(Q, S)` cases). The 7/6 -> 5/6 change is therefore already
done; it is the sand closure. Its docstring frames `tau_crit_bank` as a cohesive (mud) bank stress; the same
closure with a grain-threshold bank stress is the noncohesive sand river. (Naming question for Andy, below.)

## The master equation

    Q_s = k * I * Q**m * b**(1 - m) * S**p

`b` is the channel width. Every closure is a point in `(k, m, p)`:

| regime | `b` | `m` | `p` | source |
|---|---|---|---|---|
| threshold width, Wong & Parker (GRLP) | `b ~ Q S^(7/6)` (free) | 1 | 7/6 | Parker 1978; Wickert & Schildgen 2019 |
| threshold width, Engelund & Hansen (SRLP) | `b ~ Q S^(7/6)` (free) | 1 | 5/6 | SRLP |
| fixed width, Engelund & Hansen + Manning | `b = B_v` (valley walls) | 1.7 | 1.65 | `qs ~ tau*^(5/2) h^(1/3)`, `h ~ q^0.6 S^-0.3` |
| fixed width, Meyer-Peter Mueller type | `b = B_v` | not a pure power law (threshold) | - | needs an excess-stress form |

With `m = 1` the `b**(1-m)` factor vanishes, which is why the threshold-width closures need no width in the flux.

Checked numerically (2 mm sand, `n` 0.035, `Q` 1000 m3/s, `S` 2.72e-4): at `B_v` equal to the threshold width
(3663.5 m) the two regimes give the same `Q_s` (4.229978e-03 m3/s), so the switch is continuous in `Q_s`; the
fixed-width regime's finite-difference exponents are `Q^1.700 S^1.650 B^-0.700`.

## The capped closure

    b_thr = channel_width(Q, S)            (threshold width)
    if b_thr < B_v:  m, p, k = 1, 5/6, k_Qs                         (free width)
    else:            m, p, k = 1.7, 1.65, k_fixed;  b = B_v         (wall-bound)

`B_v` is the valley width at the flow's elevation (a node field; constant in time in the first version).

## Solver changes this needs (core edits; they break the "new law = new module, never a core edit" rule)

1. `p` and `p_conductance` become per-node arrays (today `self.p = float(closure.p)`), re-evaluated each Picard
   iterate because the regime depends on the current slope.
2. The discharge-gradient term generalizes from `dQ_2c / Q` to `m * dQ_2c / Q`; add `(1-m) * db/b` if `B_v`
   varies along the profile.
3. `C1 = C0 * S**(p-1) * Q / B` becomes `C0_node * S**(p-1) * Q**m * b**(1-m) / B` (valley width `B` stays the
   Exner denominator).
4. Head boundary (`Q_s_0 -> S0` via `1/p`) uses the head node's regime.
5. The regime switch makes the conductance discontinuous in slope derivative; Picard should still converge,
   but this needs a test, and possibly under-relaxation.

## Tests (each shown to fail before the change where that applies)

- `B_v -> infinity` reproduces the current `SandClosure` bit-for-bit (no regression).
- Continuity at the switch (the check above, as a test).
- Steady state, uniform `Q` and `B_v`, wall-bound everywhere: slope from `Q_s_in = k Q^m B_v^(1-m) S^p`.
- Same-way comparison with the explicit prototype in MississippiTerraces (`lake_wisconsin_postflood.py`, fixed
  width): the 4.4x clear-water case should settle at slope ratio about (1/12.4)^(1/1.65) = 0.22.

## Open questions for Andy

- Naming: a new `CappedSandClosure`, or a `B_v` option on `SandClosure`? And should the sand closure's
  docstring say the bank stress may be a grain threshold (noncohesive) as well as a mud-bank stress?
- Does the per-node `p` belong in the core solver (general), or should the capped case get its own solver path?
- The bank-stress value for unvegetated sand braided rivers: literature study in progress
  (MississippiTerraces `paleoflow/compilations/sand_braided_bank_stress/`).
