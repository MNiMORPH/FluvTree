# Notes held for the eventual publication on this model

Results that AW has asked to keep for the paper. Each entry: the result, where it came from, how to reproduce it,
and what is not yet checked. Add to this file; do not prune it.

## 1. The range of slopes over which a threshold channel can form (2026-11-29)

AW, 2026-11-29: "Fantastic work finding that range of potential slopes at which a channel can form. Make note of
that and save it for our eventual publication on this model."

**Statement.** A river of given discharge, grain size and valley width can hold a channel with its banks at their
threshold only between two slopes. Below the lower one the channel would have to be narrower than a rectangle can
usefully be; above the upper one it would be as wide as the valley. Outside the range no channel forms (AW's rule
for the dynamic model: a cell that is cutting down forms a channel only if such a channel can exist; otherwise it
is a single surface).

**Too narrow** (AW: "no stable channel that can hold exactly its critical stress on its banks ... so impossibly
narrow that the hydraulic radius would not allow it"). Banks at threshold need the hydraulic radius

    R* = (1 + epsilon) tau*_c R D / S          (gravel; R the submerged specific gravity).

A rectangular channel of width b and depth h carries Q = K S**0.5 R***(2/3) b h with b h / (b + 2 h) = R*. With
A = b h, the widths are the roots of b**2 - (A / R*) b + 2 A = 0, real only if A >= 8 R***2: of all rectangles of
one area, the one twice as wide as deep has the largest hydraulic radius. So a threshold channel needs

    Q >= Q_min = 8 K S**0.5 R***(8/3),   which goes as S**(-13/6),

and at Q_min it is 4 R* wide and 2 R* deep. Equivalently, for a given discharge there is a least slope,
S_min proportional to Q**(-6/13). (K is the resistance coefficient of u = K S**0.5 R_h**(2/3); for the gravel
closure K = g**0.5 / (0.17 D**(1/6)).)

**Too wide** (AW: "if the incipient channel's equilibrium width would be greater than the width of the full
floodplain, well, then there's no point in creating a channel ... It's just all floodplain still."). The wide
root of the same quadratic grows with the slope (in the wide-channel limit, b proportional to Q S**(7/6) /
D**1.5) and reaches the valley width B at an upper slope, S_max proportional to (B / Q)**(6/7) in that limit. An
existing channel under wall-to-wall flow persists until it is erased; the limit is on a channel's birth.

**Numbers** (`analysis-gravel-threshold/too_narrow.py`, output `too_narrow_output.txt`; gravel closure with the
hydraulic radius, D = 30 mm, tau*_c = 0.0495, epsilon = 0.2, Q = 100 m3/s, B = 500 m):

| Slope | R* [m] | Q_min [m3/s] | Threshold channel at 100 m3/s |
|---|---|---|---|
| 0.0100 | 0.294 | 1.01 | 232.18 m wide, 0.295 m deep |
| 0.0050 | 0.588 | 4.54 | 102.50 m wide, 0.595 m deep |
| 0.0025 | 1.176 | 20.37 | 43.70 m wide, 1.243 m deep |
| 0.0015 | 1.960 | 61.62 | 20.61 m wide, 2.421 m deep |
| 0.0012 | 2.450 | 99.92 | 10.08 m wide, 4.768 m deep (width / depth 2.1) |
| 0.0011 | 2.673 | 120.65 | none |

No threshold channel below S = 0.00120; the channel is as wide as the valley at S = 0.01927. The range is a
factor of 16 in slope.

**Reading.** Below the range the discharge cannot move this gravel in any channel; above it the whole valley
floor is in motion and a channel adds nothing. The lower limit is the solver's existing bound that no channel is
narrower than twice its depth, which was introduced as a numerical floor and is this physical limit.

**Not yet checked.** The sand closure (banks at (1 + epsilon) tau_beta,crit; AW states that the rule holds for it);
a real river against these limits; the same limits for the width at which widening equals narrowing (the dynamic
model's own balance), which differs from the threshold width where the banks respond slowly; which discharge a
forming channel should be given (all of the cell's water, as built so far in thought, or only what is in the low
ground).

**Related results of the same days, also candidates for the paper** (each in
`analysis-gravel-threshold/DIAGNOSIS.md` or `analysis-threshold-literature/README.md`):
- the channel-floodplain exchange taken over a step as a relaxation, the form of Wickert et al. (2013), Eq. 14,
  23 and 25, with the old rate form in error by x / (1 - exp(-x));
- the taper of Wong and Parker's law with the exponent of Wilcock and Crowe (2003), whose join falls at
  (1 + epsilon) tau*_c for epsilon = 0.2;
- the self-formed channel on a steepening valley floor converging on the sheet over the valley (identical at 3.85
  times the starting slope of the test river);
- the width law as a relaxation towards the width at which widening equals narrowing.

## A growing width-bed oscillation in a steady reach (2026-12-08; AW: "a real finding")

**Result.** A steady, uniform, bankfull sand reach of the evolving channel (6000 m3/s, valley 10 km, Xi 0.1,
banks of widening time 0.07 yr, cells of 2 km) is linearly unstable: a cluster of growing, downstream-traveling
width-bed waves, the leading eigenvalue 6.40 +- 13.8i per yr (period about 0.45 yr), wavelengths 9 to 31 km, all
shorter than the backwater length h/S = 33 km. In a full run the bed of an undisturbed tributary oscillated as a
sawtooth (slow fall over about a year, fast rise in about 0.2 yr) growing from 5 mm to 0.9 m within 5 yr, the width
from 1201 to 1431 m.

**Mechanism** (block analysis in the conserved coordinates M = (b z_t + (B - b) z_f)/B, z_f, b): with M and z_f
held, the width equation alone grows (30 of 31 modes, 6.36 +- 1.43i per yr); the bed's own balance is damped and
adds the oscillation. The loop: the bank retreats; its material goes onto the bed (the cell's volume is
conserved); the water surface, held from below for waves shorter than the backwater length, rises only about 7 %
of the bed (a one-node probe: d h / d z_t = -0.926); the channel shallows; at fixed discharge the bank stress rises
faster from the shallowing than it falls from the widening; the bank retreats further. A local loop gain
G = A_bb + (H/b) A_bt (= -46.8 + 52.7 = +5.8 per yr at 2-km cells) tracks the growth on three grids (4, 2, 1 km:
G 4.1, 5.8, 6.8 against max Re 5.6, 6.4, 7.2 per yr): the growth rises as the grid is refined, so the continuum
equations are unstable to short waves. Banks of 0.7 yr: stable (G 0.46, max Re -0.006). An agent's derivation, not
run: with bank stress ~ b^-2 h^-7/3, the loop gains when (7/3) p H/h > 2, p the share of a bed rise the water
surface does not follow; at bankfull p > 6/7.

**Interpretation.** AW (2026-12-08): "The oscillation does indeed seem to be something that rivers naturally do,
and should be recorded as a real finding. It may be dynamic stability rather than a route towards braiding,
though this is just my own impression. For the purpose of FluvTree, it could be useful to integrate across these
fluctuations and focus on the larger response to external forcing without internal oscillations."
Backward-Euler parts longer than about 0.05 yr damp the waves (|1 - lambda dt| > 1), so runs with long parts
already give that larger, filtered response; that filtering is so far a property of the time step, not a
deliberate part of the model.

**Reproduce.** `docs/analysis-junction-mode/` (branch analysis/junction-mode: jm.py, blocks_m.py, probe_tt.py,
gain output) and `docs/analysis-growing-mode/` (lin.py, analyze.py); the full-run sawtooth in
`docs/analysis-part-error/` (branch feature/part-error, diag.py).

**Not yet checked.** Whether the nonlinear oscillation saturates, and at what amplitude, over longer runs;
gravel; the threshold in bank time between 0.07 and 0.7 yr; a field comparison.
