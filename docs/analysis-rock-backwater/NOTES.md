# Rock under the alluvium with backwater: working notes

IN PROGRESS

Branch feature/rock-backwater (worktree ~/models/FluvTree-rockbw), from main
a07e2a9, with main's 13249f5 (the inner-lake example) merged in (fast-forward).

## a. Bit-identity references (before any change, at 13249f5)

`PYTHONPATH=src python docs/analysis-rock-backwater/bit_identity.py`:

```
neither       4ca5d221daf46f2d
rock normal   2901a6e821d43a56
backwater     b385430b943b33db
```

The rock-normal run moves the bed (max |dz| 0.11941266291490571 m) and leaves
thinnest alluvium 0.05408626523683857 m, so it exercises the cover and incision.

## b. The combined system (z, z_r, h) and its Jacobian

Decision (proposal 1 for AW): the rock is cut at the friction slope of the
node's own section, E = K Q**m S_f exp(-h_a/H). S_f >= 0 always (it comes from
the flow resistance), so the positive part is S_f itself; the normal-flow
rounding band (rock_slope_band) is not applied, because applied to S_f it would
put a floor of eps/4 on the slope under a lake, i.e. spurious incision there.
Proposal 2: cover g multiplies the section's capacity flux as under normal flow.

`hydraulics.step_equations` now also returns `dSf_dh` (additive; hashes
unchanged after it).

Jacobian against central differences (tests/test_rock_backwater.py,
engineered width, mixed cover, backwater h from 0.894 m at the head to 9.000 m
at the outlet): largest row-relative error 3.262168992798035e-07.
Bites: dSf_dh term zeroed -> 0.17082191557105142 (fails); cover-by-z term
zeroed -> 1.0 (fails); restored -> 3.262168992798035e-07.

Left out of the Jacobian, as in the coupled system without rock: dB/dz of the
valley width, and the half-range spread of the wall-bound transition.
