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
