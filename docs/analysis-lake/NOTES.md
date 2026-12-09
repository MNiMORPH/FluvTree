# Lakes under normal flow: the Lake class

**IN PROGRESS**

Branch `feature/lake` (worktree `~/models/FluvTree-lake`), from `main` at 90c5dec.
Design approved by AW (2026-12-09, "Yes"): a lake under standard normal-flow GRLP,
deltas built by a sudden normal-flow-to-no-velocity transition. "Standard GRLP" is
the self-formed gravel channel capped at the valley width (GravelBed,
`valley_confined=True`), AW 2026-12-09: "GRLP's channel will be at its maximum at
valley width: yes."

## Bit-identity references (before any change)

`docs/analysis-lake/bit_identity.py` hashes the bed after five 5-yr steps of the
five-river network (base level 0 m) under six set-ups; `bit_identity.json` holds
the hashes taken at 90c5dec; `--check` compares.

```
confined 9c7c01f81dc4a09e0311eeb36c90ad6975fd8928d6df0d5ccf678485da890fd9
unconfined_diffusion dcde076a1a22f76c3aea4be5d744f6d174353ce99fa99207cbf5eb877e170d63
unconfined_rh 9c7c01f81dc4a09e0311eeb36c90ad6975fd8928d6df0d5ccf678485da890fd9
confined_backwater c21f25dfb6eb17494a9de63d7de86c2919d0781f1385cf9ae3a570ba2af5d93c
confined_selfformed 05f62afde21c4d88f700a930c99b4702207ed10e5b7882e940b58ce7134b6ec6
unconfined_selfformed dcde076a1a22f76c3aea4be5d744f6d174353ce99fa99207cbf5eb877e170d63
```

(confined = unconfined_rh because the example imposes a 50 m channel,
`b_engineered`; the self-formed cases remove it.)
