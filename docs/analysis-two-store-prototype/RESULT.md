# Two-store prototype: result of 2026-11-26

`two_store.py` (throwaway; explicit fluxes, exact local exchange, normal flow on the water-surface slope, gravel,
width at its threshold value). Run as `python two_store.py 2.0` from this directory, with the FluvTree `src` of the
branch `feature/compound-backwater` on the path (the script inserts it).

Inputs printed by the run: gravel, D = 0.03 m, Q = 100 m3/s, valley B = 500 m, initial slope 0.005, 101 nodes over
100 km; supply x 2.0 at t = 0; dt = 0.05 yr. Initial channel b = 103.7 m, h = 0.588 m; GRLP steady slope after the
change 0.009057.

With Xi = 1, against the single-store (GRLP-form) run:

| t [yr] | max abs(z_mean - z_GRLP) [m] | GRLP change at the head [m] | H / h at the head | b at the head [m] |
|---|---|---|---|---|
| 10,000 | 0.1750 | 205.146 | 1.000 | 206.1 |
| 20,000 | 0.1705 | 285.327 | 1.000 | 206.6 |
| 30,000 | 0.1629 | 334.285 | 1.000 | 206.9 |
| 40,000 | 0.1555 | 364.112 | 1.000 | 207.1 |
| 50,000 | 0.1494 | 382.201 | 1.000 | 207.2 |
| 60,000 | 0.1448 | 393.142 | 1.000 | 207.3 |

With Xi = 0.1, 0.01 and 0 the run returned nan: the explicit scheme fails when the channel is a narrow, weakly
coupled store. Those cases are not yet tested.
