# alluvial-core

Shared engine and transport closures for **alluvial-river long-profile
evolution**. One numerical engine — network assembly, implicit/explicit time
stepping, Exner mass balance — plus a swappable transport **closure** that selects
the model:

- **gravel-bed** (the physics of [GRLP](https://github.com/MNiMORPH/GRLP)) —
  threshold-width Wong & Parker MPM bedload, `Q_s ∝ Q · S^(7/6)`;
- **sand-bed** (the physics of [SRLP](https://github.com/MNiMORPH/SRLP)) —
  sand-bed transport with Manning friction, `Q_s ∝ Q · S^(5/6)`.

The two models share ~98% of their code; that shared part lives here once. The
difference is the closure: the lumped coefficient `k_Qs`, the slope exponent `p`,
and the width/depth relations (`alluvial_core/closures.py`). The exponent also
sets the implicit engine's sediment-flux conductance, which goes as `S^(p−1)`.

## Status

Early extraction. Present: the `TransportClosure` seam (`GravelClosure`,
`SandClosure`), validated against GRLP (authoritative) and SRLP; and a
closure-parameterized single-reach explicit engine. Next: the network/confluence
engine and the extraction of GRLP's implicit solver behind the same closure seam.

## Relationship to other repos

`alluvial-core` is a dependency, never a dependent: GRLP and SRLP become thin
closures on it, and [FluvTree](https://github.com/MNiMORPH/FluvTree) (the
river-network integrator) drives its engine. Published GRLP keeps its identity and
DOI as a thin compatibility layer.

## License

GPL-3.0-or-later.
