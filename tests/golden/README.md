# Golden references

Results of outside models, stored once, so that FluvTree can be tested against
them without those models installed. Each file carries its provenance inside
it (keys `provenance__*`: the model and its version or git commit, the
generator, the inputs, the date; for the flow file the sha256 of every source).
Each generator is rerunnable and was checked to reproduce its file exactly
(every array equal; docs/analysis-golden-tests/REPORT.md).

| File | Outside model | Generator | Tests |
|---|---|---|---|
| `srlp_reference.npz` | SRLP, single-channel `LongProfile`, git 54b23dd | `generate_srlp_reference.py` (needs `~/models/SRLP`; about 4 min) | `tests/test_golden_srlp.py` |
| `grlp_transient_reference.npz` | GRLP 2.1.0 at git 366fb3e (exported with `git archive`, the working tree not used) | `generate_grlp_transient_reference.py` (needs the GRLP repository; about 10 s) | `tests/test_golden_grlp_transient.py` |
| `flow_reference.npz` | MASCARET v9.1.1, HEC-RAS 6.6, D-Flow FM (Delft3D 5102fa8e), results already stored under `docs/` | `generate_flow_reference.py` (copies, runs no model) | `tests/test_golden_flow.py` |
| `sobekre_reference.npz` | D-Flow FM (Delft3D 5102fa8e) with its SOBEK-RE flow solver, patched; flow and bed change at fixed width, results already stored under `docs/analysis-sobek-implicit1d` | `generate_sobekre_reference.py` (copies, runs no model) | `tests/test_golden_sobekre.py` |
| `mixed_regime_reference.npz` | NOT an outside model: the method of HEC-RAS for mixed flow on 2-m nodes, `reference` of `tests/mixed_regime_cases.py`, for its 36 cases of steady flow over a fixed bed between fixed banks (MASCARET's transcritical kernel agrees with it on three of them: `docs/analysis-mascaret-transcritical`) | `generate_mixed_regime_reference.py` (computes; about 10 s) | `tests/test_fixed_channel_flow.py`, `tests/test_mixed_regime_flow.py` |

The steady GRLP references are in `tests/gravel_river/reference.npz`
(generator `tests/gravel_river/generate_reference.py`), which the GRLP
transient starts from.

Regenerate from the repository root:

    PYTHONPATH=src python tests/golden/generate_srlp_reference.py [path/to/SRLP]
    PYTHONPATH=src python tests/golden/generate_grlp_transient_reference.py [path/to/GRLP] [commit]
    python tests/golden/generate_flow_reference.py
    python tests/golden/generate_sobekre_reference.py
    PYTHONPATH=src python tests/golden/generate_mixed_regime_reference.py

Read a file's provenance:

    python -c "import numpy as np; f = np.load('tests/golden/srlp_reference.npz'); [print(k, f[k]) for k in f.files if k.startswith('provenance')]"
