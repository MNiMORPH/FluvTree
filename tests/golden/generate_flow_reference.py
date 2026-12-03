"""
Collect the stored water-surface profiles of three outside models into one golden
reference for FluvTree's flow (``flow_reference.npz``).

Fixed, re-runnable code. It does NOT run the outside models: it copies their
results as already stored in the repository, unchanged, and records the sha256 of
every file it read, so that a rerun reproduces the reference exactly (and a
changed source shows):

    python tests/golden/generate_flow_reference.py

The case (one geometry, three water levels at base level) is the sand river of
docs/analysis-mascaret-check: a rectangular channel of width ``b`` and bank height
``bank`` in the middle of a flat floodplain to a valley width ``B`` with vertical
walls, Manning's ``n`` in channel and floodplain, discharge ``Q``, thalweg and
floodplain sloping at ``S`` to base level at ``x_bl`` (floodplain at 0 there); the
water level at base level is ``level`` (normal flow 0.0, drawdown -1.5 m, overbank
backwater +3.0 m). The geometry is read from FluvTree's own case files of that
check, which every outside model was built from.

Sources (paths relative to the repository):

- MASCARET (TELEMAC-MASCARET v9.1.1, conda-forge, steady kernel SARAP, Debord
  composition, momentum equation): ``docs/analysis-delft-benchmark/
  mascaret_<case>.json``, sections every 100 m, written by
  ``mascaret_profiles.py`` (docs/analysis-hecras-benchmark, which also checked them
  identical to the stored printout of docs/analysis-mascaret-check).
- HEC-RAS 6.6 (RasSteady, Linux_RAS_v66.zip; energy equation, standard step,
  divided channel; input in ft and cfs, results converted to m):
  ``docs/analysis-hecras-benchmark/hecras_<spacing>_hec_default.json``, sections
  at 2000 m and 500 m spacing and at ``x_bl``.
- D-Flow FM 1D (Delft3D commit 5102fa8e6a4fda73d5cc429ff46ddc67da07f729, built with
  gfortran 15; momentum equation, divided channel, water-level boundary outside
  the last node by its default ``Izbndpos = 0``): ``docs/analysis-delft-benchmark/
  delft_<case>.json``, nodes every 100 m, the map at t = 2592000 s (steady).

How each was produced is in the REPORT.md / README.md of those directories.
"""

import datetime
import hashlib
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
CASES = ("normal_flow", "drawdown", "backwater_overbank")
HECRAS_SPACINGS = (2000, 500)
OUT = os.path.join(HERE, "flow_reference.npz")


def _read(rel, digests):
    path = os.path.join(ROOT, rel)
    with open(path, "rb") as f:
        raw = f.read()
    digests.append("%s  %s" % (hashlib.sha256(raw).hexdigest(), rel))
    return json.loads(raw)


def main():
    digests = []
    out = {}
    geometry = None
    for case in CASES:
        F = _read("docs/analysis-delft-benchmark/case_%s_m1.json" % case, digests)
        g = dict(x_bl=F["x_bl"], b=F["b"], B=F["B"], Q=F["Q"], n=F["manning_n"],
                 bank=F["bank"], z_bl=F["z_bl_floodplain"])
        x, zf = np.array(F["x"]), np.array(F["z_f"])
        S = (zf[0] - zf[-1]) / (x[-1] - x[0])
        g["S"] = S
        if geometry is None:
            geometry = g
        assert g == geometry, "the three cases must share one geometry"
        # the floodplain is linear to base level at x_bl (rounding of 30 m)
        assert np.max(np.abs(zf - (g["z_bl"] + S * (g["x_bl"] - x)))) < 1e-12
        out["%s__level" % case] = F["level_bl"]

        M = _read("docs/analysis-delft-benchmark/mascaret_%s.json" % case, digests)
        out["%s__mascaret__x" % case] = np.array(M["x"])
        out["%s__mascaret__water" % case] = np.array(M["water"])

        D = _read("docs/analysis-delft-benchmark/delft_%s.json" % case, digests)
        assert D["t"] == 2592000.0
        out["%s__dflowfm__x" % case] = np.array(D["x"])
        out["%s__dflowfm__water" % case] = np.array(D["water"])
        out["%s__dflowfm__water_day_before" % case] = np.array(D["water_prev"])

    for sp in HECRAS_SPACINGS:
        H = _read("docs/analysis-hecras-benchmark/hecras_%d_hec_default.json" % sp, digests)
        assert H["x_bl"] == geometry["x_bl"]
        for case in CASES:
            out["%s__hecras%d__x" % (case, sp)] = np.array(H["x"])
            out["%s__hecras%d__water" % (case, sp)] = np.array(H["water_m"][case])
        out["hecras%d__engine" % sp] = np.array(H["engine"])

    for k, v in geometry.items():
        out["geometry__%s" % k] = v
    out.update(
        sand_D=0.5e-3,
        provenance__models=np.array(
            "MASCARET: TELEMAC-MASCARET v9.1.1 (conda-forge), steady kernel SARAP, Debord; "
            "HEC-RAS 6.6 RasSteady (Linux_RAS_v66.zip), divided channel; "
            "D-Flow FM 1D, Delft3D 5102fa8e6a4fda73d5cc429ff46ddc67da07f729, divided channel"),
        provenance__reports=np.array(
            "docs/analysis-mascaret-check/README.md; docs/analysis-hecras-benchmark/REPORT.md; "
            "docs/analysis-delft-benchmark/REPORT.md"),
        provenance__sources_sha256=np.array("\n".join(digests)),
        provenance__generator=np.array("tests/golden/generate_flow_reference.py"),
        provenance__date=np.array(datetime.date.today().isoformat()),
        provenance__inputs=np.array(
            "geometry %s; levels at base level %s"
            % (geometry, {c: out["%s__level" % c] for c in CASES})),
    )
    np.savez_compressed(OUT, **out)
    print("\n".join(digests))
    print("wrote %s" % OUT)


if __name__ == "__main__":
    main()
