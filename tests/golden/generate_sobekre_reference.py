"""
Collect the stored results of D-Flow FM run with its SOBEK-RE flow solver
(``FlowSolver = implicit1d``) into one golden reference for FluvTree's flow and
bed change at fixed width (``sobekre_reference.npz``).

Fixed, re-runnable code. It does NOT run D-Flow FM: it copies results already
stored in the repository (docs/analysis-sobek-implicit1d, where REPORT.md says
how each was produced) and records the sha256 of every file it read:

    python tests/golden/generate_sobekre_reference.py

The model: Delft3D commit 5102fa8e6a4fda73d5cc429ff46ddc67da07f729 built with
gfortran 15, with the patches of ``~/models/Delft3D-build/sre-patch`` to
``SOFLOW.f90`` and ``SOCONV.f90`` (locals that were never set; a write past an
empty array). ``[implicit1d] dhtyp = 0, cflpse = 10``. The solver is the
Preissmann box scheme of SOBEK-RE, run steady, with the momentum equation and
the Boussinesq coefficient of the divided section. It does not meet its own
convergence criteria on these cases: its water level wanders from step to step.

Flow (the three cases of ``flow_reference.npz``: one sand river with a
floodplain, the water level at base level at normal flow, 1.5 m below, 3.0 m
above): nodes every 100 m, 40 steps of 3600 s, 1000 iterations a step
(``srep_<case>+dhtyp0cfl10.json``). Stored here: the mean of the last 20 maps
(``water``) and, at every node, the range over those maps (``band``).

Bed change (the three cases of docs/analysis-bedchange-benchmark: a
rectangular channel that fills its valley, 12,000 m3/s; ``case0`` equilibrium,
``caseA`` the level at base level raised 3 m, ``caseB`` the supply doubled):
D-Flow FM's own morphology (explicit Exner step after each flow solve,
Engelund and Hansen) on that flow solver, morphological factor 1, 400 steps a
year, nodes every 200 m (``bed_<case>_dx200_spy400.json``). Stored here: the
bed before the first step (``bed0``: the initial line, in single precision) and
at 1, 5, 20 and 50 yr of morphological time. (The stored map at 0 yr is not
used: it is taken after the first morphological step, which with the supply
doubled has already raised the head node by 0.144 m.)
"""

import datetime
import hashlib
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
SRC = "docs/analysis-sobek-implicit1d"
FLOW_CASES = ("normal_flow", "drawdown", "backwater_overbank")
BED_CASES = ("case0", "caseA", "caseB")
BED_TIMES = (1.0, 5.0, 20.0, 50.0)            # yr
NLAST = 20                                    # maps in the mean (as compare_sre_flow.py)
OUT = os.path.join(HERE, "sobekre_reference.npz")


def _read(rel, digests):
    with open(os.path.join(ROOT, rel), "rb") as f:
        raw = f.read()
    digests.append("%s  %s" % (hashlib.sha256(raw).hexdigest(), rel))
    return json.loads(raw)


def main():
    digests, out = [], {}
    for case in FLOW_CASES:
        d = _read("%s/srep_%s+dhtyp0cfl10.json" % (SRC, case), digests)
        assert d["solver"] == "implicit1d" and d["case"] == case
        W = np.array(d["water_all"])[-NLAST:]
        out["flow__%s__x" % case] = np.array(d["x"])
        out["flow__%s__water" % case] = W.mean(axis=0)
        out["flow__%s__band" % case] = W.max(axis=0) - W.min(axis=0)
    for case in BED_CASES:
        d = _read("%s/bed_%s_dx200_spy400.json" % (SRC, case), digests)
        assert d["solver"] == "implicit1d" and d["case"] == case and d["morfac"] == 1.0
        t = np.array(d["times_yr"])
        rows = [int(np.argmin(np.abs(t - T))) for T in BED_TIMES]
        assert np.max(np.abs(t[rows] - np.array(BED_TIMES))) < 1e-6
        out["bed__%s__x" % case] = np.array(d["x"])
        out["bed__%s__bed" % case] = np.array(d["bed"])[rows]
        assert t[0] < 0.0                               # the map before any step
        out["bed__%s__bed0" % case] = np.array(d["bed"])[0]
        for k in ("b", "lambda_p", "level", "supply", "year_s"):
            out["bed__%s__%s" % (case, k)] = d[k]
    out.update(
        bed__times_yr=np.array(BED_TIMES),
        provenance__model=np.array(
            "D-Flow FM 1D, Delft3D 5102fa8e6a4fda73d5cc429ff46ddc67da07f729, gfortran 15, "
            "FlowSolver = implicit1d (SOBEK-RE), patched SOFLOW.f90 and SOCONV.f90 "
            "(~/models/Delft3D-build/sre-patch); [implicit1d] dhtyp = 0, cflpse = 10"),
        provenance__report=np.array("docs/analysis-sobek-implicit1d/REPORT.md"),
        provenance__sources_sha256=np.array("\n".join(digests)),
        provenance__generator=np.array("tests/golden/generate_sobekre_reference.py"),
        provenance__date=np.array(datetime.date.today().isoformat()),
        provenance__inputs=np.array(
            "flow: mean and range of the last %d of 41 maps; bed: times %s yr" % (NLAST, BED_TIMES)),
    )
    np.savez_compressed(OUT, **out)
    print("\n".join(digests))
    print("wrote %s" % OUT)


if __name__ == "__main__":
    main()
