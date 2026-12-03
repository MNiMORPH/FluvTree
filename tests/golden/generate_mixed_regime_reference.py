"""
Compute the reference profiles of the mixed-regime suite: steady flow over a
fixed bed between fixed banks, for every case of ``tests/mixed_regime_cases.py``
(``mixed_regime_reference.npz``).

Fixed, re-runnable code (about 10 s on 8 processes):

    PYTHONPATH=src python tests/golden/generate_mixed_regime_reference.py

The reference is NOT an outside model: it is ``reference`` of that module (its
header says how it is computed and what it shares with the solver: the
section's friction slope and specific energy, and nothing of the energy
equation), on nodes 2 m apart. Stored for every case: the depth and the
critical depth at nodes every 10 m (``x``), the places of the hydraulic jumps,
whether any section's specific energy had two minima, and
``refine_<case>``: the largest relative difference of depth at those nodes
from the same method on nodes 1 m apart, more than 100 m from a jump (what the
2-m spacing is worth).
"""

import datetime
import os
import subprocess
import sys
from multiprocessing import Pool

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import mixed_regime_cases as C     # noqa: E402

DX = 10.0


def one(name):
    case = C.CASES[name]
    x = np.arange(0.0, C.LENGTH - 0.5 * DX, DX)
    r, fine = C.reference(case, 2.0), C.reference(case, 1.0)
    k, kf = np.searchsorted(r["x"], x), np.searchsorted(fine["x"], x)
    assert np.array_equal(r["x"][k], x) and np.array_equal(fine["x"][kf], x)
    away = np.ones(x.size, bool)
    for xj in list(r["jumps"]) + list(fine["jumps"]):
        away &= np.abs(x - xj) > 100.0
    refine = np.max(np.abs(fine["h"][kf] - r["h"][k])[away] / r["h"][k][away])
    return name, r["h"][k], r["hc"][k], r["jumps"], r["two_minima"], refine


if __name__ == "__main__":
    out = {"x": np.arange(0.0, C.LENGTH - 0.5 * DX, DX), "cases": np.array(list(C.CASES))}
    worst = C.check_section()
    assert worst < 1e-12, worst
    with Pool(8) as pool:
        for name, h, hc, jumps, two, refine in pool.map(one, list(C.CASES)):
            out["depth_" + name], out["critical_" + name] = h, hc
            out["jumps_" + name], out["two_minima_" + name], out["refine_" + name] = jumps, two, refine
            out["what_" + name] = C.CASES[name].what
            print("%-18s depth %.4f to %.4f m; critical %.4f to %.4f m; jumps at %s; two minima %s; "
                  "against 1-m nodes %.1e" % (name, h.min(), h.max(), hc.min(), hc.max(),
                                              list(jumps), bool(two), refine))
    commit = subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=HERE, capture_output=True,
                            text=True).stdout.strip()
    out["provenance_source"] = ("tests/mixed_regime_cases.py, function reference, nodes 2 m apart; "
                                "not an outside model")
    out["provenance_section_check"] = "Section against the solver's own section: %.1e" % worst
    out["provenance_commit"] = commit
    out["provenance_generated"] = datetime.date.today().isoformat()
    np.savez_compressed(os.path.join(HERE, "mixed_regime_reference.npz"), **out)
