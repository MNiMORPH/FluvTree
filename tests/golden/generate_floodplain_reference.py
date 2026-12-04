"""
Compute the reference profiles of the seven floodplain cases (``F_``) of
``tests/mixed_regime_cases.py`` under the floodplain's other three forms
(``FLOODPLAINS``: a floodplain of Manning's n 0.06, the Debord formula, and
both; the fourth, neither, is in ``mixed_regime_reference.npz``), into
``floodplain_reference.npz``.

Fixed, re-runnable code (about 10 s on 8 processes):

    PYTHONPATH=src python tests/golden/generate_floodplain_reference.py

The reference is NOT an outside model: it is ``reference`` of that module, on
nodes 2 m apart, with the section of each form (``Section``; the Debord
formula is written out there and compared with the solver's own section
here). Stored for every case and form as in ``mixed_regime_reference.npz``,
under ``<what>_<form>_<case>``.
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
FORMS = [f for f in C.FLOODPLAINS if f != "plain"]
NAMES = [n for n in C.CASES if n.startswith("F_")]


def one(job):
    form, name = job
    case, sec = C.CASES[name], C.gravel_section(form)
    x = np.arange(0.0, C.LENGTH - 0.5 * DX, DX)
    r, fine = C.reference(case, 2.0, sec), C.reference(case, 1.0, sec)
    k, kf = np.searchsorted(r["x"], x), np.searchsorted(fine["x"], x)
    assert np.array_equal(r["x"][k], x) and np.array_equal(fine["x"][kf], x)
    away = np.ones(x.size, bool)
    for xj in list(r["jumps"]) + list(fine["jumps"]):
        away &= np.abs(x - xj) > 100.0
    refine = np.max(np.abs(fine["h"][kf] - r["h"][k])[away] / r["h"][k][away])
    return form, name, r["h"][k], r["hc"][k], r["jumps"], r["two_minima"], refine


if __name__ == "__main__":
    out = {"x": np.arange(0.0, C.LENGTH - 0.5 * DX, DX), "cases": np.array(NAMES), "forms": np.array(FORMS)}
    for form in FORMS:
        worst = C.check_section(floodplain=form)
        assert worst < 1e-12, (form, worst)
        out["provenance_section_check_" + form] = "Section against the solver's own section: %.1e" % worst
    with Pool(8) as pool:
        for form, name, h, hc, jumps, two, refine in pool.map(one, [(f, n) for f in FORMS for n in NAMES]):
            key = "_%s_%s" % (form, name)
            out["depth" + key], out["critical" + key] = h, hc
            out["jumps" + key], out["two_minima" + key], out["refine" + key] = jumps, two, refine
            print("%-12s %-18s depth %.4f to %.4f m; critical %.4f to %.4f m; jumps at %s; two minima %s; "
                  "against 1-m nodes %.1e" % (form, name, h.min(), h.max(), hc.min(), hc.max(),
                                              list(jumps), bool(two), refine))
    commit = subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=HERE, capture_output=True,
                            text=True).stdout.strip()
    out["provenance_source"] = ("tests/mixed_regime_cases.py, function reference, nodes 2 m apart, section of "
                                "each form of FLOODPLAINS (rough: Manning's n %g); not an outside model" % C.ROUGH_N)
    out["provenance_commit"] = commit
    out["provenance_generated"] = datetime.date.today().isoformat()
    np.savez_compressed(os.path.join(HERE, "floodplain_reference.npz"), **out)
