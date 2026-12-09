"""
Hashes of the beds after short runs without a lake, taken before the Lake class
was written (feature/lake at 90c5dec), so that the change can be shown to leave
networks without a lake bit-identical.

    PYTHONPATH=src python docs/analysis-lake/bit_identity.py          # print
    PYTHONPATH=src python docs/analysis-lake/bit_identity.py --check  # compare

The runs: the five-river network of examples/five_rivers/five_rivers_lake.py
(base level at 0 m, normal flow), five steps of 5 yr, under GravelBed confined by
the valley (FiniteVolumeSolver), unconfined (DiffusionSolver), unconfined on the
hydraulic radius (FiniteVolumeSolver, valley_confined=False), and confined with
backwater (water level 'normal'); and the first two again without the imposed
50 m channel, with the self-formed width.
"""
import hashlib
import importlib.util
import json
import os
import sys
import warnings

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..")
_spec = importlib.util.spec_from_file_location(
    "five_rivers_lake", os.path.join(ROOT, "examples", "five_rivers", "five_rivers_lake.py"))
lk = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(lk)
from fluvtree.processes import GravelBed

REF = os.path.join(HERE, "bit_identity.json")
YR = lk.YR

CASES = {
    "confined": dict(valley_confined=True),
    "unconfined_diffusion": dict(valley_confined=False),
    "unconfined_rh": dict(valley_confined=False, hydraulic_radius=True),
    "confined_backwater": dict(valley_confined=True, backwater=True, water_level="normal"),
    # the same without the imposed 50 m channel: the self-formed width
    "confined_selfformed": dict(valley_confined=True, self_formed=True),
    "unconfined_selfformed": dict(valley_confined=False, self_formed=True),
}


def run(kw):
    rn = lk.make_network()
    if kw.pop("self_formed", False):
        for s in range(5):
            rn.remove_segment_field(s, "b_engineered")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        p = GravelBed(rn, D=lk.D, **kw)
        p.step(dt=5 * YR, nt=5)
    z = np.concatenate([rn.get_segment_field(s, "z") for s in range(5)])
    return hashlib.sha256(z.tobytes()).hexdigest()


if __name__ == "__main__":
    got = {name: run(dict(kw)) for name, kw in CASES.items()}
    for k, v in got.items():
        print(k, v)
    if "--check" in sys.argv:
        ref = json.load(open(REF))
        same = {k: ref[k] == got[k] for k in got}
        print("bit-identical:", same)
        sys.exit(0 if all(same.values()) else 1)
    else:
        json.dump(got, open(REF, "w"), indent=1)
        print("wrote", REF)
