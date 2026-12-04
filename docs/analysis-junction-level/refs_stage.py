"""
The stage-rule references of every case of the matrix (confluence_cases.
network_reference with rule "stage": equal water surface at the junction,
the tributary's section there on the trunk's thalweg at the trunk's depth,
held at the tributary's critical depth where the trunk's depth is below it),
2-m nodes, saved to refs/ here. Not an outside model.

Run: PYTHONPATH=src:tests python docs/analysis-junction-level/refs_stage.py
"""
import itertools
import os
import sys
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import level_cases as LC                # noqa: E402

REG = ("sub", "sup", "ms", "sm")


def one(args):
    ratio, c = args
    nc = LC.N.NetCase(*c, ratio=ratio)
    LC.cached_reference(nc, "stage")
    return nc.name


if __name__ == "__main__":
    jobs = [(r, c) for r in ("1:1", "4:1") for c in itertools.product(REG, REG, REG)]
    with Pool(8) as p:
        for name in p.imap_unordered(one, jobs):
            print(name, flush=True)
