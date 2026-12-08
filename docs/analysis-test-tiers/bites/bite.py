"""
Shown to bite: each rewritten unit-like test is run as it stands (it must
pass), then with the mechanism it checks broken by a patch applied in this
process (it must fail), then as it stands again. src/ is not edited: the patch
replaces a method or attribute for the length of the run and is taken back.

    python docs/analysis-test-tiers/bites/bite.py <module of bites> [> <file>.out]

A module of bites (beside this file) holds BITES, a list of
(what is broken, the patch: a function that applies it and returns a function
that takes it back, the node ids of the tests that must fail).
"""

import importlib
import io
import os
import sys
import contextlib

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "src"))
sys.path.insert(0, os.path.join(ROOT, "tests"))
sys.path.insert(0, HERE)
os.chdir(ROOT)

import pytest  # noqa: E402


def _run(ids):
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        code = pytest.main(["-q", "-p", "no:cacheprovider", "--tier", "all"] + list(ids))
    lines = out.getvalue().strip().splitlines()
    last = [line for line in lines if line.strip()][-1]
    why = sorted({line[1:].strip() for line in lines if line.startswith("E ")
                  and ("assert" in line or "Error" in line)})
    return int(code), last + "".join("\n      why: " + w[:150] for w in why[:4])


def main(name):
    bites = importlib.import_module(name).BITES
    ok = True
    for what, patch, ids in bites:
        print("=" * 78)
        print("broken:", what)
        for i in ids:
            print("   test:", i)
        code, last = _run(ids)
        print("   as it stands:  exit %d  (%s)" % (code, last))
        ok &= code == 0
        undo = patch()
        try:
            code_b, last_b = _run(ids)
        finally:
            undo()
        failed = last_b.split(" failed")[0].split()[-1] if " failed" in last_b else "0"
        print("   broken:        exit %d  (%s)" % (code_b, last_b))
        bit = code_b != 0 and failed == str(len(ids))
        print("   BITES" if bit else "   DOES NOT BITE (every test must fail)")
        ok &= bit
        code, last = _run(ids)
        print("   restored:      exit %d  (%s)" % (code, last))
        ok &= code == 0
    print("=" * 78)
    print("ALL BITE" if ok else "SOME DO NOT BITE")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
