"""
Bites for tests/test_exchange_relief.py: each a change to a copy of src in a scratch folder (the first
argument; the worktree is not touched), the test file run there, and the tests that fail.
Run from this folder: python bite.py <scratch folder>
"""
import os, re, shutil, subprocess, sys
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
F = "fluvtree/solvers/evolving_channel.py"
BITES = [
    ("0 none (control)", None, None),
    ("1 the route over the flat film (the wetted bands' block skipped)",
     "                if rel:      # the wetted bands' width, depth and share of the route",
     "                if False:"),
    ("2 the position ignored (F_r = 1)",
     "                    fr = fb / (fb + pos * (1.0 - fb))", "                    fr = fb / fb"),
    ("3 the head term's area derivative of a flat floodplain (dy = 1 where wet)",
     "            dy = F\n", "            pass\n"),
    ("4 the wetted depth's derivative left out",
     "                    d_u, d_d = ends(dw, ddw, zero)", "                    d_u, d_d = ends(dw, zero, zero)"),
    ("5 the exponential conveyance with J's factor 3/8 as 3/7",
     "        J = 0.375 * a * _hyp1f1(1.0, 11 / 3.0, -a)", "        J = (3 / 7.0) * a * _hyp1f1(1.0, 11 / 3.0, -a)"),
    ("6 the exponential bands' load over one piece (the wet range, uniform cuts removed)",
     "for k in (0.5, 1, 2, 4, 8)]", "for k in ()]"),
    ("7 the refusal of a position off [0, 1] removed",
     "        if not 0.0 <= self._depression_position <= 1.0:", "        if False:"),
]
scratch = sys.argv[1]
for tag, old, new in BITES:
    shutil.rmtree(scratch, ignore_errors=True)
    for d in ("src", "tests", "docs/analysis-two-flow"):
        shutil.copytree(os.path.join(ROOT, d), os.path.join(scratch, d))
    for f in ("conftest.py", "pyproject.toml"):
        shutil.copy(os.path.join(ROOT, f), scratch)
    if old is not None:
        path = os.path.join(scratch, "src", F)
        txt = open(path).read()
        assert txt.count(old) == 1, tag
        open(path, "w").write(txt.replace(old, new))
    r = subprocess.run([sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider",
                        os.path.join(scratch, "tests", "test_exchange_relief.py")],
                       env=dict(os.environ, OMP_NUM_THREADS="1"),
                       capture_output=True, text=True, cwd=scratch)
    last = r.stdout.strip().splitlines()[-1]
    failed = re.findall(r"^FAILED \S+::(\S+)", r.stdout, re.M)
    print("%s: %s" % (tag, last), flush=True)
    for f in failed:
        print("    " + f, flush=True)
