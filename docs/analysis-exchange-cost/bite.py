"""
Bites for tests/test_exchange_cost.py: each a change to a copy of src (in a scratch folder given as
the first argument, with copies of the tests, conftest.py, pyproject.toml and docs/analysis-two-flow,
since the root conftest.py puts its own src first; the worktree is not touched), the test file run
there, and the tests that fail. 0. none (the control).
Run from this folder: python bite.py <scratch folder>
"""
import os, re, shutil, subprocess, sys
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
F = "fluvtree/solvers/evolving_channel.py"
BITES = [
    ("0 none (control)", None, None),
    ("1 the route term's derivatives left out",
     "P = P + part.where(k)", "P = P + _Fwd(part.where(k).v, 0.0 * part.d)"),
    ("2 the channel's head term's derivatives left out",
     "Tc = Tc + ((-dQ) * dc / (2.0 * g * safe(ubc, kc) * safe(Abc, kc))).where(kc)",
     "_t = ((-dQ) * dc / (2.0 * g * safe(ubc, kc) * safe(Abc, kc))).where(kc); Tc = Tc + _Fwd(_t.v, 0.0 * _t.d)"),
    ("2b the floodplain's head term's derivatives left out",
     "Tf = Tf + (dQ * (-dc) / (2.0 * g * safe(ubf, kf) * safe(Abf, kf))).where(kf)",
     "_t = (dQ * (-dc) / (2.0 * g * safe(ubf, kf) * safe(Abf, kf))).where(kf); Tf = Tf + _Fwd(_t.v, 0.0 * _t.d)"),
    ("3 the cost not charged in the rows (switch read as off)",
     "ex = self.exchange_cost is not None", "ex = False"),
    ("4 a route charged without crossing water (|dQ|/2L + 1e-3 m2/s)",
     "q2 = dQ * dQ / (4.0 * L * L)", "q2 = dQ * dQ / (4.0 * L * L) + 1e-6"),
    ("5 the refusal of a floodplain with relief removed",
     "if self.exchange_cost is not None and self._floodplain_relief > 0:", "if False:"),
]
scratch = sys.argv[1]
for tag, old, new in BITES:
    shutil.rmtree(scratch, ignore_errors=True)
    for d in ("src", "tests", "docs/analysis-two-flow"):
        shutil.copytree(os.path.join(ROOT, d), os.path.join(scratch, d))
    for f in ("conftest.py", "pyproject.toml"):
        shutil.copy(os.path.join(ROOT, f), scratch)
    dst = os.path.join(scratch, "src")
    if old is not None:
        path = os.path.join(dst, F)
        txt = open(path).read()
        assert txt.count(old) == 1, tag
        open(path, "w").write(txt.replace(old, new))
    r = subprocess.run([sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider",
                        os.path.join(scratch, "tests", "test_exchange_cost.py")],
                       env=dict(os.environ, OMP_NUM_THREADS="1"),
                       capture_output=True, text=True, cwd=scratch)
    last = r.stdout.strip().splitlines()[-1]
    failed = re.findall(r"^FAILED \S+::(\S+)", r.stdout, re.M)
    print("%s: %s" % (tag, last))
    for f in failed:
        print("    " + f)
