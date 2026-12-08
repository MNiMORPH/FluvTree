"""
Each new test is shown to fail without the change it reads: a copy of the
sources with one part of the change undone, and the tests run against it.

Run from the worktree root:
    python docs/analysis-common-source/bites.py <scratch directory>
"""

import os
import shutil
import subprocess
import sys

ROOT = os.getcwd()
SCRATCH = sys.argv[1]
EC = "src/fluvtree/solvers/evolving_channel.py"
BASE = "src/fluvtree/solvers/base.py"

UNDO = {
    "sources out of the two balances of _system": [
        (EC, "+ c_B * (sf[\"Qc\"] + sf[\"Qf\"] - Q_in) - dt * rise", "+ c_B * (sf[\"Qc\"] + sf[\"Qf\"] - Q_in)"),
        (EC, "F0 = (zf - zf_old) + c_f * own - dt * rise_f", "F0 = (zf - zf_old) + c_f * own"),
        (EC, "F = (zf - zf_old) + c_f * own - dt * rise_f", "F = (zf - zf_old) + c_f * own")],
    "the partials of the sources out of the Jacobian": [
        (EC, "if np.any(q[\"channel\"] != q[\"floodplain\"]):", "if False:"),
        (EC, "if np.any(rise_f_b != 0):", "if False:")],
    "the warning for the two-store sources off": [
        (BASE, "            if name in self._named_unused:\n                continue",
               "            if True:\n                continue")],
    "the source left out of what restarts BDF2": [
        (BASE, "None if forcing is None else np.asarray(forcing, float).tobytes())", "None)")],
}

for name, edits in UNDO.items():
    tree = os.path.join(SCRATCH, "undone")
    shutil.rmtree(tree, ignore_errors=True)
    shutil.copytree(os.path.join(ROOT, "src"), os.path.join(tree, "src"))
    shutil.copytree(os.path.join(ROOT, "tests"), os.path.join(tree, "tests"),
                    ignore=shutil.ignore_patterns("__pycache__"))
    shutil.copy(os.path.join(ROOT, "conftest.py"), tree)     # puts the copy's src first
    for path, old, new in edits:
        p = os.path.join(tree, path)
        text = open(p).read()
        assert text.count(old) == 1, (name, old)
        open(p, "w").write(text.replace(old, new))
    env = dict(os.environ, PYTHONPATH=os.path.join(tree, "src"))
    out = subprocess.run([sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider",
                          "tests/test_common_source.py"], cwd=tree, env=env,
                         capture_output=True, text=True).stdout
    failed = sorted({line.split("::")[1].split(" ")[0] for line in out.splitlines()
                     if line.startswith("FAILED")})
    assert "undone" in subprocess.run(
        [sys.executable, "-c", "import fluvtree; print(fluvtree.__file__)"], cwd=tree,
        env=env, capture_output=True, text=True).stdout
    print("%s:\n   %s\n   failed: %s" % (name, out.strip().splitlines()[-1], ", ".join(failed)))
