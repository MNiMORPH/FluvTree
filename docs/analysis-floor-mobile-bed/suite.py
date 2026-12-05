"""
A2. The mobile-bed tests with the options made the constructor's defaults
(options_plugin.py here): every test of the subsets "dynamic" and
"fixed-width" of tests/run_tests.py (the gravel filling river is among them:
test_dynamic_runs.py), each in its own process, under "none" (no plugin),
"both", "floor" or "fit".
Arguments: the option set; then the number of workers (default 6) and the
time limit of a test [s] (default 1800).
Written as it goes, one line a test, to suite_<set>.tsv here: the test id,
the outcome (passed, failed, error, timeout, skipped), the wall time [s], and
for a failure the last line of pytest's report that begins with "E" (the
assertion or the exception; the tests of "both" before 2026-12-05 05:30
have the short summary's line instead). A rerun skips the tests already in the file.
With SCOPE=rest, the other test files of tests/run_tests.py "all" instead
(written to suite_<set>_rest.tsv).
Run: PYTHONPATH=src:tests python docs/analysis-floor-mobile-bed/suite.py both 6 1800
"""
import os, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, "tests"))
import run_tests as R                                     # noqa: E402

opt = sys.argv[1]
workers = int(sys.argv[2]) if len(sys.argv) > 2 else 6
limit = float(sys.argv[3]) if len(sys.argv) > 3 else 1800.0
files = sorted(set(R.SUBSETS["dynamic"][1](R._all_files()) + R.SUBSETS["fixed-width"][1](R._all_files())))
if os.environ.get("SCOPE") == "rest":                   # every other test file of the suite
    files = sorted(set(R._all_files()) - set(files))
env = dict(os.environ)
env["PYTHONPATH"] = os.pathsep.join([os.path.join(ROOT, "src"), os.path.join(ROOT, "tests"), HERE])
env["FLOOR_OPTIONS"] = opt
plugin = [] if opt == "none" else ["-p", "options_plugin"]
ids = []
for f in files:
    out = subprocess.run([sys.executable, "-m", "pytest", "--collect-only", "-q", f], cwd=ROOT, env=env,
                         capture_output=True, text=True).stdout
    ids += [l.strip() for l in out.splitlines() if "::" in l]
path = os.path.join(HERE, "suite_%s%s.tsv" % (opt, "_rest" if os.environ.get("SCOPE") == "rest" else ""))
done = set()
if os.path.exists(path):
    with open(path) as fh:
        done = {l.split("\t")[0] for l in fh if l.strip()}
todo = [i for i in ids if i not in done]
print("%d tests in %d files; %d to run under %r" % (len(ids), len(files), len(todo), opt), flush=True)


def one(tid):
    t0 = time.time()
    try:
        p = subprocess.run([sys.executable, "-m", "pytest", "-q", "-rfEs", "-p", "no:cacheprovider"]
                           + plugin + [tid], cwd=ROOT, env=env, capture_output=True, text=True,
                           timeout=limit)
        text = p.stdout
        if p.returncode == 0:
            outcome = "skipped" if " skipped" in text and " passed" not in text else "passed"
            why = ""
        else:
            outcome = "error" if "ERROR " in text else "failed"
            lines = [l for l in text.splitlines() if l.startswith("E   ")]
            why = (lines[-1][:300] if lines else text.strip().splitlines()[-1][:300])
    except subprocess.TimeoutExpired:
        outcome, why = "timeout", "over %g s" % limit
    line = "%s\t%s\t%.1f\t%s\n" % (tid, outcome, time.time() - t0, why.replace("\t", " "))
    with open(path, "a") as fh:
        fh.write(line)
    print(line, end="", flush=True)


with ThreadPoolExecutor(workers) as ex:
    list(ex.map(one, todo))
print("COMPLETE", flush=True)
