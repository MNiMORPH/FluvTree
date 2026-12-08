#!/usr/bin/env python3
"""
Run the tests, or a named subset of them, in parallel, in two tiers.

    python tests/run_tests.py                 # the default tier of every file
    python tests/run_tests.py long            # the long tier alone (whole runs)
    python tests/run_tests.py --all           # both tiers (also: all, --tier all)
    python tests/run_tests.py transcritical   # one subset, default tier
    python tests/run_tests.py flow golden     # several subsets together
    python tests/run_tests.py flow long       # the long tier of a subset
    python tests/run_tests.py flow --tier all # both tiers of a subset
    python tests/run_tests.py --list          # the subsets and their files
    python tests/run_tests.py -j 4            # four workers (default: 8)
    python tests/run_tests.py tests/test_width.py   # files by path, as well
    python tests/run_tests.py --width fixed   # one width mode of the evolving channel
    python tests/run_tests.py flow --width dynamic  # a subset, in one mode

The default tier is the unit-like tests: each takes a few seconds at most, and
the whole tier about a minute on 8 workers. The long tier is the tests marked
``@pytest.mark.long``: whole runs (multi-year evolves, comparisons with the
base models and with stored references) that take up to minutes each. Run it
rarely: before a push, and before a merge to main (``--all``). ``quick``, the
old name for a first look, is now the default tier. The tiers are chosen in
tests/conftest.py (``pytest --tier``); a test asked for by its id runs
whatever its tier.

``--width fixed`` leaves out the tests that run the width on its law alone,
``--width dynamic`` those that run a held width alone; tests that build no
evolving channel run under either (tests/conftest.py, tests/width_modes.json).

Each worker runs one thread of linear algebra (OPENBLAS_NUM_THREADS and its
siblings set to 1 unless already set), so ``-j`` is the number of cores the
run takes.

It needs pytest alone. In the default tier, files run whole, one to a worker,
except those named in SPLIT, whose tests are shared among a few jobs so that
no one file sets the time of the whole run; every test of the long tier is a
job of its own, started first. ``--times FILE`` writes
each job's time. The exit status is 0 only if every test passed; the output of
a job that failed is printed.

To add a subset, add an entry to SUBSETS: a name, a line saying what work it is
for, and its files (or a function of the list of all files).
"""

import argparse
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)

# files whose default tier is run in this many jobs, a share of their tests to
# each: as whole files they set the time of the run (55 s and 41 s of a
# default tier of 66 s, quiet machine, 8 workers, 2026-12-08). Every other
# file is one job: a job per test costs a start of Python and pytest each,
# which doubled the sum of the jobs' times when the long files were split so
SPLIT = {"test_fixed_channel_flow.py": 4, "test_floor_per_part.py": 3}


def _all_files():
    found = []
    for d in (HERE, os.path.join(HERE, "gravel_river")):
        found += [os.path.join(d, f) for f in sorted(os.listdir(d))
                  if f.startswith("test_") and f.endswith(".py")]
    return found


def _named(*names):
    return lambda files: [f for f in files if os.path.basename(f) in names]


SUBSETS = {
    "all": ("every test of both tiers (as --tier all)", lambda files: files),
    "quick": ("the default tier of every file (the same as no subset named)", lambda files: files),
    "long": ("the long tier of every file, or of the subsets named with it (as --tier long)",
             lambda files: files),
    "transcritical": (
        "flow through critical flow and on cells longer than the backwater length, "
        "and that the defaults did not move",
        _named("test_fixed_channel_flow.py", "test_mixed_regime_flow.py", "test_fixed_width_dynamic.py",
               "test_golden_flow.py", "test_golden_sobekre.py", "test_backwater.py",
               "test_compound_backwater.py", "test_floor_on_a_mobile_bed.py", "test_floor_per_part.py",
               "test_floor_exact_length.py")),
    "fixed-channel": (
        "steady flow over a fixed bed between fixed banks, across Froude number and geometry",
        _named("test_fixed_channel_flow.py", "test_mixed_regime_flow.py", "test_solve_flow.py", "test_backwater.py",
               "test_compound_backwater.py", "test_golden_flow.py")),
    "flow": ("the flow alone: backwater, divided channel, outside models",
             _named("test_backwater.py", "test_compound_backwater.py", "test_debord.py",
                    "test_golden_flow.py", "test_mixed_regime_flow.py", "test_fixed_channel_flow.py",
                    "test_flow_after_edit.py", "test_junction_level.py", "test_section_below.py",
                    "test_subsection_criticality.py", "test_two_flow.py", "test_floodplain_relief.py",
                    "test_split_weight.py", "test_two_flow_level_scaled.py", "test_floor_per_part.py",
                    "test_depth_weight.py", "test_floor_exact_length.py")),
    "fixed-width": ("bed change at a held width, with and without a floodplain",
                    _named("test_fixed_width_dynamic.py", "test_held_channel_fills.py", "test_mobile_confluence_held.py",
                           "test_golden_sobekre.py",
                           "test_finite_volume_solver.py", "test_transport_limited.py",
                           "test_mixed_regime_flow.py")),
    "dynamic": ("the evolving channel with its own width: runs, faces, exchange, guards",
                _named("test_evolving_channel.py", "test_dynamic_against_base.py", "test_dynamic_runs.py",
                       "test_dynamic_guard.py", "test_dynamic_confluence.py", "test_flow_after_edit.py",
                       "test_three_cell_face.py", "test_face_sections.py", "test_exchange_relaxed.py",
                       "test_width_relaxation.py", "test_capacity_partition.py", "test_channel_blend.py",
                       "test_state_on_the_network.py", "test_arrival_rule.py", "test_mixed_regime_flow.py",
                       "test_junction_level.py", "test_section_below.py", "test_discharge_each_step.py",
                       "test_zero_discharge_limits.py", "test_common_source.py",
                       "test_scaled_depth.py", "test_scaled_hydraulics.py",
                       "test_small_discharge.py", "test_floor_on_a_mobile_bed.py",
                       "test_floodplain_relief.py")),
    "golden": ("stored references: GRLP, SRLP, HEC-RAS, MASCARET, D-Flow FM, SOBEK-RE",
               lambda files: [f for f in files if "golden" in os.path.basename(f)
                              or os.sep + "gravel_river" + os.sep in f
                              or os.path.basename(f) in ("test_srlp_benchmark.py",
                                                         "test_grlp_process_benchmark.py",
                                                         "test_mixed_regime_flow.py")]),
    "network": ("networks, confluences, the scheduler and the model object",
                _named("test_network_solver.py", "test_network_substrate.py", "test_dynamic_confluence.py",
                       "test_scheduler.py", "test_model.py", "test_generate.py", "test_junction_level.py",
                       "test_discharge_each_step.py", "test_two_flow_level_scaled.py")),
    "valley-walls": ("the diffusion solver's width modes (valley, capped), the bedrock floor "
                     "and its taper, on a reach and a confluence",
                     _named("test_valley_width_modes.py", "test_network_width_modes.py",
                            "test_bedrock_floor.py", "test_closures.py",
                            "test_gravel_width_modes.py", "test_one_wall_cap.py")),
    "closures": ("transport laws, widths and other closures, with no solver run",
                 _named("test_closures.py", "test_gravel_transport_laws.py", "test_rouse_profile.py",
                        "test_gravel_attrition.py", "test_width.py", "test_valley.py", "test_debord.py")),
}


def _env():
    env = dict(os.environ)
    # one thread of linear algebra per worker, so that -j sets the number of
    # cores the run takes (OpenBLAS would otherwise start a thread per core in
    # every worker); a value already set in the environment is kept
    for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        env.setdefault(name, "1")
    env["PYTHONPATH"] = os.pathsep.join(
        [os.path.join(ROOT, "src")] + ([env["PYTHONPATH"]] if env.get("PYTHONPATH") else []))
    return env


WIDTH = []        # ["--width", mode] where one mode is asked for


def _tests_of(paths, tier):
    """The node ids of the tests of ``paths`` in ``tier``."""
    out = subprocess.run([sys.executable, "-m", "pytest", "--collect-only", "-q", "--tier", tier]
                         + list(paths) + WIDTH,
                         cwd=ROOT, env=_env(), capture_output=True, text=True).stdout
    return [line.strip() for line in out.splitlines() if "::" in line]


def _run(job):
    """``job``: (what pytest is given: a list of files or test ids, the tier)."""
    t0 = time.time()
    what, tier = job
    p = subprocess.run([sys.executable, "-m", "pytest", "-q", "--tier", tier] + what + WIDTH, cwd=ROOT,
                       env=_env(), capture_output=True, text=True)
    name = what[0] if len(what) == 1 else "%s (%d tests from %s)" % (
        what[0].split("::")[0], len(what), what[0].split("::")[1][:40])
    return name, p.returncode, time.time() - t0, p.stdout + p.stderr


def _count(text, word):
    """The number before ``word`` in pytest's last line ("3 passed, 1 failed in 2 s")."""
    last = text.strip().splitlines()[-1] if text.strip() else ""
    parts = last.replace(",", " ").split()
    return sum(int(parts[k - 1]) for k in range(1, len(parts))
               if parts[k] == word and parts[k - 1].isdigit())


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("what", nargs="*", default=["quick"], help="subsets, or test files by path")
    ap.add_argument("-j", type=int, default=8, help="workers (default 8)")
    ap.add_argument("--list", action="store_true", help="print the subsets and their files")
    ap.add_argument("--times", metavar="FILE",
                    help="write each job's wall time (s) to FILE, one tab-separated line per job")
    ap.add_argument("--width", choices=("fixed", "dynamic"),
                    help="one width mode of the evolving channel (see above)")
    ap.add_argument("--tier", choices=("default", "long", "all"),
                    help="default: the unit-like tests (the default); long: the whole runs "
                         "alone; all: both (see above)")
    ap.add_argument("--all", action="store_true", help="both tiers: the same as --tier all")
    a = ap.parse_args()
    tier = a.tier or ("all" if a.all or "all" in a.what else "long" if "long" in a.what else "default")
    if a.all and a.tier not in (None, "all"):
        sys.exit("--all and --tier %s ask for different tiers" % a.tier)
    words = [w for w in a.what if w not in ("long", "quick")] or ["all"]
    if a.width:
        WIDTH[:] = ["--width", a.width]
    files = _all_files()
    if a.list:
        for name, (why, pick) in SUBSETS.items():
            chosen = pick(files)
            print("%s (%d files): %s" % (name, len(chosen), why))
            if name not in ("all", "quick", "long"):
                print("    " + " ".join(os.path.basename(f) for f in chosen))
        return 0
    chosen = []
    for w in words:
        if w in SUBSETS:
            got = SUBSETS[w][1](files)
        elif os.path.exists(w) or os.path.exists(os.path.join(ROOT, w)):
            got = [os.path.abspath(w if os.path.exists(w) else os.path.join(ROOT, w))]
        else:
            sys.exit("no subset or file named %r; subsets: %s" % (w, ", ".join(SUBSETS)))
        chosen += [f for f in got if f not in chosen]
    rel = [os.path.relpath(f, ROOT) for f in chosen]
    jobs = []
    if tier in ("long", "all"):              # first, so that the longest start first
        jobs += [([test], "long") for test in _tests_of(rel, "long")]
    if tier in ("default", "all"):
        split = [f for f in rel if os.path.basename(f) in SPLIT]
        tests = _tests_of(split, "default") if split else []
        for f in split:
            mine = [i for i in tests if i.split("::")[0] == f]
            k = SPLIT[os.path.basename(f)]
            jobs += [(mine[c::k], "default") for c in range(k) if mine[c::k]]
        jobs += [([f], "default") for f in rel if f not in split]
    t0 = time.time()
    passed = failed = other = 0
    bad, slowest = [], []
    with ThreadPoolExecutor(max_workers=a.j) as pool:
        for fut in as_completed([pool.submit(_run, j) for j in jobs]):
            job, code, dt, text = fut.result()
            passed += _count(text, "passed")
            failed += _count(text, "failed") + _count(text, "error") + _count(text, "errors")
            other += _count(text, "skipped") + _count(text, "xfailed")
            slowest.append((dt, job))
            if code not in (0, 5):                 # 5: every test of the job left out
                bad.append((job, text))
    for job, text in bad:
        print("=" * 30, job, "\n" + text)
    slowest.sort(reverse=True)
    if a.times:
        with open(a.times, "w") as f:
            f.writelines("%s\t%.1f\n" % (job, dt) for dt, job in slowest)
    print("%s: %d passed, %d failed, %d skipped or expected to fail, in %.0f s (%d files, %d jobs, %d workers)"
          % ((" ".join(a.what) if a.what != ["quick"] else "every file") + " (tier %s)" % tier + (" (width %s)" % a.width if a.width else ""), passed, failed, other, time.time() - t0, len(chosen), len(jobs), a.j))
    print("longest: " + "; ".join("%.0f s %s" % (dt, job.split("/")[-1]) for dt, job in slowest[:3]))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
