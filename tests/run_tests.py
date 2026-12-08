#!/usr/bin/env python3
"""
Run the tests, or a named subset of them, in parallel.

    python tests/run_tests.py                 # everything
    python tests/run_tests.py transcritical   # one subset
    python tests/run_tests.py flow golden     # several subsets together
    python tests/run_tests.py --list          # the subsets and their files
    python tests/run_tests.py quick -j 4      # four workers (default: 8)
    python tests/run_tests.py tests/test_width.py   # files by path, as well
    python tests/run_tests.py --width fixed   # one width mode of the evolving channel
    python tests/run_tests.py flow --width dynamic  # a subset, in one mode

``--width fixed`` leaves out the tests that run the width on its law alone,
``--width dynamic`` those that run a held width alone; tests that build no
evolving channel run under either (tests/conftest.py, tests/width_modes.json).

Each worker runs one thread of linear algebra (OPENBLAS_NUM_THREADS and its
siblings set to 1 unless already set), so ``-j`` is the number of cores the
run takes.

It needs pytest alone. Files run whole, one to a worker, except those named
in SLOW, whose tests are run one to a worker so that the longest of them, and
not their sum, sets the time of the whole run. The exit status is 0 only if
every test passed; the output of a job that failed is printed.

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

# files whose tests are long runs (each over 20 s as a file, 2026-12-03)
SLOW = ("test_dynamic_confluence.py", "test_evolving_channel.py", "test_dynamic_against_base.py",
        "test_dynamic_runs.py", "test_golden_sobekre.py", "test_flow_after_edit.py",
        "test_depth_weight.py")


def _all_files():
    found = []
    for d in (HERE, os.path.join(HERE, "gravel_river")):
        found += [os.path.join(d, f) for f in sorted(os.listdir(d))
                  if f.startswith("test_") and f.endswith(".py")]
    return found


def _named(*names):
    return lambda files: [f for f in files if os.path.basename(f) in names]


SUBSETS = {
    "all": ("every test", lambda files: files),
    "quick": ("every file but the long runs (SLOW): a first look after any change",
              lambda files: [f for f in files if os.path.basename(f) not in SLOW]),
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


def _tests_of(path):
    """The node ids of the tests of a file."""
    out = subprocess.run([sys.executable, "-m", "pytest", "--collect-only", "-q", path] + WIDTH,
                         cwd=ROOT, env=_env(), capture_output=True, text=True).stdout
    return [line.strip() for line in out.splitlines() if "::" in line]


def _run(job):
    t0 = time.time()
    p = subprocess.run([sys.executable, "-m", "pytest", "-q", job] + WIDTH, cwd=ROOT, env=_env(),
                       capture_output=True, text=True)
    return job, p.returncode, time.time() - t0, p.stdout + p.stderr


def _count(text, word):
    """The number before ``word`` in pytest's last line ("3 passed, 1 failed in 2 s")."""
    last = text.strip().splitlines()[-1] if text.strip() else ""
    parts = last.replace(",", " ").split()
    return sum(int(parts[k - 1]) for k in range(1, len(parts))
               if parts[k] == word and parts[k - 1].isdigit())


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("what", nargs="*", default=["all"], help="subsets, or test files by path")
    ap.add_argument("-j", type=int, default=8, help="workers (default 8)")
    ap.add_argument("--list", action="store_true", help="print the subsets and their files")
    ap.add_argument("--times", metavar="FILE",
                    help="write each job's wall time (s) to FILE, one tab-separated line per job")
    ap.add_argument("--width", choices=("fixed", "dynamic"),
                    help="one width mode of the evolving channel (see above)")
    a = ap.parse_args()
    if a.width:
        WIDTH[:] = ["--width", a.width]
    files = _all_files()
    if a.list:
        for name, (why, pick) in SUBSETS.items():
            chosen = pick(files)
            print("%s (%d files): %s" % (name, len(chosen), why))
            if name not in ("all", "quick"):
                print("    " + " ".join(os.path.basename(f) for f in chosen))
        return 0
    chosen = []
    for w in a.what:
        if w in SUBSETS:
            got = SUBSETS[w][1](files)
        elif os.path.exists(w) or os.path.exists(os.path.join(ROOT, w)):
            got = [os.path.abspath(w if os.path.exists(w) else os.path.join(ROOT, w))]
        else:
            sys.exit("no subset or file named %r; subsets: %s" % (w, ", ".join(SUBSETS)))
        chosen += [f for f in got if f not in chosen]
    jobs = []
    for f in chosen:
        rel = os.path.relpath(f, ROOT)
        jobs += _tests_of(rel) if os.path.basename(f) in SLOW else [rel]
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
          % (" ".join(a.what) + (" (width %s)" % a.width if a.width else ""), passed, failed, other, time.time() - t0, len(chosen), len(jobs), a.j))
    print("longest: " + "; ".join("%.0f s %s" % (dt, job.split("/")[-1]) for dt, job in slowest[:3]))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
