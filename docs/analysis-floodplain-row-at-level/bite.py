"""
Do the tests of tests/test_floodplain_level_row.py bite? Each bite copies the worktree's src, tests,
conftest.py, pyproject.toml and docs (no caches or images) into a scratch folder, makes one change to the
copy of src/fluvtree/solvers/evolving_channel.py, and runs the test file there; printed: the change and
the tests that fail (each should fail some).
Run from this folder: python bite.py <scratch folder>
"""
import os, re, shutil, subprocess, sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
F = "src/fluvtree/solvers/evolving_channel.py"
BITES = (
    ("(1) the condensed chain through s_v left out (the channel row's terms in h_t, sigma_t, h_m)",
     '''                    add(t, m, -E_s * lt["F_hL"] * inv)
                    add(t, t, -E_s * F_ht * inv)
                    add(t, n + t, -E_s * F_st * inv)''', ""),
    ("(2) the explicit column of s_v in the channel's row left out",
     '''                    add(t, jt, E_s)
''', ""),
    ("(3) the row not acting: the level section's split at the divided channel's (no floodplain row)",
     '''                v = self._felt_two(h[m], Hp[t], b[t], Q[t], B[t], self._floor_two(t), sig=s_t)''',
     '''                v = self._felt_two(h[m], Hp[t], b[t], Q[t], B[t], self._floor_two(t))
                v.update(lc_s=0 * v["lc"], Sc_s=0 * v["Sc"], S_s=0 * v["S"], hv_s=0 * v["hv"])'''),
    ("(4) _felt_two's derivative of the felt level in the split left out (the fade's band)",
     '''            out["lc_s"][k] = (F - u[k] * dF) * cs''', '''            out["lc_s"][k] = 0.0 * cs'''),
    ("(5) the derivative of the section row through the split weight (the upper node's lam) left out",
     '''                    F_lamu=L * (q - Sfu) * dpss * e_u,''', '''                    F_lamu=0.0 * dpss,'''),
)

if __name__ == "__main__":
    scratch = sys.argv[1]
    for tag, old, new in BITES:
        dst = os.path.join(scratch, "bite")
        shutil.rmtree(dst, ignore_errors=True)
        for p in ("src", "tests", "docs"):
            shutil.copytree(os.path.join(ROOT, p), os.path.join(dst, p),
                            ignore=shutil.ignore_patterns("__pycache__", "*.png", "*.pdf", "*.npz", "*.npy"))
        for p in ("conftest.py", "pyproject.toml"):
            shutil.copy(os.path.join(ROOT, p), os.path.join(dst, p))
        path = os.path.join(dst, F)
        src = open(path).read()
        assert src.count(old) == 1, tag
        open(path, "w").write(src.replace(old, new))
        r = subprocess.run([sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider",
                            "tests/test_floodplain_level_row.py"], cwd=dst, capture_output=True, text=True)
        failed = sorted(set(re.findall(r"FAILED tests/test_floodplain_level_row.py::(\w+)", r.stdout)))
        last = r.stdout.strip().splitlines()[-1] if r.stdout.strip() else r.stderr[-200:]
        print("%s\n    %s\n    failing tests: %s" % (tag, last, ", ".join(failed)), flush=True)
