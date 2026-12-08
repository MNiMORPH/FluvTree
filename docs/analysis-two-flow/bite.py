"""
Each test of tests/test_two_flow.py run against a copy of the tree (src/, tests/, conftest.py, which
puts its own src/ first on the path, and beaver_y.py) with one key part of the option removed (a
text replacement, checked to apply exactly once), to show the test bites. The copy lives in a
temporary directory; the tree is not touched.
Run from the worktree root: python docs/analysis-two-flow/bite.py
"""
import os, shutil, subprocess, sys, tempfile

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
F = "fluvtree/solvers/evolving_channel.py"
PY = sys.executable
CASES = [
    ("(a) a wet film on every floodplain (the floodplain's flow no longer vanishes in bank)",
     [('y = np.maximum(h - Hp, 0.0)\n            wet = y > 0\n            ys',
       'y = np.maximum(h - Hp, 0.0) + 1e-3\n            wet = y > 0\n            ys')],
     "test_in_bank_it_is_the_divided_channel"),
    ("(b) the split at a head no longer one friction slope (floodplain slope a quarter of the channel's)",
     [('Gf[top] = L[top] * (p["Sf"][top] - p["Sc"][top])', 'Gf[top] = L[top] * (p["Sf"][top] - 0.25 * p["Sc"][top])'),
      ('add(n + top, top, -L[top] * p["dSc_dh"][top])', 'add(n + top, top, -0.25 * L[top] * p["dSc_dh"][top])'),
      ('add(n + top, n + top, L[top] * (p["dSf_ds"][top] - p["dSc_ds"][top]))',
       'add(n + top, n + top, L[top] * (p["dSf_ds"][top] - 0.25 * p["dSc_ds"][top]))')],
     "test_normal_flow_over_the_banks_splits_by_conveyance"),
    ("(c) each part's velocity head replaced by the energy-flux-weighted head of both parts",
     [('        lc = h + uc * uc / (2.0 * g)\n',
       '        uf_ = np.sqrt(g2) * sig\n        lc = h + np.where(Q > 0, (Qc * uc ** 2 + K_f * sig * uf_ ** 2) / np.where(Q > 0, Q, 1.0), 0.0) / (2.0 * g)\n')],
     "test_each_part_rises_with_depth_at_the_beaver_bank_top"),
    ("(d1) the option switched off inside the flow solve (the divided channel solves)",
     [('        if self.flow_parts == "two":\n            h, sig, ok = self._flow_once_two(',
       '        if False:\n            h, sig, ok = self._flow_once_two(')],
     "test_falling_banks_converge_without_the_floor"),
    ("(d2) the split no longer a state: equal friction slopes at every node (the conveyance split, instantly)",
     [('        Gf[top] = L[top] * (p["Sf"][top] - p["Sc"][top])\n',
       '        top = np.flatnonzero(Q > 0)\n        Gf[:] = 0.0\n        Gf[top] = L[top] * (p["Sf"][top] - p["Sc"][top])\n'),
      ('        np.add.at(Gf, dn, w * (Lf[i]', '        0 and np.add.at(Gf, dn, w * (Lf[i]'),
      ('                (n + dn, w, 1.0 - psi[i]', '                (n + dn, 0.0 * w, 1.0 - psi[i]')],
     "test_falling_banks_converge_without_the_floor test_beaver_y_solves_with_the_creek_over_its_banks"),
    ("(e) the derivative of the floodplain's velocity head in the depth left out of the Jacobian",
     [('dlf_dh = 1.0 + dg2 * sig * sig / (2.0 * g)', 'dlf_dh = 1.0 + 0.0 * dg2 * sig * sig / (2.0 * g)')],
     "test_jacobian_against_differences"),
    ("(f) stage 2: the coupled Jacobian's sigma columns of the sections left out",
     [('            if two:\n                add(r, 3 * n + cell, f("sig"))',
       '            if False:\n                add(r, 3 * n + cell, f("sig"))')],
     "test_coupled_jacobian_against_differences"),
    ("(g) stage 2: a wet film on every floodplain, in evolve",
     [('y = np.maximum(h - Hp, 0.0)\n            wet = y > 0\n            ys',
       'y = np.maximum(h - Hp, 0.0) + 1e-3\n            wet = y > 0\n            ys')],
     "test_evolve_in_bank_is_the_divided_channel"),
]

for what, subs, tests in CASES:
    tmp = tempfile.mkdtemp()
    try:
        for d in ("src", "tests"):
            shutil.copytree(os.path.join(ROOT, d), os.path.join(tmp, d))
        shutil.copy(os.path.join(ROOT, "conftest.py"), tmp)
        os.makedirs(os.path.join(tmp, "docs", "analysis-two-flow"))
        shutil.copy(os.path.join(ROOT, "docs", "analysis-two-flow", "beaver_y.py"),
                    os.path.join(tmp, "docs", "analysis-two-flow"))
        path = os.path.join(tmp, "src", F)
        text = open(path).read()
        for old, new in subs:
            assert text.count(old) == 1, (what, old)
            text = text.replace(old, new)
        open(path, "w").write(text)
        sel = " or ".join(tests.split())
        env = dict(os.environ, PYTHONPATH=os.path.join(tmp, "src"))
        r = subprocess.run([PY, "-m", "pytest", "-q", "-rf", "-p", "no:cacheprovider", os.path.join(tmp, "tests", "test_two_flow.py"),
                            "-k", sel], cwd=os.path.join(tmp, "tests"), env=env, capture_output=True, text=True)
        import_check = subprocess.run([PY, "-c", "import sys; sys.path.insert(0, %r); import fluvtree; print(fluvtree.__file__)"
                                       % os.path.join(tmp, "src")], capture_output=True, text=True).stdout.strip()
        assert import_check.startswith(tmp), import_check
        print(what)
        print("   ", tests, "->", r.stdout.strip().splitlines()[-1])
        for line in r.stdout.splitlines():
            if line.startswith("FAILED"):
                print("       ", line.split(" - ")[0].split("::")[-1])
    finally:
        shutil.rmtree(tmp)
