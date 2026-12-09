"""Step 2 (3): each test of tests/test_rock_under_alluvium.py fails with its
mechanism reverted. For each case, src/fluvtree/solvers/finite_volume.py is
written from a saved copy (the argument) with one change, the named tests are run,
and the file is restored from the copy. Run from the worktree root:

    cp src/fluvtree/solvers/finite_volume.py /some/where/fv_backup.py
    /home/awickert/anaconda3/bin/python docs/analysis-door3/bite_tests.py /some/where/fv_backup.py
    git status --short src          # must be empty
"""
import subprocess, shutil, sys
SRC = "src/fluvtree/solvers/finite_volume.py"
BAK = sys.argv[1]
T = "tests/test_rock_under_alluvium.py::"
cases = [
 ("cover 1 at every h (bare rock passes alluvium)",
  "        return -np.expm1(-h / self.floor_scale), e / self.floor_scale",
  "        return np.ones_like(h), 0.0 * e",
  ["test_bare_rock_reaches_the_stream_power_steady_state", "test_bare_rock_backward_euler_is_the_stream_power_sweep"]),
 ("no exposure factor (thick cover incises)",
  "        exposure = np.exp(-(z - z_r) / self.floor_scale)\n        c = self._rock_K",
  "        exposure = np.ones_like(z)\n        c = self._rock_K",
  ["test_thick_cover_is_the_solver_without_rock"]),
 ("derivative step of the flux changed (path without rock)",
  "        dS = 1e-7 * np.abs(S)", "        dS = 1.1e-7 * np.abs(S)",
  ["test_without_rock_the_path_is_bit_identical"]),
 ("alluvium row stores V(z), not V(z) - V(z_r)",
  "        return np.concatenate([self._stored_volume(z) - self._stored_volume(z_r),",
  "        return np.concatenate([self._stored_volume(z),",
  ["test_mixed_reach_conserves_the_alluvium"]),
 ("receiver term of the rock row dropped from J",
  "        vals += [a_r / dt, dE_dz, dE_dzd[has], dE_dzr]",
  "        vals += [a_r / dt, dE_dz, 0 * dE_dzd[has], dE_dzr]",
  ["test_jacobian_blocks_match_finite_differences"]),
 ("incision linear in S (the rule before)",
  "        Sp, dSp = _positive_part(S_face[f], self.rock_slope_band",
  "        Sp, dSp = (lambda S, eps: (S, np.ones_like(S)))(S_face[f], self.rock_slope_band",
  ["test_rock_is_not_raised_under_an_adverse_slope"]),
 ("Jacobian in the band: the hard positive part's derivative",
  "        np.where(inside, (S + eps) / (2.0 * eps), (S > 0).astype(float))",
  "        (S > 0).astype(float)",
  ["test_jacobian_blocks_match_finite_differences"]),
 ("rock law on the closure's discharge, rock_discharge ignored",
  "        self._rock_Q = (np.concatenate(self.Q) if self.rock_discharge == \"Q\" else",
  "        self._rock_Q = (np.concatenate(self.Q) if True else",
  ["test_rock_law_on_drainage_area_is_stream_power",
   "test_whitewater_like_reach_converges_with_the_rock_law_on_area"]),
 ("base_level's z_bl not taken as the history's",
  "            self._read_at_step = self._read_at_step[:2] + (self.z_bl,) \\",
  "            self._read_at_step = self._read_at_step[:2] + (None,) \\",
  ["test_base_level_in_time_keeps_the_bdf2_history"]),
 ("no BDF2 safeguard",
  "                if rock is not None and c:", "                if False:",
  ["test_bdf2_does_not_take_the_alluvium_below_the_rock"]),
]
for name, old, new, tests in cases:
    s = open(BAK).read()
    assert s.count(old) == 1, name
    open(SRC, "w").write(s.replace(old, new))
    try:
        r = subprocess.run([sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider"] + [T + t for t in tests],
                           capture_output=True, text=True, env={"PYTHONPATH": "src", "PATH": "/usr/bin:/bin"})
        print("%-60s %s" % (name, r.stdout.strip().splitlines()[-1]))
    finally:
        shutil.copyfile(BAK, SRC)
