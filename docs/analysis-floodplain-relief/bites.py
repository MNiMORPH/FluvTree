import subprocess, sys
P = "src/fluvtree/solvers/evolving_channel.py"
ORIG = open(P).read()
T = "tests/test_floodplain_relief.py::"
breaks = [
 ("relief 0 path: log floor 1e-12 -> 1.1e-12", [("self._face_log_floor = 1e-12", "self._face_log_floor = 1.1e-12")], "test_relief_zero_is_bit_identical_to_4143c3c"),
 ("load by 16 points over the whole range (before 7fdaab1)", [('''            dk, wk = _wet_bands(np.asarray(h - Hp, float).reshape(-1), rel)
            qk = np.where(wk > 0, c._unit_sediment_discharge(
                dk, np.broadcast_to(np.asarray(S_p, float).reshape(-1), dk.shape)), 0.0)
            Qf = self.intermittency * W * (wk * qk).sum(axis=0).reshape(np.shape(h))''', '''            xg, wg = _GAUSS_16
            dk = np.maximum((h - Hp)[None, :] - rel * xg[:, None], 0.0)
            qk = np.where(dk > 0, c._unit_sediment_discharge(
                np.where(dk > 0, dk, 1.0), np.broadcast_to(S_p, dk.shape)), 0.0)
            Qf = self.intermittency * W * (0.5 * wg[:, None] * qk).sum(axis=0)''')], "test_conveyance_and_load_rise_from_the_lowest_band_as_a_direct_mean_over_the_bands"),
 ("face applies the flat floodplain's law", [("                elif rel > 0:\n", "                elif False:\n")], "test_the_law_face_carries_the_cells_loads_in_a_uniform_reach"),
 ("face's partial in the depth dropped", [("qR = np.where(on, (wk * qRk).sum(axis=0), 0.0)", "qR = 0.0 * np.where(on, (wk * qRk).sum(axis=0), 0.0)")], "test_the_jacobian_with_relief_matches_differences"),
 ("start at the rectangular depth (before add49bc)", [("                h = self._normal_depth_relief(S, b, np.where(given, zf - zt, np.nan), h)\n            return", "                pass\n            return"), ("                h = self._normal_depth_relief(S, b, np.where(given, zf - zt, np.nan), h)\n            zt =", "                pass\n            zt =")], "test_the_start_with_relief_is_at_the_width_laws_balance_in_normal_flow"),
 ("scaled ratios without relief", [("        s = self._floodplain_relief\n        if s > 0:\n            # a floodplain with relief (``_flow``): the bands' mean depth", "        s = self._floodplain_relief\n        if False:\n            # a floodplain with relief (``_flow``): the bands' mean depth")], "test_scaled_and_plain_hydraulics_agree_with_relief"),
 ("two-flow dg2 halved", [("dg2 = np.where(wet, 2.0 * Kr_f ** 2 * ratio * dratio, 0.0)", "dg2 = np.where(wet, 1.0 * Kr_f ** 2 * ratio * dratio, 0.0)")], "test_the_two_flow_rows_with_relief_match_differences"),
 ("two-flow geometry without relief", [("            dA_f = W\n            s = self._floodplain_relief\n            if s > 0:", "            dA_f = W\n            s = self._floodplain_relief\n            if False:")], "test_two_flows_in_normal_flow_over_banks_with_relief_split_by_conveyance"),
 ("face refuses relief (before 70a23fa)", [("            c, e, ka = self.closure, self._face_log_floor, self._face_kappa\n            rel = self._floodplain_relief", "            c, e, ka = self.closure, self._face_log_floor, self._face_kappa\n            rel = self._floodplain_relief\n            if rel > 0:\n                raise NotImplementedError(\"_face_rule 'law' with floodplain relief\")")], "test_a_run_with_relief_takes_its_steps_and_conserves_bed_material"),
]
try:
    for what, reps, test in breaks:
        s = ORIG
        for a, b in reps:
            assert s.count(a) == 1, (what, a[:60])
            s = s.replace(a, b)
        open(P, "w").write(s)
        r = subprocess.run([sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider", T + test],
                           capture_output=True, text=True, env={"PYTHONPATH": "src", "PATH": "/usr/bin:/bin"})
        last = [l for l in r.stdout.splitlines() if "passed" in l or "failed" in l][-1]
        err = [l for l in r.stdout.splitlines() if l.startswith("E ")][:1]
        print("%-55s %-80s -> %s | %s" % (what, test[:80], last.strip(), err[0][:150] if err else ""), flush=True)
finally:
    open(P, "w").write(ORIG)
