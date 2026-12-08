# Run log

- validate.py: 6 combos at 1:1 (sub+sub>sub, sup+sup>sup, sub+sub>sup, sup+sup>sub, ms+ms>sm, sm+sm>ms), dx 1000/100/10, both option sets. Output validate_output.txt. PASS (see REPORT section 3). 13 s.
- ref_checks.py (first version, without the far-500 column): spacing 2 m vs 1 m and junction rules energy/stage/momentum on 10 combos x 2 ratios. 59 s. Found: (i) at 4:1 the 1.6 m2/s tributary is held at CRITICAL depth at its last node under the energy rule in sub trunks (trunk specific energy 0.835 m < its critical 0.958 m); 2-m vs 1-m differs 8.2e-2 there (critical section); (ii) the reference's junction reach (2 m) carries an O(dxr) term: trunk section's friction slope over the gap: sub+sub>sup_4:1 tributary 2 differs 0.88 % between 2 m and 1 m over its backwater. Rerun with a far-500 column: ref_checks_output.txt.
- matrix.py: 64 regime combos x {1:1, 4:1} x dx {1000,100,10} x {floor+fit, defaults} = 768 runs, 2 starts each; all rows in matrix_results.csv; progress matrix_progress.txt. ~6 min. Summary: summarize.py -> summary_output.txt.
- junction_profiles.py: near-junction depths for 9 worst runs -> junction_profiles_output.txt.
- min_junction_friction.py -> min_junction_friction_output.txt (failure F1).
- Note: for runs that did NOT converge the error columns are read from a non-converged state (often the starting normal depth): meaningless, flagged "<-".
- 08:31: solver changed by another session (461c5e3 floor over every range). Moved first matrix outputs to *_before_461c5e3.*; added provenance() to the harness; reran validate, matrix, summarize, ref_checks, junction_profiles, min_* and floor_at_junction on HEAD ea4712b (sha1 5ffccddd3743). Matrix identical to 2e-13.
- floor_at_junction.py -> floor_at_junction_output.txt: switch-off of floor / fit and mu 0.3 on four runs. Dead end of the first version: it called _floor_depth, removed in 461c5e3.
- min_choke.py, min_supercritical_arrival.py (with part b over 192 steep-trunk runs), min_defaults_supercritical.py: outputs saved.
- COMPLETE.
