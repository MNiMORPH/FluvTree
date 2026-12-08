# The lateral exchange's cost on a floodplain with relief (flow_parts="two")

STATUS: IN PROGRESS

Branch feature/exchange-with-relief (worktree ~/models/FluvTree-exchange-relief), from
feature/dynamic-width at 01bd858. Asked (AW, 2026-12-08): "Die Ueberflutung von Auen erfolgt zuerst in
Senken. Dafuer kommt tatsaechlich nicht diese duenne Folie, sondern sie sind dicker und dafuer mit
weniger [Ausdehnung]." Then: "Ich glaube, wir koennen dafuer diese Aue parametrisieren." Then:
"Perhaps this can be your tapering of flow resistance with shallower flows."

## Log (newest at the end)

- 2026-12-08: started. Read docs/analysis-exchange-cost/NOTES.md, analysis-floodplain-relief/NOTES.md;
  `_exchange_two`, `_geometry_two`, `_flow`, the scaled shape ratios.
- Checked: J(a) = (3/8) a 1F1(1; 11/3; -a) (scipy.special.hyp1f1) against scipy quad of its integral,
  a from 1e-8 to 3e3 (120 values): largest relative difference 1.8e-15.
