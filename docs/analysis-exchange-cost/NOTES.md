# A dissipative lateral exchange in two flows (flow_parts="two")

STATUS: IN PROGRESS

Branch feature/exchange-cost (worktree ~/models/FluvTree-exchange-cost), from feature/dynamic-width at
493d785. Asked (AW, 2026-12-08): "Try your idea. Also consider the full drag along the integrated
route: not an ideal energy surface. Lateral motion always costs energy without gaining any." And:
"Maybe there is a more generalizable way to do this so we don't need special cases."

## Log (newest at the end)

- 2026-12-08: started. Read docs/analysis-two-flow, analysis-creek-backflow,
  analysis-floodplain-row-at-level; the two-flow rows in src/fluvtree/solvers/evolving_channel.py.
- 2026-12-08: built (commit c07c16c), switch off by default; default hashes A, B, C (default_hash.py,
  the option-B notes' script) equal at 493d785 and here: hash_before.out, hash_after.out.

## 1. The formulation as built (each choice a proposal for AW)

Switch `exchange_cost` (class attribute): None (default, the rows as they were) or "dissipative".
`_exchange_terms` (a check): ("head", "route") by default; either alone for measurement.
Over each reach whose two ends are states, dQ = w Q_f(below) - Q_f(above) crosses into the floodplain
(w the reach's share of the discharge below; 1 off junctions). Each part's row gains a head T_p on the
side of its friction (row: ... - L (friction) - T_p):
1. "head", the receiving part pays the deficit, no regain: the part r that receives (floodplain where dQ
   > 0, channel where dQ < 0) raises the water it takes from the other part's velocity head to its own,
   T_r = |dQ| max(u_r^2 - u_s^2, 0) / (2 g u_r A_r), u the reach means (signed) of each part's
   velocity, A_r the receiving part's mean area; an excess is lost, as the rows already lose it. So the
   loss of energy flux by the crossing water is |dQ| |H_c - H_f| >= 0 in every direction. Continuous
   (as u_r -> 0 the numerator vanishes first); kinks at dQ = 0 and u_r^2 = u_s^2.
   Against the literature (LITERATURE.md): the EDM and the ISM carry the inflow's momentum,
   q (u_L - U) / (g A) (Bousmar 2002, eq. 4.6-4.7, full text; Kaddi, Proust et al. 2024, full text),
   which for the receiving channel is this deficit plus a Borda term (u_r - u_s)^2 / 2g, and for the
   receiving floodplain a GAIN; "no regain" (AW) drops that gain. Mine charges the deficit only: the
   least that forbids creating energy. PROPOSAL; the momentum form is a one-line change if preferred.
2. "route", AW's drag along the integrated route: the crossing water's lateral discharge |dQ| / L is
   spread evenly over each part's width (each part carries its discharge evenly over its width, so it
   gains or loses water evenly), so it falls linearly from the bank to the valley wall over the
   floodplain (half its width each side: PROPOSAL, channel in the middle) and to the channel's center
   over the channel, at lateral velocity v = discharge / depth. Its added bed-friction power per unit
   length and weight, P = sum_p K_p^-2 d_p^(-1/3) w_p [(u_p^2 + v_0,p^2/3)^(3/2) - |u_p|^3],
   v_0,p = |dQ| / (2 L d_p) (the mean over the width of |V|^3 - |u|^3, V = (u, v), exact to second
   order in v/u, 23 % low when u = 0: PROPOSAL), K the parts' own resistance coefficients without
   Debord's factors (PROPOSAL). Charged to the parts in proportion to their discharges, each losing in
   its own flow direction: T_p = L P Q_p / (Q_c^2 + Q_f^2) (sum Q_p T_p = L P; never divides by a
   part's own discharge, which can pass through zero: PROPOSAL). No free parameter.
Reaches that end on a level (the outlet's, the level junction's last) carry no term: their lower end is
not a state. Jacobian exact by forward differentiation (`_Fwd`, four derivative rows per reach).
Refused: a floodplain with relief (its route is taken flat), evolve's coupled system.

## 2. The general form: which special cases it removes (answer: none of the structural ones)

The term is general (every reach, mouths not special). It does not change the system's order or its
characteristic directions: two rows, two unknowns per node, the split mode still decaying DOWNSTREAM
(docs/analysis-two-flow decision 2). So:
- the heads' split condition L(S_f - S_c) = 0 stays (uniform flow has dQ = 0, so equal friction slopes
  is still its equilibrium); the ISM does the same, "it is necessary to inject an inflow hydrograph in
  each of the sub-sections" upstream, a single level downstream (Kaddi et al. 2024, full text read);
- the floodplain row owned by the node below, and its share-weighted sum at a junction (the
  floodplain's energy-flux balance there), stay for the same reason;
- the outlet's and the level junction's channel-only rows stay: the level section has no state
  (option B measured, failing where its split passes zero);
- the friction weights (mirror gone already; split, modal) are discretization, untouched.
A form that would set the split locally needs an exchange LAW (dQ/dx from a lateral water-surface
difference across the route, i.e. two water surfaces and a third unknown per node); not built, a
proposal: it raises the order rather than lowering the special cases.
