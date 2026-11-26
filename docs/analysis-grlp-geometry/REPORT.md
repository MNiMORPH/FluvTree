COMPLETE

# GRLP channel geometry vs. slope: analysis log

## Sources checked
- READ: GRLP docs/theory.md, docs/hydraulic_radius_correction.md (h in code is hydraulic radius; b of Eq. 16 is wetted perimeter; validity floor b/h >= 2).
- READ (pdftotext): Wickert & Schildgen 2019 Eqs. 4-9, 14-16, App. B; corrigendum (B only as 1/B prefactor). Verified: h = R(1+eps)tau*_c D/S (Eq. 9), b = k_b Q S^(7/6)/D^(3/2) (Eq. 16), k_b = 2.61, eps = 0.2.
- READ: grlp/grlp.py basic_constants, bedload_lumped_constants, compute_channel_width, compute_flow_depth (diagnostic only; D "needed only to resolve width and depth").
- READ: FluvTree-backwater docs/DESIGN-thalweg-and-floodplain.md Sect. 1-2b.
- Skill fluvial-geomorphology loaded.

## Finding log
- geom.py / out_geom.txt: first pass (verbose). Case A with D = 0.05 m gives b/h < 1 (b 1.9 m, h up to 3.6 m): outside the theory's own b/h >= 2 fence. Rerun with D = 0.02 m in geom2.py.
- geom2.py / out_geom2.txt: compact tables, three cases, base-level +-5, +-20 m, supply x2, x0.5. Steady thalweg z-h monotonic in all three. Steady width is UNIFORM downstream even with Q growing 17x (b = Q_s/(k_qs I), Q_s uniform at steady state, D uniform); depth grows as 1/S.
- Base-level rise: where z slope passes through zero, h -> hundreds to thousands of m, b -> cm; thalweg "pool" exceeds the rise. Sediment is imported through the base-level node while slope there is adverse (cumulative outlet export negative).
- Volume ratios: channel void change / B dz <= 0.017 in all snapshots; bank-height term (B-b)|dh| / B dz is O(0.1-50) early (t <= 1e-3 T_eq), < 0.15 by 0.1 T_eq, ~1e-3 at T_eq.
- stab.py / out_stab.txt: (1) cosine bed perturbations (a = 0.1 m, wavelengths 400 to 3.3 km) decay at the linear rate kappa k^2, amplitude ratio 0.3679 to 0.3957 against exp(-1) = 0.3679 (the 3.3 km mode is 6.6 nodes per wavelength, so its excess is discretization); (2) 30 % discharge cut downstream of the midpoint relaxes monotonically (z - z_final never changes sign), final state steeper (0.00684 vs 0.00500), shallower (0.717 vs 0.980 m), same width (97.2 vs 96.4 m); (3) frozen-width sensitivity dlnQs/dlnS = 6.308 against 7/6 with free width; frozen-width transport stops at slope x 0.7707.
- parker_cmp.py / out_parker.txt: GRLP geometry at Parker et al. (2007) slopes: b is 0.30 to 0.95 of their bankfull width, h is 1.06 to 1.72 of their depth (Q 10-1000 m3/s, D 0.02-0.1 m).

## Literature checked
- Parker et al. 2007 JGR (FULL TEXT, dl_parker/): Eqs. 10a-c B~ = 4.63 Qh^0.0667, H~ = 0.382 Qh^0.0004, S = 0.101 Qh^-0.344; 72 reaches; mean tau*_bf = 0.0489 (Eq. 32); tau*_bf rises with slope (Mueller et al. 2005: 1.91 S + 0.037, their Eq. 51).
- Pfeiffer et al. 2017 PNAS (PMC full text via fetch summary): tau*_bf/tau*_c 2.35 (West Coast, n = 96) vs 1.03 (elsewhere, n = 245), with tau*_c = 0.15 S^0.25; 341 reaches.
- Popovic et al. 2021 PNAS (arXiv 2203.03758 via fetch summary): laminar laboratory rivers; raising Q_s at fixed Q_w "makes the river wider and shallower"; predicted slope rises almost linearly with Q_s; bed stress capped about 22 % above critical.
- Phillips et al. 2022 Nat. Rev. Earth Environ. (FULL TEXT accepted ms., dl_phillips/): Parker eps ~ 0.2 depends on closure choices; measured-threshold subset gives tau_bf = 1.19 tau_c, scatter tau_c to 2 tau_c; slope adjusts over millennia, width and depth over decades.
- Dunne & Jerolmack 2020 Sci. Adv. (FULL TEXT, dl_dunne/): geometry adjusts to the threshold of the most resistant material lining the channel; Q_s enters only through slope.
- Parker 1978 and Phillips & Jerolmack 2016: NOT read directly; known here only through Phillips et al. 2022 and W&S 2019. UNVERIFIED at source.
- Dead ends: planetarygeoscience.uchicago.edu (certificate error; sseh.uchicago.edu worked); WebFetch could not parse PDFs (read with pdftotext instead).
- McNab et al. 2023: grep only; gain and lag rest on the linearized diffusivity and "assumption of an equilibrium channel width" (line 397). McNab 2025 and Ruby 2026 not read.

## Conclusions (see the handback report for the full text)
1. No positive feedback in GRLP. The narrowing is already the 7/6 exponent (Q_s = q_s b, q_s pinned, b ~ S^(7/6)); depth never enters the mass balance. Response is diffusive and verified stable.
2. Thalweg z - h is monotonic at steady state; it goes adverse only where slope rises downstream over less than a backwater length h/S (base-level steps), and h diverges where a base-level rise reverses the slope.
3. Channel void change is <= 0.017 of B dz in every snapshot. The bank-height term (B - b) dh is O(0.1-50) of B dz for t <= 1e-3 T_eq and < 0.15 by 0.1 T_eq; it scales as (h/S)/(perturbation length).
4. Narrow-and-deepen holds only at fixed D. Field data (Parker et al. 2007) show depth independent of slope at fixed Q, with grain size carrying the slope change.
5. For z and Q_s it does not matter (D cancels; conservation is exact if z is the section-mean elevation). It matters for diagnosed b and h, and for backwater, thalweg or floodplain extensions.
