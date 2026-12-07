# Gabel, Tucker and Campforts (2024): bedrock incision in near-threshold gravel-bed rivers

Status: reading note, 2026-12-07, for `feature/erodible-floor`. AW: "Vanessa used GRLP to fuel her work, and now I think
it's time that we use her work to fuel what we do here."

Source: Gabel, V., Tucker, G. E. and Campforts, B. (2024), A mathematical model for bedrock incision in near-threshold
gravel-bed rivers, Earth Surface Processes and Landforms 49(13), 4168-4186, doi:10.1002/esp.5957 (open access, CC BY).
I read pages 1-15 of the PDF (NOAA repository copy) on the rendered pages, and missed the supporting information
(Appendices A-C: notation, the derivation of Eq. 21, the nondimensionalization). Code: Landlab `GravelBedrockEroder`
(G. Tucker), `src/landlab/components/gravel_bedrock_eroder/gravel_bedrock_eroder.py` on landlab master, read by an
agent. The paper's own runs are 1D, 50 km at 500 m, forward Euler, constant base-level fall.

## The model (equation numbers are the paper's)

- Total elevation = bedrock + coarse sediment thickness: d(eta)/dt = d(eta_b)/dt + dH/dt (2). H is the gravel (bed load)
  only; fines leave as wash load.
- Valley width B = k_xB x^P_xB (5), and near-threshold channel width b = k_b Q S^(7/6) / D50^(3/2) (6), k_b = 2.61
  s/m^(3/2): both from Wickert and Schildgen (2019). Q = r A (7); Hack's law A = x^2 / 3 (8).
- **Bedrock exposure** alpha = exp(-H / H*) (9), after Shobe et al. (2017). H* scales with bed roughness.
- **Gravel flux** Q_s = k_Qs I Q S^(7/6) (1 - alpha) (10), with k_Qs = 0.041 and I = 0.01: GRLP's law times the cover.
- **Plucking** E_p = K I (Q / B) S^(7/6) alpha (15). It follows from E_bf = p (tau*_b - tau*_c) alpha (11) at a
  near-threshold excess, times I and b/B, with Eq. 6 for b. K, the "pluckability", has units 1/L.
- **Abrasion** E_a = zeta (Q_s / B) alpha (16), after Chatanantavet and Parker (2009); zeta in 1/L. Abraded material is
  fines and is not tracked.
- Bedrock lowering E_b = E_p + E_a (17); d(eta_b)/dt = U - E_b (3).
- **Attrition** of the gravel load psi = beta Q_s (18), with beta in 1/L. By default beta = zeta. Attrition lowers the
  volume, not D50.
- **Lateral supply** q_L from tributaries: E_b gamma x / 3 without attrition, (E_b gamma / beta)(1 - exp(-beta x / 3))
  with it (19).
- **Sediment mass** dH/dt = -1/((1 - phi) B) (dQ_s/dx + beta Q_s - K I Q S^(7/6) alpha gamma - q_L) (20). gamma is the
  fraction of plucked rock that becomes gravel (default 0.5).
- **Steady state** (single thread, no tributaries, zeta = beta): S follows Q^(-6/7) times a factor in U B, beta, K and k_Qs
  (21). The dimensionless groups are U/(I r), B beta, K/beta, k_Qs and gamma, with scales H*, 1/beta and H*/(I r) (22).
- Results: slope-area scaling near a power law; concavity not uniform, because the profile runs from tools-dominated
  headwaters to cover-dominated reaches below; widths and depths on the Phillips et al. (2022) gravel-bed trends.
  Q_s/Q_c = 1 - alpha rises to about 0.8 and stays there: with rock uplift the river is "transport-dominated" but never
  fully transport-limited. With negligible attrition (1/beta much longer than the river) the profile goes straight and
  the channel wide and shallow (their Fig. 5).

## What it means for FluvTree

- **The alluvial half is already here.** On `feature/valley-wall-width`, `DiffusionSolver(width_mode=..., floor_scale=H)`
  with `z_floor` multiplies each face's capacity by g(h) = 1 - exp(-h/H), with h the alluvium over the floor. That is
  Gabel's (1 - alpha), with H the same H*. GRLP's law, valley-width mass conservation and porosity are Gabel's base.
- **Attrition is here too.** `gravel_attrition` (Sternberg, a fractional loss per km, `fluvtree.common.gravel_attrition`)
  is beta Q_s.
- **Missing is the rock:**
  - lowering `z_floor` at E_b = alpha (K I Q S^(7/6) / B + zeta Q_s / B);
  - returning gamma times the plucked volume to the bed-material budget as a source;
  - sending abraded rock out as fines.
  - The slope in E_p is the surface slope, as in the Landlab code (topographic slope).
- **This replaces my first sketch** of an erodible floor that used FluvTree's n = 1 `StreamPower` with exposure
  exp(-h/H). Gabel's plucking has the same form, with S^(7/6) for S and the 1/B and I factors, and it adds abrasion with
  tools and cover, and the sediment it makes. Per-node K (`StreamPower`, b93b476 and 2db94de) still serves: K follows the
  rock unit.
- **Two notes from the Landlab code:**
  - It is explicit, forward Euler, with sub-steps limited by sediment exhaustion and slope reversal, a floor of 0.01 yr on
    the sub-step, and discharge in m3/yr.
  - In 2D the 1/B becomes the flow length over the cell area.
- **Gravel, not sand.** The width law and transport law are gravel's (S^(7/6), D50 = 1 cm in their runs). For the sand-bed
  Whitewater the same structure applies with the sand closure, but plucking's S^(7/6) then has no derivation: E_p comes
  from excess Shields stress at a near-threshold bed, which holds for gravel. Whether to keep plucking in that form for
  sand, or to drive it by bed stress from the sand closure, is AW's choice.
