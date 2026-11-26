# Note: does GRLP's "narrow and deepen as slope falls" matter?

Status: **analysis by a delegated agent, 2026-11-26, at AW's request; not reviewed by AW.** The scripts and their
outputs are in `docs/analysis-grlp-geometry/` (`geom.py`, `geom2.py`, `stab.py`, `parker_cmp.py`; the agent's log is
`REPORT.md` there). The numbers below are the agent's, from those scripts, except the three marked "checked", which
were recomputed in the session. The statements about the literature are the agent's reading of the papers named and
have not been checked again.

AW's question: "In normal GRLP, if shear stress drops through a reach, then what the channel actually does is it
narrows and deepens, which should further decrease the slope. So this actually might be unrealistic in regular GRLP."

## Findings

1. **For what GRLP evolves (`z` and `Q_s`) it does not matter.** The bed stress is pinned at `(1 + epsilon)` times
   critical, so no stress drops; what falls is slope, and with it capacity. The narrowing *is* the 7/6 exponent of
   the transport law, not an effect on top of it, and depth never enters the mass balance. The linearized equation is
   a diffusion with positive diffusivity. In runs, small perturbations decayed at the linear rate (0.3679 of their
   amplitude after one e-folding time, for wavelengths from 400 km down to 36 km), and a 30 % cut in discharge
   relaxed with no overshoot. Grain size cancels in `Q_s`, so the profile, its concavity, the response time, gain and
   lag are the same whether a river meets a lower slope by narrowing and deepening or by fining.
2. **The channel's cross-section barely changes with slope:** `b h` goes as `Q S**(1/6)`. Slope times 0.8 gives width
   times 0.7708, depth times 1.25, and area times 0.9635 (checked). The sediment implied by that change was at most
   0.0168 of the valley storage change in any snapshot.
3. **The bank height is where sediment goes missing, at short scales.** If the floodplain must stand one depth above
   the bed, the volume `(B - b) |dh|` rivals or exceeds `B |dz|` early in a transient (ratios of 0.2 to 56 in the
   cases run) and is small late (about 2e-4 to 2e-3 at equilibrium). The ratio scales as `(h / S)` over the length of
   the perturbation. If `z` is read as the section-mean elevation, GRLP's balance is exact and only item 2 remains.
4. **The implied thalweg, `z - h`, is monotonic at steady state but not in transients.** It goes adverse where slope
   increases downstream over a length shorter than `h / S`. After a step rise in base level the diagnosed depth
   diverges where the slope of `z` passes through zero (hundreds to thousands of meters in the cases run), until the
   reversed reach fills.
5. **The diagnosed geometry is the weak part.** Depth growing as `1/S` holds only at fixed grain size. In the
   compilation of Parker et al. (2007), as the agent read it, bankfull depth is nearly independent of slope at fixed
   discharge and grain size carries the change. Steady GRLP width is uniform downstream when `Q_s` and `D` are, so
   all of the adjustment to a growing discharge goes into depth.
6. **With the width frozen, the response is far stiffer:** `dln(Q_s)/dln(S)` is 6.3 in place of 7/6, and transport
   stops at 0.7707 of the slope (both checked, from the fixed-width gravel law at the threshold-width state). This
   bites only for forcing faster than the width can adjust.
7. **GRLP imports sediment through its base-level node after a base-level rise** (found by the agent; checked
   independently in the session, 2026-11-26, `analysis-grlp-geometry/grlp_outlet_budget.py`, installed GRLP 2.1.0 from
   the `valley-realism` working tree). Uniform river (Q = 200 m3/s, B = 1,000 m, slope 0.005, 200 nodes at 500 m,
   supply 0.01695 m3/s), at steady state, then base level raised by 20 m:

   | time after the rise | solid volume gained by the reach | supplied at the head | gained / supplied | slope from the outlet node to base level |
   |---|---|---|---|---|
   | 10 yr | 1.5981e7 m3 | 5.3389e6 m3 | 2.993 | -3.530e-3 (adverse) |
   | 110 yr | 6.1433e7 m3 | 5.8728e7 m3 | 1.046 | +2.402e-3 |
   | 1,110 yr | 2.0824e8 m3 | 5.9262e8 m3 | 0.351 | +4.215e-3 |
   | 11,110 yr | 6.7100e8 m3 | 5.9316e9 m3 | 0.113 | +4.759e-3 |

   In the first 10 yr the reach gains three times what the river supplied: two thirds of it entered through the
   outlet, where the raised boundary stands above the bed and the signed flux `k Q S**(7/6)` points upstream
   (-0.01129 m3/s, two thirds of the supply in size). The outlet node rises from 2.5 m to 18.2 m in those 10 yr. The
   cumulative budget is still above the supply at 110 yr. Over the whole response the imported volume is small (about
   1e7 m3 against 6.7e8 m3 gained by 11,110 yr), but it dominates the first decades to a century and it puts the
   early deposit at the wrong end of the reach. A base-level **fall** shows nothing of the kind: the reach exports
   more than it is supplied, as it should (gained / supplied of -3.440 at 10 yr).
   The cause is the boundary condition: a fixed elevation at base level with a flux that follows the sign of the
   slope lets sediment diffuse in from the boundary. `FiniteVolumeSolver` carries nothing up an adverse slope, so its
   outlet face is closed while the bed there is below base level; `DiffusionSolver`, which reproduces GRLP, has the
   same boundary as GRLP and has not been run for this.
   AW (2026-11-26): this is a known consequence of the normal-flow assumption, which the backwater work addresses;
   filed as GRLP issue #26 (https://github.com/MNiMORPH/GRLP/issues/26), labeled `wontfix`, left open.

## What it means for the thalweg and floodplain work

- **The length `h / S` separates the regimes**, and it is the backwater length. For features longer than it, the
  channel's geometry is slaved to slope and costs little sediment, and GRLP's single elevation is sound. For
  features shorter than it, the bank-height volume matters and the thalweg goes adverse: that is where a tracked
  thalweg and a floodplain are needed.
- **Depth diverging as `1/S` is an artifact of a fixed grain size.** A grain size or a threshold that varies with
  slope would remove most of the deepening before any floodplain bookkeeping is needed.
- **A frozen channel is very stiff** (item 6), which bears on the `floodplain=True` mode, where the channel is held.

## Not done

Step changes in base level are grid-dependent at the 500-m spacing used. The effect of using the slope of `z` in
place of the water-surface slope was derived (a dispersive, non-growing term of length `h / S`) and not run.
Parker (1978) and Phillips and Jerolmack (2016) were not read at source.
