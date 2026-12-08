STATUS: COMPLETE

# One common source/sink of bed material, solved inside the step, in all three solvers

Worktree `~/models/FluvTree-backwater`, branch `feature/dynamic-width`. Brief from the main session
(2026-12-05); the owner's decisions in it are marked AW, the rest is the main session's proposal.

## Design (as built)

- Fields on the network (segment fields, one value per node, m/s unless said):
  `source` (whole valley floor, the older solvers' field, meaning unchanged), `channel_source`
  (thalweg alone), `floodplain_source` (floodplain alone), `source_channel_fraction` (optional, the
  share of the material of `source` that goes to the channel; absent: b / B, AW).
- Evolving channel: thalweg rises at `U_w + source f B / b + channel_source`, floodplain at
  `U_w + source (1 - f) B / (B - b) + floodplain_source`, with `U_w` the `source_rate` argument
  (uplift and `source_sink` of the process: always by width). A cell with no channel rises at the
  area-weighted sum `U_w + source + channel_source b / B + floodplain_source (B - b) / B`
  (b: the cell's width label).

## Log

### Where the code is

- `RiverNetwork.set_source(rate, seg=None, channel_fraction=None)`, `set_channel_source(rate, seg=None)`,
  `set_floodplain_source(rate, seg=None)` (`src/fluvtree/network.py`); `rate` in the forms of
  `broadcast_rate` (scalar, one value or array per segment, or a function of x); `channel_fraction=None`
  removes `source_channel_fraction` (share by width). Helper `fluvtree.common.rates.elevation_rate(V, A,
  lambda_p) = V / ((1 - lambda_p) A)`; the docstrings say which area to use for each field.
- `EvolvingChannelSolver._read_sources(source_rate)` (read in `evolve`, after `_take_state`),
  `_source_rates(b)`, `source_volume_rate()` (public: what the sources bring [m3/s], so that the change
  of `stored_volume` = supplied - leaving + this); `evolve(..., source_rate=None)`. In `_system`: the
  whole-cell row gets `- dt * mean_rise`, the floodplain row (`F0`, and `F` in the rate form) gets
  `- dt * floodplain_rise`; partials through the width `d[k]["b"]` where the channel's and floodplain's
  own sources differ, and where a share is given.
- `fluvtree.EvolvingChannel(..., uplift=None, source_sink=None)`: summed by `broadcast_rate`, passed as
  `source_rate` each step, not written to the network.
- Older solvers: `UnusedSourceWarning` (`solvers/base.py`) once per solver for each of `channel_source`,
  `floodplain_source`; `_restart_where_changed(Z, forcing)` takes the static source (field plus
  argument, one value per node), so a change of it between steps restarts BDF2.

### Choices beyond the brief (proposals)

1. `source_channel_fraction` may hold NaN at a node: the share there is by width.
2. A process's `uplift`/`source_sink` in the evolving channel is always shared by width, whatever
   `source_channel_fraction` says (that field applies to the field `source` alone).
3. `channel_source` and `floodplain_source` in a cell with no channel: the cell rises at
   `channel_source b / B + floodplain_source (B - b) / B`, `b` the cell's width label (what the
   whole-cell balance gives, no new rule; see "ill-posed" below).
4. Older solvers: a warning (`UnusedSourceWarning`), not the area-weighted sum. The finite-volume
   solver's channel width is on faces, not cells, and is a function of the slope at every iterate
   (self-formed below the valley width); taking `(cs b + fs (B - b)) / B` would make a static source
   dynamic, with partials through the width law. Not clean, so not done. `source_channel_fraction` is
   not warned about there: the mean rise of the floor is `source` whatever the share.
5. The source partials enter the Jacobian only where they are non-zero, so a run without them keeps
   its matrix, and its result, to the bit (adding zero entries reordered the sums of duplicates in
   the sparse matrix and moved the dynamic run by 4.03e-10 m).
6. The stream-power (advection) solver is untouched: it reads `source`, ignores the two new fields
   silently.

### Checks (commands from the worktree root; outputs beside each script)

- `PYTHONPATH=src:tests python docs/analysis-common-source/no_flow_check.py` (no discharge, no supply,
  U = 1 mm/yr, T = 100 yr, one step): `source` U raises thalweg and floodplain by U T to
  0.99999999999994316 to 1.0000000000002274 of it (rounding of 500-m elevations), width change 0;
  `channel_fraction 1`: floodplain 0, thalweg / (U T B / b) - 1 at most 2.2e-14; fraction 0.3:
  1.79e-13 and 1.8e-13; `channel_source`, `floodplain_source` (and a floodplain sink) each move their own
  surface by U T (same ratios), the other by 0.
- `budget_check.py` (flow, Xi 0.1, k_w 1e-4, 4 steps of 250 yr): |store change - budget| at most
  2.0e-2 m3 against changes of 2.3e6 to 1.2e7 m3 (relative 1.8e-13 to 5.5e-9), bound of the existing
  test 32.83 m3; sink, explicit share, channel + floodplain, uplift all within it.
- Uplift through the argument against the field `source`: identical to the bit (test; and the budget
  rows of the two cases print the same digits).
- `steady_uplift.py` (process, `uplift` 1 mm/yr, 26 cells, Xi 1, k_w 1e-2, steps to 1.1 Myr): outflow
  9.532061754e-03 against supply + U (1 - lambda_p) area 9.532061756e-03, relative -2.218e-10; mean
  slope 0.005005 -> 0.005239. `source_volume_rate` 1.057539683e-03 = U (1 - lambda_p) area.
- `jacobian_check.py`: what the sources add to the Jacobian against central differences of what they
  add to the residuals: 2.83e-6 (by width), 2.63e-6 (fraction 0.8), 1.51e-6 (channel + floodplain).
  Floor, not the source terms: the same at central steps of 1e-6 and 1e-7 of h (2.83e-6 / 2.77e-6),
  rising at 1e-5 and 1e-4 (truncation). It is the solver's own forward difference of the width
  (`_section_with_partials`, step 1e-7 h), which the source partials multiply.
- `bit_identity.py` run on HEAD (fbe9cc4, `git archive` into the scratchpad) and on the change: twelve
  runs (FV and diffusion: none, uplift, source_sink, field, field + uplift; evolving channel dynamic and
  fixed width) identical to the bit.
- `bites.py`: each part undone in a copy, the new tests run against it: sources out of `_system`: 14
  fail; source partials out of the Jacobian: the 2 Jacobian tests with width-dependent terms fail;
  warning off: 2 fail; source left out of the BDF2 restart: 2 fail. The setter and process tests
  fail without the change by AttributeError / TypeError.
- `overfill_check.py`: a channel source that would fill the channel twice in the step and a floodplain
  sink that would take it below the thalweg: with no flow the channels fill (or the floodplain falls to
  the thalweg), all 101 cells are erased in 2 parts, the store meets its budget to 4 m3 in 8e6; with
  flow (Xi 0.1) the exchange carries the change to the other store, bank height 0.583 to 0.606 m (start
  0.589), 1 part.
- Full suite: 622 passed, 0 failed (603 before + 19 new).

### Ill-posed or open

- A cell with no channel has no channel or floodplain apart: `channel_source` there is spread at
  `b / B` of its rate with `b` the label (after an erasure, the width it had, at most 0.99 B), so how
  much material it brings depends on a label. Not invented away; for AW.
- A sink does not form a channel: births need more bed material leaving by the faces than arriving
  (`_net_accepted`), which a sink does not change.

### Commits

b960177 setters and elevation_rate; d198fe6 evolving channel solves the sources; 4101301
EvolvingChannel uplift and source_sink; 3fe297a UnusedSourceWarning in the older solvers; then the BDF2
restart on a change of source, the changelog, and these notes. Each committed with the full suite
passing (604, 616, 618, 620, 622).
