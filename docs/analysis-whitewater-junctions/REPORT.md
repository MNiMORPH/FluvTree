# The evolving channel on the sand-bed Whitewater: where it stalls, and junctions that hold

COMPLETE (2026-12-07). Session of the Mississippi bedrock work, at AW's request; for the session that carries
`feature/dynamic-width`. Every number below is pasted from a log in `logs/` or from a script's output in that session.
Logs of runs still going when this was written are partial: `south_data_beds`, `bw2_beaver_*`, `bw2_elba_up`,
`bw2_trout_up`.

## Setup

- **Solver:** `EvolvingChannelSolver` at 5777421 (`feature/dynamic-width`), from a read-only copy. Dynamic width;
  sand, `SandClosure(D=0.3e-3, n=0.03)`; intermittency 0.0502.
- **Bank strength 8 Pa: AW's choice** ("8 Pa or so"), after the USGS channel measurements at the Beaver gauge
  (05376800, 82 measurements, `channel-measurements` collection of the Water Data API). A power-law fit over the 22
  measurements above 10 m3/s gives, at Q2 = 95 m3/s, a width of 52.3 m and a mean depth of 1.81 m. The bed stress at that
  depth and the 0.00053 reach slope is 9.41 Pa, so a bank stress of 7.84 Pa at the threshold width. At 8 Pa the model's
  starting channel there (cat 19) is 46.2 to 48.0 m wide and 1.86 m deep. The depth agrees by construction; the width
  is a check.
- **Xi = 0.00404: AW's direction** ("much lower: silty banks, cohesive"). It is the Chippewa's field value
  (`analysis-migration-field-data/xi_output.txt`).
- **k_w = 3.1491e-7 m/(Pa s):** AW's widening time of 10 yr (calendar), at the median node, from the widening note's
  `k_w = b H / (2 m h tau_c T_w I)`. The range over nodes is 7.443e-8 to 7.138e-7.
- **k_n = 1e-3, slowed narrowing at AW's word:**
  - At this k_w the solver finds no equilibrium width with the default `8 Xi`, nor with 1e-2.
  - At 1e-3 the starting width is 0.969 of the self-formed width at the median node (min 0.924, `params8.py`).
  - This uncouples narrowing from exchange.
- **Network:** the nine links of the September example (`examples/whitewater/`).
  - Network JSON: regenerated with the same GRASS commands, `v.stream.networkx` on `sand2`, location `Whitewater`,
    mapset `wwsand`; 7.9 MB, not kept here.
  - `ww_model.py` builds the network. It is the example's file with two changes, each commented:
    1. It no longer loads `~/models/FluvTree/src`.
    2. Each tributary's face into a junction takes the tributary's own reach slope, not the trunk's. With the trunk's
       slope, a 6 m3/s creek had no channel at all.
  - Its setup printout matches the September one line for line.
- **Scripts** take the scratch layout as their first argument: a directory holding `ft_dyn/src` (the solver) and
  `wwdyn/` (these scripts and `wwsand3.json`).

## 1. Every reach alone is steady

`runreach.py`: each of the nine reaches alone, its head supplied at its own head capacity, normal flow at its outlet.
All nine ran 10 steps of 1 yr and 10 of 10 yr, each step in one part, with no channel cut or erased. The largest change
in the last 10-yr step was 0.046 m (`cat*_dynamic.log`).

## 2. Joined, the starting state overloads every junction

Each reach starts on its own DEM reach slope at normal flow, and every head is supplied at its own capacity. The sand
arriving at each junction is then more than the reach below can carry:

| junction | arriving [m3/s] | capacity below [m3/s] | ratio |
|---|---|---|---|
| Elba, into cat 16 | 4.3544e-3 | 2.7100e-3 | 1.61 |
| South Fork, into cat 17 | 5.0559e-3 | 2.5542e-3 | 1.98 |
| Beaver Creek, into cat 19 | 3.1526e-3 | 1.8900e-3 | 1.67 |
| Trout Creek, into cat 20 | 2.4019e-3 | 1.5020e-3 | 1.60 |

The five heads supply 6.87e-3 m3/s in all; the outlet reach carries 1.54e-3.

The junction subsets aggrade below the junction, and bank heights reach 0.000 m there (`J_*.log`). The two short
creeks (Beaver, Trout: 3.6 and 4 km, 0.4 m deep) sit in the trunk's backwater to their heads: the trunk is 1.9 to 2.7 m
deep at a slope of about 5e-4, so h/S is about 3.6 km. Their heads aggrade, go supercritical, and cut and erase channels:

| run | what happened |
|---|---|
| `J_beaver` | failed in year 4: the solver did not converge at any step down to 1.11 s; supercritical in 1 cell |
| `all` (the whole network) | failed at 20 yr: `StepStalledError`, 100 parts, 100 failed solves |
| `J_elba` | ran 110 yr, aggrading 0.44 m per 10-yr step below the junction, with 12 channels cut or erased |
| `J_south` | ran 110 yr, aggrading about 0.5 m per 10-yr step, with no channels cut or erased |

## 3. Small Y networks at the real junctions (`ytest.py`)

Five 100-m cells per branch at the four junctions' real discharges, 200 yr. "Beds" means each tributary's bed meets the
trunk at its own slope. The three starts:

- **data:** every reach on its DEM reach slope.
- **graded up:** the trunk steepened until `k_Qs I Q S^p` carries both heads' supplies.
- **graded down:** the trunk keeps its DEM slope, and the tributaries are graded to share its capacity in proportion to
  their own.

| junction (Q, m3/s) | data | graded up | graded down |
|---|---|---|---|
| Elba (18.6 + 36.5) | 3.165 m change by 20 yr; 1 channel event | 0.011 m in 200 yr; no events; at most 4 parts per step | 0.013 m in 200 yr; no events |
| South Fork (31.4 + 55.8) | 0.490 m by 120 yr; up to 96 parts per step (run still going) | 0.016 m in 200 yr | 0.061 m in 200 yr |
| Beaver Creek (93.6 + 5.9) | 1.843 m by 9 yr | 2.536 m by 30 yr; 26 events | 2.106 m by 30 yr; 34 events |
| Trout Creek (103.3 + 6.1) | 2.661 m by 20 yr; 35 events | 2.984 m by 30 yr; 40 events | 1.497 m by 20 yr; 6 events |

- **Junctions of comparable streams hold once graded,** either way. Grading up needs a trunk 1.7 to 2.2 times steeper
  than the DEM's (Elba 0.00279 against 0.00161). Grading down needs gentler tributaries with smaller supplies (Elba
  0.00185 and 0.00149 against 0.00321 and 0.00258).
- **A creek with about 6 % of the trunk's discharge does not hold, even when graded.**
- A start with the water surfaces meeting, made by raising the whole creek by the difference of normal depths, did not
  build. The solver sets the initial channel by normal flow on the slope of the face to the next node, and a 1 to 2 m
  step over 100 m gives no channel it can hold ("no equilibrium", or "a channel as wide as its valley").

## 4. AW's design: a backwater start from base level (`ybw.py`)

AW (2026-12-07): "have all tributaries in the network be part of a backwater calculation that starts at the downstream
end of the domain (base level) and propagates upstream."

How the start is built:

1. Each reach is graded to its share of the sand, up or down as in section 3.
2. Each reach takes the width law's balance in normal flow at its slope, from the solver on a uniform reach.
3. The water surface is marched from base level up through the junction.
4. Each node's bed is one equilibrium depth below that surface.

The beds then step at the junction while the water surfaces meet. The state goes to the solver with `resume=True`.
Note that `z_bl` is the floodplain at base level; a first batch (`bw_*`, not kept) set it to the bed, and its outlets
cut meters in year 1.

| junction | bed steps at the junction [m] | result |
|---|---|---|
| South Fork, graded down | +0.288 / -0.244 | 200 yr, 0.107 m total change, no events, bank height at least 0.824 m |
| South Fork, graded up | +0.155 / -0.124 | 200 yr, 0.110 m, no events, at most 19 parts per step |
| Elba, graded down | +0.092 / -0.056 | under 0.08 m change to year 7; then the head of tributary 1 (node 0) aggrades 67 cm/yr in year 8, and the 10-yr step at 20 yr stalls (`StepStalledError`) |
| Elba, graded up | +0.067 / -0.039 | the same onset in year 8 (48 cm/yr at node 0); 0.704 m by 20 yr, bank height 0.002 m |
| Beaver Creek, up / down | +0.682 / +1.146 (creek) | the creek fills, bank height 0.000 m by 10 yr |
| Trout Creek, up / down | +1.277 / +2.106 (creek) | the creek fills, bank height 0.000 m by 10 to 20 yr |

**Not understood: the onset at Elba in year 8.** The same graded slopes with beds meeting at their own slopes ran 200
yr in section 3. One difference is the head supply: here it is the closure's `k_Qs I Q S^p` at the graded slope, while
in section 3 it was the solver's own capacity of the head section. A small excess at the head would build slowly and
then overtop. That is not tested.

**Small creeks: a hypothesis, not checked in the code.** `ybw_flow.py` solves the flow alone on the Beaver start (graded
up). The depths stay where the start put them: the creek at 0.421 to 0.437 m, the trunk at 1.039 m, the water surfaces
continuous. But the returned Froude number is 1.12 at the creek's last node, where that node's own depth, width and
discharge give about 0.44. It is 0.78 at two trunk nodes just below, where about 0.33 is expected. The face rule carries
widths between cells as a ratio capped at 2, and here the creek is 15.0 m wide against the trunk's 90.4 m. If the face
mixes the two, the junction faces, not the start, are what the small creeks fail on.

## 5. Aggradation of channel and floodplain together (`aggr_test.py`)

One reach alone, held at its supply for 10 yr, then given twice that supply. The floodplain rises at 55 to 80 % of the
thalweg's rate for Xi of 0.00404, 0.0398 and 0.4 alike (cat 17 at 0.00404: thalweg +1.919 m, floodplain +1.474 m by
90 yr), each step in one part. This is the pre-1964 pattern of Happ's transects.

The post-1964 pattern (floodplains rising over incising beds) needs fines. See `notes/whitewater-fines` (44eb2e4),
`ENHANCEMENT-lakes-and-fine-sediment.md`.

A prescribed `floodplain_source`, as a stand-in for fines:

| run | result |
|---|---|
| `J_elba_fp1` (1 cm/yr) | no channel events to 20 yr; failed at 50 yr: no convergence down to 10.3 s, supercritical in 2 cells |
| `J_elba_fp4` (4 cm/yr) | ran 110 yr |
| `J_south_fp1`, `J_south_fp4` | ran 110 yr |

## For the session that carries this on

1. Build the full network's start by AW's backwater march, graded up or down (AW to choose).
2. Read how the junction face treats a large contrast of width and depth (section 4). Then decide between a
   junction-face change, a start inside `_read_initial_channel` from a backwater solve, or point inflows for Beaver and
   Trout creeks.
3. Find the year-8 onset at Elba in the backwater start: head supply against head capacity first.
4. Fines, after the above.

## Addendum (main session, 2026-12-07): the Froude number of 1.12 at the creek's last node

`ybw_flow_diag.py` (ybw_flow.py with a print of each junction node's section; output
`ybw_flow_diag_beaver_up.out`; Beaver Creek graded up, on feature/dynamic-width at 13b9add):
node 9, the creek's last node, stands 0.010 m OVER its banks (H 0.427 m, h 0.437 m; floodplain area
4.70 m2 on a valley of 500 m). Its channel-only Froude number, Q / (b h) / sqrt(g h), is 0.44; the
1.12 that `solve_flow` returns uses the whole valley as the top width once any water is over the
banks (`top = B` where y > 0), so it is the mean-depth Froude number of a sheet 2 cm deep, not the
channel's. The trunk nodes at 0.78 are the same: water over their banks by less than a millimeter.
So the 1.12 is not evidence that the junction face mixes the creek with the trunk. The node is also
flagged supercritical (its divided-section specific energy falls with depth just over the banks:
the compound-section critical range, where the stability floor acts).
