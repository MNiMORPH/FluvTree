# Why the solves fail, law by law (2026-11-28)

AW, 2026-11-28: "Diagnose all of the laws that you have tried with knowledge about the solver that you're using.
See if you can find a reason why the numerics failed on one versus the other. Note that this could be related to
the Newton solver and parts of the numerics, and or it could be related to the actual computed fluxes."

**What exists.** A census of every failed solve under seven laws (`diagnose.py`, `diagnose_<law>.txt`), a scan of
the residual along Newton's direction at two failed solves of the sharp law (`line_scan.py`,
`line_scan_wong_parker_{0,4}.txt`, `width_probe.py`), and a switch experiment that puts the taper on one flux at a
time (`hybrid.py`, `hybrid_*.txt`). Same run throughout: gravel test river, supply doubled, Xi = 0.01, 1-yr steps
halved on a failed solve, banks widening in 1e-6 yr. Solver 5bfed84 (flow, transport and Newton as at 147460a).
`diagnose.py` repeats the solver's Newton iteration line for line and is checked against it bit for bit on the
first 40 solves of each run.

## Measured

**1. Census (330 s each, seven run together).**

| Law | Reached | Failed solves | First failure | Where the largest residual is | How the failed solves end | What the full Newton step would flip (no-descent failures) |
|---|---|---|---|---|---|---|
| Wong and Parker, sharp | 8.894 yr | 221 | 0 yr | head cell, 218 of 221 | no descent 178, 50 iterations 43 | water on or off a floodplain 84, nothing 70, bank at one grain 27, width floor 4 |
| tapered, m = 7.5 | 891.415 yr | 399 | 820 yr | cells 2 and 3 (327 of 399), floodplain row 323 | no descent 387, 50 iterations 12 | bank at one grain 324, nothing 22, width floor 8 |
| tapered, m = 14.2 | 636.876 yr | 227 | 0 yr (9), then 218 in the last quarter | head cell 200 | no descent 224 | nothing 191, bank at one grain 22, width floor 11; 211 of 227 cycle between active sets |
| Parker (1990) | 651.720 yr | 136 | 0 yr (7), then 129 in the last quarter | cells 0 and 1 (127) | no descent 117, 50 iterations 19 | width floor 56, nothing 39, bank at one grain 18 |
| Wilcock and Crowe (2003) | 2,000 yr (end) | 8 | 0 yr (3), 13.9 to 14.9 yr (5) | head cell, 8 of 8 | no descent 6, 50 iterations 2 | water on or off a floodplain 2 |
| gamma average, shape 7.49 | 2,000 yr | 1 | 0 yr | head cell | 50 iterations | |
| gamma average, shape 3.69 | 2,000 yr | 0 | | | | |

Solves that converge take 2 to 3 iterations at the median under every law.

**2. The Jacobian** (first three failures of each kind, each law; solver's against differences of the residual).
Sharp law: mismatch 8e-5 to 3e-4 against a largest entry of 17 to 22, with one exception below; a Newton step
built from the differenced Jacobian finds no descent either, or only at dampings of 1e-6 to 5e-4. So the failures
of the sharp law are not a wrong Jacobian. Two cases where differences disagree strongly: (a) sharp law, t = 0,
dt = 1/16 yr: 7.6e6 against 2.0 in the head cell's energy row, which is a jump of the residual and not a slope
(item 4); (b) tapered, t = 820 yr: 355 against a largest entry of 403, energy row of cell 11, whose width is at its
lower bound (0.2 m). Case (b) is not examined.

**3. First failed solve of the sharp law** (`line_scan_wong_parker_0.txt`; t = 0, dt = 1 yr, 27 iterations,
residual 0.684 m in the head cell). The head channel is 3.5 m wide at that iterate (it started at 103.7 m). The
Newton step asks for 9,197 m of thalweg and 1,224 m of depth in the head cell. Along it the residual does not
fall at any fraction from 1e-12 up; from 1e-3 the energy line rises downstream, from 1e-2 a depth is negative.
The width equation of the head cell has three roots there: 3.40 m (banks at their threshold), 7.64 m, and
103.66 m (channel at 0.36 of the threshold of motion: no widening, no narrowing, the width it had).

**4. A jump** (`line_scan_wong_parker_4.txt`, `width_probe_output.txt`; t = 0, dt = 1/16 yr). At 1e-9 of the
Newton step the residual goes from 0.0251 m to 0.752 m and the head channel's width from 94.08 m to 103.69 m. The
iterates had followed the width 97.0, 95.1, 94.6, ..., 94.077 m, which is the width at which the bank stress is
exactly at its threshold (1.2000 of the threshold of motion). Just narrower, the width residual is -200 m (at
94.076 m); at 94.077 m it is -5e-8 m; wider, it is negative as far as 103.48 m, where it has its one true root.
The solver's width at the failed iterate is therefore not a root: it is the corner of the widening law, accepted
because the residual there is within the width solver's tolerance.

**5. Which flux needs the taper** (`hybrid_*.txt`, 150 s each, eight run together; taper of exponent 7.5).

| Taper on | Reached | Failed solves | First failure |
|---|---|---|---|
| nothing (sharp) | 7.391 yr | 72 | 0 yr |
| the bank zone's load (narrowing) | 7.000 yr | 62 | 0 yr |
| the channel bed's load | 3.359 yr | 77 | 0 yr |
| channel bed and bank zone | 3.422 yr | 73 | 0 yr |
| the floodplain's load | 875.984 yr | 59 | 870 yr |
| floodplain and bank zone | 872.562 yr | 53 | 870 yr |
| floodplain and channel bed | 872.783 yr | 55 | 867 yr |
| all three | 873.627 yr | 109 | 820 yr |

**6. Widening time** (`hybrid_{-,fcn}_Tw*.txt`; AW: is the near-threshold channel built in as a switch?). With the
banks widening in 0.07 yr and not 1e-6 yr: sharp law 31.047 yr with 142 failed solves, the first at 0 yr; all
tapered 103.397 yr with 247 failed solves, the first at 79 yr. The initial channel is then 91.5 m wide with its
banks at 1.078 of their threshold and carries 0.0133 m3/s against a supply of 0.0169, so this is not the same
experiment as the others. At 1 yr and 10 yr the solver refuses to start (no equilibrium of the width law wider
than twice the depth at k_n = 0.08).

## Reading (hypotheses, each with what supports it)

**A. Early failures are the floodplain's load being exactly zero.** Supported by 5: the taper on the floodplain's
load alone moves the first failure from 0 yr to 870 yr, and the taper anywhere else does nothing. Mechanism, from
3: when water leaves the head channel the channel narrows to a few meters; its bed then carries almost no weight
in the cell's sediment balance (3.5 m of 500 m), and with the sharp law the sheet over the floodplain carries
nothing and has no derivative, so no unknown of the cell can balance the supply: Newton's step is 9,000 m. The
laws that have a load on the floodplain at any stress run through this state in their iterations (the head
channel is 0.5 m wide at 1 yr under the taper, and the solve converges).

**B. The width equation has a switch in it, and it makes the residual jump.** Supported by 4. The widening law is
zero at and below the bank threshold and, with the banks responding in 1e-6 yr, falls by 200 m of residual in a
millimeter of width beside it. With narrowing that grows as the channel narrows, the backward-Euler width equation
is not monotonic in the width and can have three roots (3). The root that holds the banks at threshold ceases to
exist as the channel shoals, and the width must go to another root 9 m away; Newton's method cannot cross that.
The width law itself is OTTAR's (widening linear in the excess bank stress and zero below it; narrowing by the
difference of bed load between mid-channel and bank), with no separate branch for a near-threshold channel. The
near-threshold channel enters through the test's widening time of 1e-6 yr, which turns the widening law into a
constraint. A widening time of 0.07 yr does not remove the failures (6), so this is not the whole of it.

**C. Late failures are a channel closing.** Supported by 1: under the continuous laws the failed solves from 640
to 870 yr are in cells whose bank is near one grain and whose width is at its lower bound (0.1 to 0.2 m), in the
floodplain's row, and the Newton step flips the switch "bank at one grain" (324 of 387 under the taper of 7.5) or
"width at its lower bound" (56 of 117 under Parker 1990), often cycling between two active sets (211 of 227 under
the taper of 14.2). These two bounds are the solver's own (7f14146), written as `where(closed, H - D, F)` and
`max(b, 2 max(H, D))`. This is the closing of a channel of stage 3, reached now because the runs go far enough.

**D. Why Wilcock and Crowe and the gamma average finish.** Not tested. Observed: their runs end with no cell at
either bound (0 cells with the bank at one grain, 0 at the width floor), where the three laws that stall end with
1 to 5. Wilcock and Crowe's supply is a quarter of Wong and Parker's (its load at the channel's stress is lower),
and the gamma average carries far more over the floodplain at low stress.

## A taper on the widening law (AW, 2026-11-28; `widening_taper.py`, `widening_taper_*.txt`)

AW: "Widening zero below bank threshold ... Could we also apply a taper to this based on what we've done for the
sediment transport formula?" Built as `bank_taper_exponent` on the solver (off by default): the excess bank
stress is `tau - tau_c` above a join and `(tau_j - tau_c)(tau / tau_j)**p` below, `tau_j = tau_c p / (p - 1)`.

**Equilibrium channel of the test river** (k_n = 0.08; GRLP's width 103.687 m; valley 500 m; tapered transport):

| Bank taper exponent | Widening time 1e-6 yr | 1e-4 yr | 0.01 yr | 0.07 yr | 0.1 yr |
|---|---|---|---|---|---|
| none | 103.7 m | | 102.6 m | 93.0 m | 85.9 m |
| 6 | valley-wide | | valley-wide | valley-wide | valley-wide |
| 9 | valley-wide | valley-wide | valley-wide | 101.6 m | 86.0 m |
| 12 | valley-wide | valley-wide | 204.3 m | 93.9 m | 85.9 m |
| 20 | 434.1 m | 229.0 m | 120.8 m | 93.0 m | 85.9 m |
| 50 | 150.4 m | 125.3 m | 104.4 m | 93.0 m | 85.9 m |

Below the bank threshold the narrowing of the tapered transport law goes as the stress to the 9; a widening
taper of exponent 9 or less falls more slowly, and nothing then stops the channel short of the valley walls. From
a widening time of 0.15 yr up, the equilibrium bank stress is above the join and the taper changes nothing (73.1 m
at 1.233 of the threshold, with or without).

**The runs** (supply twice the initial channel's load; 200 s each):

| Transport | Bank taper | Widening time | Reached | Failed solves | First failure |
|---|---|---|---|---|---|
| tapered | none | 1e-6 yr | 882.286 yr | 326 | 820 yr |
| tapered | none | 0.07 yr | 97.341 yr | 309 | 66 yr |
| tapered | 12 | 0.07 yr | 101.418 yr | 292 | 67 yr |
| tapered | 20 | 0.07 yr | 97.436 yr | 316 | 66 yr |
| tapered | 20 | 0.01 yr | 490.078 yr | 216 | 0 yr |
| sharp | 20 | 0.07 yr | 6.536 yr | 263 | 0 yr |

The bank taper does not move the stall. Every one of these runs ends with one cell's channel at 0.06 m, the floor
of two grains, and its bank at one grain: reading C above.

**The late failures of the tapered law, closer** (from `diagnose_wong_parker_tapered.txt`, 399 failed solves after
820 yr): the cell of the largest residual has its bank between 0.9 and 1.1 grains in 80 % and its width at the
floor in 82 %; the residual at failure has a median of 1.76e-06 m against the tolerance of 1e-6 m (73 % are below
1e-5 m), at steps with a median of 6.1e-05 yr. The solves stop a factor of two short of the tolerance. Under the
taper of 14.2 and under Parker (1990) the late failures differ: median residual 1.3e-04 and 1.6e-04 m, largest in
a cell whose bank is 24 to 28 grains high, with a neighbor at the bounds; not untangled.

AW on the bounds (2026-11-28): the one-grain bank height is his and is physical; "I feel like it shouldn't be too
big of a problem. Same with width." On water on or off the floodplain: keep the switch if it causes no trouble (it
is the switch flipped in 84 of 178 no-descent failures under the sharp law and in 3 of 387 under the taper); if it
did, floodplain topography could give a gradual spill, as in the rollover of a rating curve ("just one idea and
not a directive"). On a rising energy line: the refusal is physics; none of the failed solves of the census ends
on it.

## The size of the smallest channel (`seed_*.txt`; `widening_taper.py` with SEED_H, SEED_ASPECT; 240 s each, eight together)

AW, 2026-11-28: the one-grain, two-grain channel was kept "to seed reincision and end periods of aggradation ...
and help numerical smoothness. It sounds like it's doing the opposite right now." My hypothesis: a channel of
1.2e-4 of the valley has no weight in the cell's balances, and a larger one would cure the stall. Tested with the
hard bounds as they are and only their sizes changed (tapered transport, sharp bank threshold):

| Least bank height | Least width | Widening time | Reached | Failed solves | First failure |
|---|---|---|---|---|---|
| 0.03 m (one grain) | 0.06 m | 1e-6 yr | 890.724 yr | 361 | 820 yr |
| 0.03 m | 3 m | 1e-6 yr | 926.283 yr | 202 | 0 yr |
| 0.2 m | 0.4 m | 1e-6 yr | 950.000 yr | 63 | 13 yr |
| 0.2 m | 10 m | 1e-6 yr | 949.344 yr | 53 | 0 yr |
| 0.1 m | 10 m | 1e-6 yr | 63.117 yr | 203 | 0 yr |
| 0.03 m | 0.06 m | 0.07 yr (200 s; from above) | 97.341 yr | 309 | 66 yr |
| 0.03 m | 3 m | 0.07 yr | 153.927 yr | 289 | 0 yr |
| 0.1 m | 10 m | 0.07 yr | 77.692 yr | 309 | 0 yr |
| 0.2 m | 10 m | 0.07 yr | 50.877 yr | 218 | 0 yr |

The hypothesis is not supported: no size cures the stall, the result is not monotonic in either size, and a wider
least width brings failed solves forward to the first step (the head channel meets that bound in year 1). A
deeper least bank lowers the count of failed solves with instant banks (361 to 53 or 63) and does not at 0.07 yr.
Every run still ends with cells at one bound or both. Reading: the size of the bounds matters less than their
form, a hard either-or.

AW's decisions, same day: the seed's depth from the floodplain's Manning's n ("Good idea to use Manning's N for the
seed. That works well."); stay with Newton's method ("Let's stick with Newton for now."); on the seed's width, "if
we start to make it much wider, it's like there actually is a channel present. Should we simply include a minimum
channel size, which is another threshold, or what else?" Proposed to him, not built: no floor; narrowing fades as
the width nears the seed's and filling fades as the bank height nears the seed's depth, so that the laws stop
short of the seed.

## The seed from Manning's n, 20 times as wide as deep (`seed20_*.txt`; 240 s each, eight with the test suite running)

AW, 2026-11-28: "For the moment, let's have the seed be 20 times as wide as it is deep. Use this as a first guess."
Built (the commit after 5c0569e): seed depth `k_s = (8.1 g**0.5 n)**6` from the floodplain's Manning's n (the
relation and its constant are my choice), width 20 times that: 0.2045 m by 4.09 m on the gravel river (n 0.03026),
0.4894 m by 9.79 m on the sand river (n 0.035). With it, two trials of mine, each switchable: the bank-height
bound rounded over 0.1 mm (`_bound_smoothing`), and narrowing fading towards the least width as
`1 - (least / b)**4` (`_narrowing_fade_power`). Tapered transport, sharp bank threshold:

| Widening time | Bank bound | Narrowing | Reached | Steps | Failed solves |
|---|---|---|---|---|---|
| 1e-6 yr | hard | to the floor | 984.125 yr | 1,011 | 38 |
| 1e-6 yr | rounded | to the floor | 916.219 yr | 941 | 35 |
| 1e-6 yr | hard | fading | 870.219 yr | 895 | 35 |
| 1e-6 yr | rounded | fading | 820.219 yr | 845 | 35 |
| 0.07 yr | hard | to the floor | 78.257 yr | 323 | 264 |
| 0.07 yr | rounded | to the floor | 78.805 yr | 272 | 210 |
| 0.07 yr | hard | fading | 49.640 yr | 189 | 153 |
| 0.07 yr | rounded | fading | 54.986 yr | 182 | 142 |

(Times reached are not comparable to better than the load on the machine: the suite ran beside these and took
148 s where it takes 80.) Against the one-grain seed with instant banks (890.724 yr, 1,236 steps, 361 failed
solves, the first at 820 yr and then without end): the new seed has 35 to 38 failed solves and is still taking
steps at the budget. The two trials change nothing that these runs can show, and with both on, two tests of the
suite fail (`test_steady_state_is_the_one_computed_apart_from_the_solver[gravel-0.5-0.001]` and the refusal of a
start with no equilibrium width); they are left in the solver, off. With the banks widening in 0.07 yr every
variant has failed solves from the first step and reaches 50 to 79 yr: **the case with a realistic bank speed is
the one that does not run, and it is not diagnosed.** Every census above was taken at 1e-6 yr.

## Newton's iteration in mean elevation and channel area (`area_newton.py`, `area_newton_*.txt`; 240 s each, four together)

AW, 2026-11-28, on merging channel and floodplain into a single valley as the channel disappears: "Give it a
try". Tried here: the iteration alone, in the unknowns (mean elevation of the valley floor, cross-sectional area
of the channel below the floodplain, flow depth), with the equations, the seed and its bounds unchanged. The
conversion was checked against differences (mean and area columns to 1.5e-4 of the largest entry, depth columns to
0.7 % at a state with one cell on its width floor).

| Widening time | Iteration | Reached | Steps | Failed solves |
|---|---|---|---|---|
| 1e-6 yr | the solver's | 984.625 yr | 1,146 | 184 (147 after 100 yr) |
| 1e-6 yr | mean and area | 532.834 yr | 725 | 212 (158 between 1 and 10 yr) |
| 0.07 yr | the solver's | 78.305 yr | 375 | 316 (300 between 10 and 100 yr) |
| 0.07 yr | mean and area | 1.292 yr | 2,346 | 2,359 |

The iteration in mean and area is worse at both bank speeds. Newton's method takes the same first-order step in
any smooth set of unknowns; what differs is where a full or shortened step lands, and here that is worse. This
trial does not test what the area form is for, a cell with no channel as an ordinary state: it keeps the seed's
bounds.

**Correction to the section above.** With the seed from Manning's n and instant banks I wrote that the run "is
still taking steps at the budget". Two runs of that case under different loads on the machine end at 984.125 yr
(1,011 steps, 38 failed solves) and at 984.625 yr (1,146 steps, 184 failed solves, 147 of them after 100 yr): the
run stalls near 984 yr. The new seed moves the stall from 820 to 890 yr to about 984 yr and does not remove it.

## 2026-11-29: the realistic bank speed (widening time 0.07 yr), probed

AW: "I mean sensitive for its ability to create solutions. Probe why the problems are occurring and solve them as
you can. If you cannot: present me with a schematic of the channel and floodplain and I will try to help."
Tapered transport, seed from Manning's n, supply twice the initial channel's load throughout. Solver 37a0079 with
the trials of the commit that follows it.

**1. The first failed solve** (`line_scan.py`, T_W=0.07, flat floodplain; t = 0, dt = 1 yr): at 0.011 of the
Newton step the head channel's width goes from 4.09 m (its least) to 93.04 m and the residual changes by 2.78 m.
The width equation there has roots near 7.4 m and 92.9 m, and at its least width it still asks for less. Census
(`census_Tw0.07_s0.txt`, 150 s): 121 failed solves; in the 116 with no descent the full step flips the width's
floor in 80, water over the bank top in 73, the closed state in 45; 89 of 121 cycle.

**2. The head cell in steps of 0.01 yr** (`head_collapse.py`, `head_collapse_output.txt`, `schematic.png`): 6 yr in
27 s with 14 failed solves. At the start widening and narrowing are each 165.9 m/yr on a channel 93.0 m wide. The
channel fills to the seed's depth by 0.05 to 0.11 yr (forecast from the starting imbalance: 25,587 m3 of room
against 0.012639 m3/s, 0.0642 yr); bank stress falls to 0.69 of its threshold and widening is zero; narrowing
grows from 11 to 233 m/yr and the width reaches its least, 4.09 m, at 1.5 yr, with 0.97 of the water over the
floodplain; from 2 yr widening returns (80 to 1,247 m/yr) and narrowing stays ahead (406 to 1,568 m/yr).

**3. Remedies tried** (time reached in 240 s; failed solves):

| Remedy | Flat floodplain | Relief 0.1 m | Relief 0.2 m | Files |
|---|---|---|---|---|
| none (1-yr steps, halve and double) | 78 yr; 270 | 2,000 yr; 32 | 32 yr; 86 | `relief_*`, `step_control_double_*` |
| narrowing at the start-of-step width | 47 yr; 197 | 57 yr; 51 | 58 yr; 60 | `explicit_*` |
| the width in 16 parts of each step (300 s) | 1.4 yr; 45 | 1.9 yr; 16 | 7.2 yr; 12 | `path_m16_*` |
| both bank rates slower by 10, 40, 160 | 60, 29, 37 yr; 235, 217, 219 | 40x: 50 yr; 160x: 31 yr | | `slow_banks_*` |
| gentler step control (by Newton's iteration count) | 76 yr; 282 | 2,000 yr; 36 | 768 yr; 64 | `step_control_gentle_*` |
| state of each cell held through a solve, closing forecast (script) | 75 yr; 330; 1,116 switches | 2,000 yr; 32; 0 | 2,000 yr (149 s); 16; 2 | `active_set_*` |
| the same in the solver's own stepping (`evolve`, 1-yr steps; eight together) | | 2,000 yr | 1,277 yr (free: 25 yr) | `library_run_*` |

Also through `evolve` with the switch: relief 0.05 m, 2,000 yr (4 closings); 0.15 m, 2,000 yr (free: 1,643 yr);
0.3 m, 11 yr (145 closings); instant banks with 0.1 m, 150 yr. With relief 0.03 m by the script: 73 yr, 472
switches.

**4. Reading.** (a) The model's channel collapses fast under this forcing, and that is real to the model: filling
in weeks, set by the supply and the size of the cell; then widening shut off at its threshold and narrowing
unopposed. (b) Slower banks do not help, so the speed of the bank laws is not what stops the runs; the filling
is. (c) Neither treatment of the width equation's time-stepping helps, though its several roots are where the
failed solves show. (d) Holding each cell's state through a solve and stepping to the forecast closing removes
the stall where the floodplain has relief (0.05 to 0.2 m). On a flat floodplain a cell sits on the boundary
between open and closed and switches at nearly every step (1,116 switches in 75 yr). (e) As the default the
switch makes the 250-yr and 20,000-yr steps of three tests fail (one test: 530 s), because the either-or inside
the iteration had been bounding wild trial states; it is in the solver off (`_switch_between_steps`).

AW on the narrowing law (2026-11-29): "Channel collapse may be physical, but the acceleration of channel collapse
is numerically hard. It is also existing only in my theory with limited testing. We can provide a simpler
narrowing rule here if that helps the numerics." Held: the slow-bank runs say it would not help the numerics. For
him on physical grounds, later: the law divides by the bank height (1,500 m/yr on a 4-m channel with 0.2-m banks)
and has no limit from the load the channel carries.

## 2026-11-29, later: the flat floodplain, and how the switch breaks very long steps

AW: "Let's finish the gravel river first. Flat floodplain: tell me about this boundary resolution. Channel or no
channel? How does the switch break very long time steps? And why? Let's think of how to fix it."

**Flat floodplain.** The script `active_set.py` reopened a closed cell on the sign of the floodplain's balance as a
rate at the end of the step; the solver (`_advance`, `_march`) and `chatter_probe.py` use that balance summed over
the step, which is the quantity the either-or is written in. With it (`chatter_probe_output.txt`, alone on the
machine): 2,000 yr in 95 s, 2,281 steps, 160 failed solves, at most 8 switches in one cell (against 75 yr and
1,116 switches). Each cell in turn: closes with its channel already 4 to 26 m wide and 0.82 to 0.97 of the water
over the floodplain; stays closed one to a few years at the seed's depth and the least width, the notch carrying
about 0.002 m3/s and the floodplain a third as much; reopens when the balance over a step says the notch would
deepen. At the end every cell is open, about 121 m wide, banks 0.43 m, 0.045 of the water over the floodplain.
Through the solver's own stepping (`evolve`, 1-yr steps, `_march`; alone on the machine): 1,915 yr in 240 s, of
which 205 s and 226 of the 229 closings fall between 70 and 130 yr. Six such runs together reached 120 yr in
306 s (`library_run3_*`): this stretch is sensitive to the path taken.

Others through `evolve` with `_march`, six together, 300 s: relief 0.1 m, 2,000 yr in 156 s; 0.2 m, 1,137 yr
(302 closings); 0.03 m, 92 yr; 0.3 m, 17 yr (376 closings, banks 4.9 m); instant banks, flat, 1,075 yr.

**Very long steps** (`long_step_probe.py`; the first 250-yr step of the halved-supply comparison with the
self-formed solver, in which no channel closes). With every cell held open the largest residual met among the
trial states is that of the floodplain's row at the head cell: 61,103 m (step of 250 yr), 20,838 m (125 yr),
7,096 m (62.5 yr), 2,379 m (31.25 yr), and none of these steps converges. With the state decided at every trial
state the largest residual met is 1,835, 107, 54 and 27 m, and the steps of 125 yr and less converge; up to 16
cells at once are on the row "bank height = the seed's" at trial states, none at the solution. The term: at the
trial state of the 2,379 m, the head channel has banks 5.094 m high and a flow 0.591 m deep, and the exchange
`Xi Q_c (h - H) / (b h)` over the cell's 1 km is -0.623 m3/s, where the channel's load is 0.00843 m3/s (Xi = 1 in
that test). The either-or had been replacing that residual by the bank's height above the seed (0.4 m).

For AW: (A) a limit on the exchange from the load the channel carries, or (B) another safeguard in Newton's
iteration. Not built.

AW, same day: "Can the trial be run with a time integral to better forecast channel states and load?" Answered:
yes; the closing by the fill rates at both ends of the tried step, the reopening by stepping to the zero of the
balance summed over steps. Not built.

## 2026-11-29, evening: the exchange as a relaxation; the switch as the default

AW: "it seems to become more difficult for the solver as Xi goes towards 1. But in fact, the solution method
should become much, much easier, because now we're unifying the channel and the floodplain. Is there a way to ...
asymptote towards some simplified state, as opposed to having some value so high that it's starting to cause
problems with our stability?"

Built (adb8b3a, corrected in the commit after b2858b0): with `u = (b/B)(H - h)`, the exchange is
`du/dt = -rho u + r`, `rho = Xi Q_c B / ((1 - porosity) b**2 h (B - b))`, `r` what the other fluxes do to `u`. Over
a step, with `r` steady: row `F0 phi + u (1 - phi) - u_old (E - phi)`, `x = rho dt`, `E = exp(-x)`,
`phi = (1 - E)/x`. Tests: `tests/test_exchange_relaxed.py`. It is the form of Wickert et al. (2013), Eq. 14, 23
and 25: the old rate form overstated the transfer by `x / (1 - exp(-x))`, their Eq. 25 with `n = x`, about 2,600
at the failed 31-yr step (hand arithmetic).

**The long step, cells held open** (largest residual met; iterations): 31.25 yr, 17 m, 8; 62.5 yr, 32 m, 9;
125 yr, 61 m, 10; 250 yr, 1,306 m, no convergence. Rate form: 2,379; 7,096; 20,838; 61,103 m, none converging.
With it the switch is the default (b2858b0) and the suite passes in 87 s (276 tests); the steady-state test that
took 530 s with the switch takes 18 s.

**A first form that was wrong, and what caught it** (`library_run5_*.txt`, `relaxed_vs_rate_*.txt`). adb8b3a took
the other fluxes first and the relaxation after: row `F0 E + u (1 - E)`. At large `x` that row says `u = 0`
whatever the other fluxes do. In a closed cell whose notch is 4 m wide, `x` is about 150 in a 1-yr step (hand
arithmetic), and the row then asked the cell to reopen at every step. Measured side by side (flat floodplain,
banks 0.07 yr, 150 s): that form 13 yr, 177 failed solves, 120 closings; the rate form 96 yr. The suite did not
catch it (no test runs a filling river for years). The corrected form: 100 yr in 152 s, 216 failed solves, 81
closings; the rate form beside it 100 yr in 151 s, 218 and 119. With relief 0.2 m: 13 yr in 159 s and 13 yr in
170 s (263 and 297 closings): this run is inside its stretch of repeated closings when the budget ends.

AW, on the result: "you implement it into a resurfacing timescale for the fluvial surface, and it turns from an
unbounded value into a bounded exponential." And, of his Eq. 31 (2013, Sect. 7.4; channel against overbank
deposit, `f_ch = f_w + f_d (1 - p_R)[1 - exp(-R h / aggradation rate)]`): "the form that you have derived here
may help us to more rapidly incorporate fine sediments and overbank deposits more completely." Held for later.

**Target now (AW: "These flickering cells should definitely be our target"):** the stretches in which a few cells
close and reopen repeatedly: flat floodplain 70 to 130 yr (226 of 229 closings, 205 of 240 s); relief 0.2 m, the
first 13 yr and more.

## The switches in the solver (inventory)

1. Transport: zero below the threshold of motion (sharp law). Optional since 147460a.
2. Widening: zero at and below the bank threshold (OTTAR's); a cliff when the widening time is 1e-6 yr.
3. Bank height not less than the seed's (was one grain): `where(closed, H - H_seed, F)` in the floodplain's row (AW's bound; the form is mine).
4. Width not less than twice the bank height or the seed's width (20 seed heights; was two grains).
5. Water on the floodplain: depth over the floodplain `max(h - H, 0)`.
6. The arrival rule between faces: branches on whether the floodplain's share of the water rises or falls.
7. A trial state whose energy line rises downstream is refused.
8. Which root of the width equation the width solver returns (the nearest to its guess).

## Not done

- No remedy is built. Candidates, untested: the width as an unknown of the Newton system and not a root solved
  inside it; the two bounds as smooth functions; unknowns that are volumes of the two stores (width times
  elevation) so that a channel of vanishing width has vanishing weight without a singular Jacobian; a limit on the
  Newton step.
- The Jacobian mismatch at a cell on its width floor (2, case b).
- The census for Wilcock and Crowe at a supply equal to Wong and Parker's.
