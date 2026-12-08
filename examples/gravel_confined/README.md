# A gravel-bed river confined by its valley

Three short examples of channel width against valley width in a gravel-bed river
(`docs/DESIGN-general-width.md`). A gravel-bed river forms its own width, the threshold
width, as long as its valley gives it room. Where the valley is narrower than that, or
where the width is engineered, the width is given instead, and the river carries its
gravel by the fixed-width law of Wickert and Schildgen (2019), Sect. 2.2.

Every script (1) states its parameters as named constants at the top, (2) prints them
and the definition of each quantity that it reports before any result, and (3) saves one
figure next to itself. All parameters are illustrative: Q = 100 m³/s and D = 0.03 m
throughout, on a single 100-km reach with 1-km node spacing. Intermittency is 1, so
all times are times of formative flow.

Run each from anywhere (they find `src/` from their own location):

```
python gorge.py                 # ~4 s
python engineered_channel.py    # ~3 s
python flux_vs_width.py         # ~1 s
```

The numbers below are pasted from the output of these runs.

The two solver examples pass `hydraulic_radius=False`: they show the effect of the
valley walls alone, with the wide-channel laws that `GravelClosure` has by default.
(A confined `GravelBed` otherwise uses the hydraulic radius.)

## `gorge.py` – a gravel-bed river through a narrow reach

The valley is 500 m wide except for a 40-m gorge from 40 to 60 km, which is narrower
than the 103.69-m channel that the river forms at the slope that carries its supply.
The reach runs to steady state twice, with `valley_confined=True` (the default) and
with `valley_confined=False` (GRLP: the self-formed channel everywhere). The second
issues FluvTree's `UnconfinedValleyWarning`, and the script lets it print, because that
warning is the point.

In the gorge the river is wall-bound: narrower and deeper than it would make itself,
so it carries the same load on a lower slope. The confined profile is therefore flatter
through the gorge and lower everywhere upstream of it. The GRLP river does not see the
gorge at all, and reports a channel wider than its valley.

`gorge.png`: (a) the two long profiles, (b) channel width `b` and valley width `B`,
(c) channel slope, with the slope that inverts the fixed-width law at `b = B` marked.
The gray band is the wall-bound reach.

```
RUNS
  valley_confined=True : steady after 203 blocks = 203000 yr; last max bed-change rate 0 m/yr; 0.95 s of computing
    (a rate of exactly 0: the Newton solve took 0 iterations on the last step, because every cell's
     sediment imbalance was already below the solver's tolerance, tol = 1e-06 m of bed per step, the default)
  valley_confined=False: steady after 284 blocks = 284000 yr; last max bed-change rate 9.51e-10 m/yr; 2.53 s of computing

RESULTS
  check 1, flux = supply on every face (101 faces per run):
    valley_confined=True : flux deviation 6.28e-07
    valley_confined=False: flux deviation 5.51e-08
  check 2, slope of the wall-bound reach (20 wall-bound faces, upstream nodes at x = 40 to 59 km):
    modeled S on wall-bound faces: 0.002691184 to 0.002691184
    S_fixed_width                : 0.002691185
    max |S / S_fixed_width - 1|  : 1.18e-07
  self-formed faces of the confined run: S 0.004999997 to 0.005000000 (S_SUPPLY = 0.005), b 103.69 to 103.69 m
  self-formed width at S_SUPPLY: 103.69 m (GravelClosure.channel_width); B_GORGE / that = 0.386
  unconfined run: S 0.005000000 to 0.005000000; its channel width 103.69 to 103.69 m, against B_GORGE = 40 m
  S_fixed_width / S_SUPPLY = 0.5382
  flow depth: 1.25 m wall-bound in the gorge (flow_depth_fixed_width(Q, S_fixed_width, B_GORGE)), 0.59 m self-formed (channel_depth(S_SUPPLY))
  Shields stress / tau*_c: 1.377 wall-bound in the gorge, 1.200 self-formed (1 + epsilon)
  bed elevation at the head (x = 0): confined 458.82 m, unconfined 505.00 m, difference 46.18 m
```

Check 1 is conservation at steady state. Check 2 compares the modeled slope with a
slope that the solver never sees: the root of
`GravelClosure.sediment_discharge_fixed_width(Q, S, B_GORGE) = Q_S_0`.

## `engineered_channel.py` – an engineered width and no gravel supply

The segment field `b_engineered` holds the channel at 60 m; nothing enters at the head
(the reach below a dam, for example); the bed starts at twice the threshold slope. The
bed lowers its slope until the Shields stress reaches the threshold of motion and then
stops, at the threshold slope of Wickert and Schildgen (2019), Eq. 42,

    S_c = (tau*_c R g^0.3 D^0.9 b^0.6 / (0.17^0.6 Q^0.6))^(10/7).

The same river left self-formed, on the same time steps, does not stop. A self-formed
gravel-bed channel narrows as its slope falls, which keeps its bed above the threshold
of motion, so it goes on narrowing and flattening until the whole reach lies at base
level. Its final width is not a width that any river has: the self-formed law has no
lower limit, and this is what it gives.

`engineered_channel.png`: (a, b) bed profiles through time for the two runs, (c) slope
at mid-reach over the threshold slope, against time.

```
RUNS
  engineered : stopped changing, 1223 steps, 1.18457e+06 yr; max bed-change rate on the last step 9.98e-09 m/yr; 0.95 s of computing
  self-formed: same time steps, 1223 steps, 1.18457e+06 yr; max bed-change rate on the last step 3.95e-09 m/yr; 0.74 s of computing

RESULTS at t = 1.18457e+06 yr
  engineered channel (b = 60 m on every face: True)
    final S over all faces  : 0.002411131 to 0.002411207
    threshold slope S_c     : 0.002411126
    final S / S_c           : 1.000002 to 1.000034
    lowest S / S_c on any face at any step: 1.000002
    final tau*/tau*_c       : 1.000002 to 1.000024
    final Q_s, largest on any face: 6.26e-09 m^3/s (2.31e-07 of the 0.02706 m^3/s the channel carried at the initial slope)
    bed elevation at the head: 487.05 m at the start, 243.53 m at the end
  self-formed channel
    final S over all faces  : 3.69e-10 to 1.29e-08  (S / S_c: 1.53e-07 to 5.35e-06)
    channel width b at mid-reach: 99.40 m at the start, 2.24e-05 m at the end
    final Q_s, largest on any face: 2.56e-09 m^3/s
    bed elevation at the head: 487.05 m at the start, 0.000877 m at the end
    lowest bed elevation of any node at any step: 1.29e-05 m (base level 0 m)
```

Time steps grow by a factor of 1.1 from 10 yr to 1000 yr. A growth factor of 1.3
carried the bed past the threshold slope (final S / S_c of 0.999610 to 0.999975) and,
self-formed, 3.2386 m below base level, so the growth factor is kept small here.

## `flux_vs_width.py` – sediment discharge against channel width

No solver, only `GravelClosure`: the fixed-width law at fixed Q, S and D, for every
width. It meets the self-formed (threshold-width) law at the threshold width; a narrower
channel carries more, a wider one less, and transport stops at `(1 + epsilon)^(5/3)`
times the threshold width.

`flux_vs_width.png`: the curve, the self-formed value, and the two widths.

```
RESULTS
  Q_s_self = 8.474522e-03 m^3/s
  B_MIN        b =   30.000 m   Q_s = 5.165053e-02 m^3/s   Q_s / Q_s_self = 6.0948   tau*/tau*_c = 2.5255   h = 1.238 m
  b_threshold  b =  103.687 m   Q_s = 8.474522e-03 m^3/s   Q_s / Q_s_self = 1.0000   tau*/tau*_c = 1.2000   h = 0.588 m
  b_stop       b =  140.505 m   Q_s = 2.130917e-25 m^3/s   Q_s / Q_s_self = 0.0000   tau*/tau*_c = 1.0000   h = 0.490 m
  Q_s(b_threshold) / Q_s_self - 1 = 6.66e-16  (the two laws meet)
  b_stop / b_threshold = 1.355092 = (1 + epsilon)^(5/3);  b_stop_num / b_stop - 1 = 4.44e-16
  Q_s is zero at every evaluated width >= b_stop: True
```
