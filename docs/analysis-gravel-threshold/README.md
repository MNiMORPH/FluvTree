# The threshold of motion and the gravel channel that fills (2026-11-28)

AW, 2026-11-28: "consider what's causing problems when the channel that's filled with gravel ultimately fills. My
guess is that there's a switch that gets changed over, in which we go from having some gravel transport to no
gravel transport possible because of the threshold of motion, and that this threshold of motion is causing us
problems."

**What exists.** A switch-off experiment on the run that crawls (gravel river, supply doubled, Xi = 0.01,
`../analysis-stage3-closing/fill_steepen_reopen.py`, which now takes the transport law as a sixth argument and
prints the Shields stress of the flow over the head cell's floodplain against the threshold). With the library's
law the run reaches 8.953 yr in 330 s; with the corner of the threshold rounded it reaches 98.735 yr; with no
threshold it reaches the end, 2,000 yr, in 225 s. Solver d357cf9 (the default model; same flow and transport as
f269b62).

## The sheet over a filled valley (`sheet_threshold_output.txt`)

Channel filled, 100 m3/s over the 500 m valley: 0.229 m deep, Shields stress 0.0231, which is 0.467 of the
threshold; load zero. The sheet reaches the threshold at a slope of 0.01484, 2.97 times the starting slope; it
carries the starting load at 3.27 times and twice that load at 3.45 times. (The self-formed channel at the
starting slope: 103.7 m wide, 0.588 m deep, at 1.200 of the threshold.)

## The three runs (`fill_steepen_reopen_gravel_0.01_{library,no_threshold,smooth}.txt`; run together, 330 s each)

| Transport law | Reached | Steps | Failed solves | Head channel fills | Head sheet / threshold | Valley-floor slope over cells 0 to 5, over its start |
|---|---|---|---|---|---|---|
| library (threshold, sharp) | 8.953 yr | 954 | 968 | at 0.109 yr | 0.47 rising to 0.82 at 7.5 yr | 1.28 at 7.5 yr |
| threshold with its corner rounded (`smooth`) | 98.735 yr | 609 | 572 | at 13.3 yr | 1.002 to 1.009 from 13 yr on | 2.63 at 91.9 yr |
| no threshold | 2,000 yr (the end), 225 s | 2,276 | 308 | never (cells 4 to 8 at 406 yr) | 0.29 to 0.63 | 1.66 at the end |

`smooth`: the excess stress `x = tau* - tau*_c` is replaced by `(x + sqrt(x**2 + d**2)) / 2` with
`d = 0.1 tau*_c` (**my value**). `no_threshold`: the load goes as the Shields stress to the 3/2. In both the banks
keep their threshold and the supply is twice the initial channel's load under that law: 0.0185617 m3/s (`smooth`)
and 0.249099 m3/s (`no_threshold`), against 0.016949 m3/s with the library's law. The river without a threshold
therefore carries 15 times the load and is a different river; it shows that the solver runs when the switch is
absent, and no more.

## Laws from the literature (same run; `fill_steepen_reopen_gravel_0.01_<law>.txt`; six run together, 330 s each)

AW, 2026-11-28: "Let's take a data-driven rounding". The laws are those of
`../analysis-threshold-literature/laws.py`, and four of them are now options of the library's gravel closure
(`GravelClosure(transport_law=...)`, 147460a; the library's and the script's laws agree to rounding).

| Transport law | Supply (twice the initial channel's load) | Reached | Failed solves | Largest valley-floor slope over its start (lines printed) |
|---|---|---|---|---|
| Wong and Parker, sharp (library default; from above) | 0.016949 m3/s | 8.953 yr | 968 | 1.28 |
| Wong and Parker tapered, m = 7.5 (`tail7.5`) | 0.0169491 | 909.561 yr | 545 | 2.83 at 265 yr |
| Wong and Parker tapered, m = 14.2 (`tail14.2`) | 0.0169491 | 636.877 yr | 349 | 3.08 at 414 yr |
| Parker (1990), one size (`parker1990`) | 0.0194498 | 651.720 yr | 210 | 2.93 at 136 yr |
| Wilcock and Crowe (2003), one size, no sand (`wilcock_crowe`) | 0.00413792 | 2,000 yr (the end), 100 s | 8 | 2.77 at 1,263 yr |
| Wong and Parker averaged over a gamma distribution of local stress, shape 7.49 (`gamma7.49`) | 0.0435378 | 2,000 yr, 93 s | 1 | 2.42 at 70 yr |
| the same, shape 3.69 (`gamma3.69`) | 0.0637201 | 2,000 yr, 84 s | 0 | 2.26 at 70 yr |

The tapered runs take 1-yr steps with no failed solve for the first 265 yr and more; their failed solves come
late (from about 870 yr with m = 7.5, 640 yr with m = 14.2 and with Parker 1990), when cells 1 to 11 fill. The
initial channel is the same under every law (103.687 m wide, 0.588 m deep). Not explained: with m = 7.5 the head
channel narrows to 0.5 m in the first year before it widens again (166 m at 265 yr); what stops the three runs
that do not reach the end.

## Reading (hypotheses; nothing below is tested beyond the table)

1. The threshold is what stops this run. It acts in two ways. *As physics:* a filled gravel channel is a valley
   whose flow cannot move its bed until the floor has steepened three-fold; all of the supply stays in the head
   cell until then. For sand, with no threshold, a sheet always carries something, which is why the sand runs go
   on. *As numerics:* below the threshold the load and all of its derivatives are zero, so Newton's method gets no
   information from a sheet that is short of the threshold about what would make it move.
2. With the corner rounded the model does what AW expected on 2026-11-27 ("the channels to fully fill. Then, the
   topography should steepen"): the head fills, the floor steepens, and the head's sheet rides at 1.002 to 1.009 of
   the threshold while the slope climbs to 2.63 times its start at 92 yr, on its way to the 2.97 to 3.45 of the
   sheet calculation. Notch cells reopen and close again (the "reopened" column).
3. Not explained: in the library run the failed solves come while the head's sheet is at 0.6 to 0.8 of the
   threshold, so the section at the corner is not the head cell's own. Not located. Also not explained: in the
   `smooth` run the head channel narrows to 3.7 m at 3.5 yr before it fills; the `smooth` run is still slow (572
   failed solves).

## Reproduce

In `../analysis-stage3-closing`: `PYTHONPATH=../../src python fill_steepen_reopen.py gravel 0.01 1 2000 330 <law>`
with `<law>` one of `library`, `no_threshold`, `smooth`.
