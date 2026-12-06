# Where the bed load is carried across a section: AW's ray-isovel experiment

STATUS: first measurement done (2026-12-06, main session). Not a model change.

AW (2026-12-06): compute the stresses and transport capacities with the ray-isovel model, then
lower the supply (incision starts in the middle, the channel should narrow) and raise it
(deposition starts in the middle, a mid-channel bar, threads). His warning: a meandering river
that aggrades might build on a point bar, with another shape.

## What was run

`run_case.py` runs `ray_isovel_copy.py`: `~/models/ray-isovel/ray-isovel.py` at d52140e with the
half-width and the cells per meter read from the environment, `plt.show` removed, and two calls
changed for dolfinx 0.11 (`petsc_options_prefix`, `.x.array`); each change is marked in the file.
His repository is untouched. Conda env `fenicsx-env`; `PYTHONPATH=~/models/ray-isovel` for his
`streamlines.py`. A rectangular section 1 m deep, slope 0.01. The boundary shear stress is his
(line 539 of his file, the first pass of the method). On the bed's nodes: MPM bed load with the
grain size set so that the center stands at 1.2 of the critical Shields number (0.0495), as a
threshold channel's bed does.

Output: `aspect_output.txt`; profiles in `case_hw*.npz` (y, stress, load).

## Measured

| width / depth | stress at 0.5, 0.75, 0.9 of the half-width, over the center's | bed that moves | effective width of the load | bed width less effective width [m] |
|---|---|---|---|---|
| 4 | 0.890, 0.682, 0.424 | | 0.470 of the bed | 2.17 |
| 6 | 0.934, 0.751, 0.447 | | 0.559 | 2.64 |
| 8 (his geometry) | 0.967, 0.829, 0.522 | 0.719 of the bed | 0.647 | 2.82 |
| 10 | 0.987, 0.908, 0.696 | | 0.740 | 2.90 |
| 12 | 0.993, 0.922, 0.669 | | 0.761 | 2.95 |

(effective width: (integral of q)^2 / integral of q^2 over the bed.) Half-widths of 8 m and more
do not run: the copy's ray tracing fails (array shapes; an interpolation out of range), not looked
into.

Measurement: the width of bed that carries little load approaches about 3 depths in all (about
1.5 depths at each wall) as the section widens; the load is spread evenly over the rest.

## What follows (interpretation, for AW)

- A supply raised or lowered by one factor changes the bed in proportion to the load: over the
  middle of the bed, and not within about 1.5 depths of each wall. In a section 8 deep-widths wide
  that is 65 % of the bed; at 100 it would be 97 %, at 500 (the cobble case) 99 %, if the 3 depths
  hold (extrapolated, NOT run).
- So this mechanism localizes the bed change strongly in narrow channels and hardly in wide
  ones. A mid-channel bar in a wide gravel river is then not explained by the section's stress
  alone; bars there are a matter of the flow in plan, which this method does not hold.
- What it does give at any width: the two strips by the banks neither fill nor cut. Under
  deposition the middle rises and the strips become the deeper threads, against the banks. Under
  incision the middle cuts and the strips are left as benches about 1.5 depths wide.
- The rectangle's vertical walls are not a threshold channel's banks (Parker 1978); not run.

## The first form, tried and taken out again (2026-12-06; dynamic width)

AW: "Try the first form first." Built as a private switch (`bank_strip_trial.diff`, not in the
solver now): where the thalweg has risen against its banks since the start of the part by
d = H_old - H, the bank's stress is that of a strip deeper by d. Only the aggradation side: benches
left by incision stand at a third level, which two stores cannot hold without misplacing bed
material; that side needs the second form.

Aggrading cobble case, 1,000-m nodes, supply 1.25 (`agg_diag_strip_output.txt`; apply the diff and
run with STRIP=1): the first step stops at the limit of 100 parts, 0.003 yr in, 114 failed solves,
no channel erased; the head has risen 0.06 m and NARROWED from 368.0 to 346.9 m. Without the trial
the first year took 106 parts and six erasures (`docs/analysis-floor-mobile-bed/agg_diag_output.txt`).

Why (`width_terms.py` -> `width_terms_output.txt`): the width law at the head at the start, for a
thalweg raised against its banks by delta at the same depth:

| delta [m] | trial | k_w widening [m/s] | k_n narrowing [m/s] | dbdt [m/yr] | channel load over that at delta 0 |
|---|---|---|---|---|---|
| 0 | off / on | 1.1194e-03 | 1.1194e-03 | 0 | 1.000 |
| 0.01 | off | 0 | 1.0774e-03 | -33,938 | 0.946 |
| 0.01 | on | 2.8322e-03 | 1.0774e-03 | +55,277 | 0.946 |
| 0.05 | off / on | 0 | 4.2820e-04 | -13,488 | 0.355 |
| 0.10 and more | off / on | 0 | 0 | 0 | 0.000 |

Measurement: (1) the balance of the width is between two rates of about 35 km/yr each, so a rise of
1 cm turns the width's rate to tens of km/yr one way or the other; (2) a rise of 5 cm of the 0.74 m
takes the channel's load to 0.355 of what it was, and 10 cm takes it to zero, whatever the trial
does: water over the banks lowers the energy slope, and a bed at 1.2 of critical has 17 % to lose;
(3) the trial changes the sign at 1 cm and nothing from 5 cm on.
So the first form does not carry the oversupply, and the reason is not where the deposit lies
across the bed: it is that the channel stops moving its bed as soon as water leaves it.
