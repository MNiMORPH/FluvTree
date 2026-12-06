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
