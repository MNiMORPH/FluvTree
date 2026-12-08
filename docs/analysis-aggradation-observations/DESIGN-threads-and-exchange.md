# Design thread: an aggrading channel that widens, with its banks keeping pace

STATUS: IN DISCUSSION with AW (2026-12-06). Nothing here is built. Dynamic width.

## Where it stands, in one place

Measured (docs/analysis-floor-mobile-bed/NOTES.md, last section; docs/analysis-ray-isovel/NOTES.md):
- The aggrading cobble river (docs/analysis-floor-mobile-bed/steep_cases.py, "dynamic", "uniform";
  run with agg_diag.py) fills, narrows and loses its channel at the case's Xi = 0.1. A rise of the
  bed against its banks of 1 cm gives a width rate of -33,900 m/yr; 5 cm takes the channel's load to
  0.355, 10 cm to zero (water over the banks lowers the energy slope; the bed is at 1.2 of critical).
- The same case runs in one part per step, aggrades, steepens and widens (368 to 443 m, depth 0.739
  to 0.627 m, banks at the depth), as GRLP does, where Xi exceeds about the fractional oversupply:
  supply 1.25: Xi 0.2 fails, 0.3 runs; supply 1.5: Xi 0.4 fails, 0.6 runs.
- The exchange term is X = Xi Qc (h - H) / (b h) per unit length: a relaxation of the bank height H
  towards the depth h at the rate Xi Qc / (b h), AW's mobility (Wickert et al. 2013): a channel that
  moves sideways resets the surface it crosses to its bar tops.
- Field Xi of single-thread rivers: 0.004 to 0.15 (memory note field-xi-values).

AW's reading and decisions (2026-12-06):
- GRLP aggrades, steepens and so widens; the dynamic model must do the same. GRLP holds three
  things at once: width at threshold, banks at the flow's depth, deposit spread over the valley.
- "channel" and "floodplain" is a binary rule of his own that he would rather not have.
- For stability the slope must rise faster than the depth falls (stress = depth times slope).
- Xi has an absolute maximum of 1.
- Asked for: a physically principled argument for Xi against the number of threads; reasoning on
  how threads form; whether grains leaving over the banks can be based on bank height over grain
  size (H / D); where diffusing sediment enters and settles and whether it helps keep channels;
  avulsion; a floodplain that organizes itself as a braided channel.
- Multiple grain sizes: not needed for this (fines do raise floodplain aggradation). Several flood
  stages and the strip relief as a state (terraces): later.

## Xi against the number of threads (my derivation, for AW)

One thread of width b1 carrying the load Q1 exchanges the fraction Xi of it with its banks for every
width b1 that the load travels: per unit length, Xi Q1 / b1. A belt of total width b in n like
threads has b1 = b / n and Q1 = Qc / n, so each thread exchanges Xi (Qc / n) / (b / n) = Xi Qc / b per
unit length and the belt n times that: the belt's load meets a bank n times as often.
Capped as a fraction must be: over one belt width b of travel the load passes n thread widths, and
at each the fraction Xi of what has not yet exchanged does, so the fraction left is (1 - Xi)^n:

    Xi_eff = 1 - (1 - Xi)^n      (n Xi for small n Xi; never above 1; n = 1 gives Xi; smooth in n)

Check against the sweep: the cobble case needs Xi_eff > 0.25 at supply 1.25 and > 0.5 at 1.5. With
Xi = 0.1 that is n > 2.7 and n > 6.6 threads.

## How many threads (candidate; the number is NOT yet sourced)

The width law gives the belt's total width b (threads together) and the depth h of a thread. A
single thread has a largest width-to-depth ratio A beyond which it splits (bar theory: a critical
aspect ratio; Métivier et al. 2017: a limit width). Candidate: n = max(1, (b / h) / A), made smooth,
for example n = (1 + ((b / h) / A)^p)^(1/p). The cobble case has b / h = 500. An Opus agent
(a4cad5a0b4f9c2c3e) is looking up A, the bar-mode predictors and what is known of exchange against
braiding intensity: THREADS.md in this directory when it reports.

As the reach aggrades and steepens the belt widens and shallows (b / h rises), n rises, the
exchange rises, and the banks keep pace: no switch.

## Other ideas on the table, not developed

- Grains over the banks by H / D (AW): the bed-load layer is a few grains thick; the cobble case has
  H / D = 0.74 / 0.3 = 2.5, the gravel test rivers about 20. A second route for exchange where banks
  are a few grains high. Needs hop heights near threshold (in the agent's brief).
- The floodplain as a braided channel (AW; my earlier suggestion of the same kind): water over the
  floodplain carried in self-formed threads at threshold (GRLP's law, load as discharge times slope)
  and not as a sheet over its whole width. A filled channel then hands its water to threads on the
  floodplain: avulsion in the reach's mean, and "channel" and "floodplain" become two belts at two
  levels.
- The strip relief as a state (second form): terraces and feedbacks; several flood stages: margin.

## Next actions

1. Bring AW the derivation above (done in conversation 2026-12-06) and the agent's numbers.
2. On his word: build Xi_eff(n) as an option, try the cobble case at Xi = 0.1, check the survival
   rule, then compare with Tofelde et al. 2019 (supply x2: width +83 %, slope +11 %, agent's reading).


## What the thread-count agent found (2026-12-06; THREADS.md; ITS readings, not checked by me)

- One gravel thread stays single up to width / depth of about 50 (25 to 100) in the field, 15 to 20
  in laminar laboratory channels. Crosato and Mosselman 2009 give a bar mode, valid to width / depth
  100; beyond it the count is far over (Upper Indus, 1300 to 2800: about 9 channels).
- Only 1 to 3 threads carry bed load in flumes (0.4 to 0.5 of the wetted count).
- Wickert et al. 2013 define the exchange on the summed wetted width and summed planform change,
  so n equal threads give n times one thread's value exactly. Measured: braided 1.02 against a
  vegetated single thread 0.39 (vegetation confounds). Tracers stop at the first bar.
- AGAINST: Bufe et al. 2019: the reworked volume is set by water discharge and grain size, nearly
  independent of sediment discharge, so the fraction exchanged FALLS as the load rises.
- H / D: hop height 0.64 D at 1.2 of critical (Sklar and Dietrich 2004); the bed layer 2 D; gravel
  leaves over a bank only within 1 to 2 D of its top.
- Its verdict: exchange growing with n is supported in form, untested directly; use the ACTIVE
  count (1 to 3), not a count from the belt's width / depth; with field Xi 0.004 to 0.15 and n
  1 to 3 the effective exchange stays at or below 0.45.
CONSEQUENCE (mine): the cobble case needs an effective exchange above 0.25 (supply 1.25) and 0.5
(supply 1.5). With Xi 0.1 and at most 3 active threads, Xi_eff = 1 - 0.9^3 = 0.27: the first barely,
the second not. The thread count alone does not carry a large oversupply.


## What the threshold-threads agent found (2026-12-06; THRESHOLD-THREADS.md; ITS readings)

AW asked whether each thread of a braided gravel river holds Parker's 1.2 of critical locally.
- Laboratory: supported. Reitz et al. 2014: about 1.3 of critical at thread centers inside a braid
  (critical assumed 0.05). Laminar single threads stay within 0.2 to 0.3 of threshold whatever the
  load and braid beyond it. Ashmore 1988 section means 1.23 to 2.11 (median 1.45; all wetted
  channels, 1.3 to 2.4 of them active).
- Field: UNTESTED thread by thread. Bayanbulak threads (the agent's computation from tables):
  median about 0.8 of critical (0.3 to 1.8), larger threads higher; high-flow snapshots, not
  bankfull. Reach scale: Paola and Mohrig 1996 fit braided gravel rivers best at 1.4, and do not
  expect it "locally in every channel". Pfeiffer 2017: single threads at high supply 2.35.
- Its derivation (NOT checked by me): n equal threshold threads by Métivier's scaling give a reach
  sqrt(n) times wider, shallower and steeper than one thread. NOTE (mine): in GRLP's scaling the
  depth of a threshold channel is set by slope and grain size and the width by discharge, so at one
  slope n threads have the same total width and depth as one; the two scalings differ in what is
  held, and that needs settling before any of this is built.


## The Tofelde et al. 2019 enhanced-supply run (2026-12-06; docs/analysis-tofelde-2019/NOTES.md; the agent's analysis)

144-micron SAND (not gravel), one run, never repeated; supply doubled at 240 min at constant water.
Before (180 to 240 min) against late (420 to 480 min): slope 0.070 to 0.077 (x1.10, measured);
inlet bed +3.0 cm (measured), outlet unchanged; wetted width 26.8 to 48.1 cm (x1.80, READ FROM THE
PAPER'S FIGURE 6e), peak 58.8 cm at 415 min. Slope, inlet bed and width rise together (half of each
change 35 to 40 min after the switch); width also runs a widen-and-collapse cycle of 15 to 20 cm.
On restoring the supply, width drops at once, slope and bed take about 50 min. No depth, active
width, bank height or thread count: those need the laser scans (not on this machine; the deposit
doi:10.26009/s0ZYPUYN resolves but its host timed out; about 0.6 GB per run by the agent's
estimate, over the cap). Against GRLP's equilibrium for doubled supply (slope x2, width x2.245):
the run never reached steady state; width went most of the way, slope a tenth. At its widest the
flow seems to fill the floor between its own cut walls (read by eye).

AW on the comparison with GRLP (2026-12-06): "I believe that some Tofelde runs did reach
equilibrium, but that this was a different equilibrium from what GRLP would predict. The cause of
this remains a mystery." (The agent's statement that the enhanced-supply run did not reach steady
state is about that one run, IQs,in_DQs,in.) NOT YET DONE: the equilibrium runs' slope and width
ratios against GRLP's, from the supplement's tables; his own comparison script is
`~/Dropbox/Papers/Completed/TerraceAggradationIncision_Experiments/GRLP_Qs_Qw_Tofelde_Experiments_2.py`.


## Aggradation rate in experiments (2026-12-06; AGGRADATION-EXPERIMENTS.md; the agent's readings)

- XES02 (Wickert et al. 2013, Tables 2 and 3; the one test at fixed water and sediment): stillstand,
  slow rise, rapid rise: wetted fraction 0.17, 0.23, 0.46; mean depth 5, 8, 4 mm; surface reworking
  rate 0.65, 1.33, 2.75 per hour; planform migration rate about constant: AVULSION, not migration,
  did the extra reworking.
- DB07 (Martin et al. 2009, cohesive; the paper is DB07, not DB03-1): doubling aggradation halved
  the channel time scale; channels decorrelate after about one channel depth of aggradation.
- Characteristic relief of a fan-delta surface: one maximum channel depth (compensation time =
  that depth over the aggradation rate).
- N = depths of aggradation per reworking time: 0.6 to 4.2 (95 % of the surface visited), about 1
  (channel decorrelation), rising in XES02 from 1.2 to 1.7 up to 4.2 under rapid rise.
- DB03-1 "channel depth" differs by a factor of 3 between sources (6 to 20 mm).
- Local partial copies: ~/Dropbox/Papers/Completed/Channel_mobility/Revising2012/analyses_and_work/
  (DB03-1 transect topography; five XES02 grid scans). DB03-1: NCED dataset 17.
BEARING ON THE DESIGN (mine): when aggradation is faster, the surface is reworked faster, by
avulsion and a larger wetted fraction, not by faster migration. That is the direction the model
needs (exchange rising with aggradation), and it is not in a constant Xi.


## Numerical models of braided rivers (2026-12-06; BRAIDED-MODELS.md; the agent's readings; its
merged sub-searches N and B were not re-checked against sources even by the agent)

- Cellular models braid with a transport law more than linear in flow strength plus local
  redeposition; a threshold is not needed. Every one carries a TUNED lateral term of about load
  times cross slope; without it channels narrow to one cell. (The form of our exchange, not its
  value.)
- 2-D models braid by default with erodible bare banks; a single thread needs floodplain building
  or bank strength that keeps pace with bank erosion.
- 1-D models (Paola et al. 1992, 1999; Parker et al. 1998; Jerolmack and Paola 2007) do not braid:
  they ASSUME A BELT: transport in an active width set by a constant Shields stress, the deposit
  spread over a wider belt or fan width.
- Under oversupply models aggrade, widen, braid and steepen modestly (Delft3D gravel, Paudel et al.
  2022: slope 0.6 % to about 0.7 %; the active width converges from every starting width, the belt
  width keeps its history). None keeps a single channel whose banks rise with its bed except by
  rule.
- A gravel bifurcation at 1.2 of critical is past its stability limit at any realistic width /
  depth: unbalanced, and switching under deposition.
- Its ranked closures: (1) TWO WIDTHS: the width law's active width b, and a belt width B that
  receives the deposit, B / b setting the pattern (about 1 single thread, 2 to 4 wandering, 3 or
  more braided); (2) banks follow the bed inside the belt, with a slower outer floodplain and an
  avulsion trigger at one channel depth of superelevation; (3) keep the exchange as load times
  relief; (4) a braided transport law smoother in slope; (5) bar mode as a diagnostic only;
  (6) an explicit network of threads: heavy.

## Where the evidence now points (mine; for AW)

Five reports agree on one structure: an ACTIVE width that carries the load near threshold (what the
width law already gives), inside a BELT whose surface is bar tops, reworked by avulsion and thread
switching fast enough that it rises with the bed; and outside the belt a true floodplain that
changes slowly. In the model's terms the exchange between channel and floodplain has two parts
with very different rates: fast within the belt, slow beyond it. A constant Xi is the slow one.
That would replace AW's channel-or-floodplain binary by three surfaces (threads, belt, floodplain)
of which the middle one is new, and its width B_belt a state or a closure.


## GRLP's equilibrium against the Tofelde equilibria (2026-12-06; docs/analysis-tofelde-2019/EQUILIBRIUM.md; the agent's analysis)

AW: some runs reached an equilibrium that is not GRLP's; the cause a mystery. The agent's result:
- The flume's reference equilibrium is real and repeatable: S = 0.0719 +- 0.0033 (9 phases, 7 runs).
- GRLP (Q_s = k_Qs I Q S^(7/6)) predicts S = 0.269 there, 3.7 times too steep; its threshold width at
  the measured slope is 6.2 to 7.4 m against 0.26 to 0.42 m wetted. A multiplier of 4.67 on k_Qs
  fits the reference slope (AW's 2019 script used 4.64) and neither the perturbed states nor width.
- Exponents of the equilibrium slope, pooled over 13 phases: +0.082 +- 0.044 on Q_s and
  -0.467 +- 0.084 on Q_w (GRLP +0.857 and -0.857). The Q_w x2 step alone gives -0.71. Width went
  the other way from GRLP's (narrower when Q_w doubled).
- GRLP's own transport law (Wong and Parker) AT THE MEASURED WIDTH AND SLOPE, no fitted
  coefficient, gives the supplied load within a factor 0.98 to 1.88 in 11 of 12 steady phases. So
  the mismatch is in the THRESHOLD-WIDTH CLOSURE, not the transport law.
- Its ranked hypotheses: (1) not a Parker threshold channel: Shields about 0.32, 5 to 6 times
  critical, nearly constant across phases; (2) laminar to transitional flow (Re 104 to 924), depth
  7 to 10 grains, Froude 2 to 3, Weber about 1: Manning-Strickler does not apply; (3) Q_s,out is
  2.2 to 5.6 times Q_s,in at the reference state (wall erosion or sampling bias); (4) the supply
  steps were far too short to reach GRLP's equilibrium (needs 29 to 49 h; so the Q_s exponent is a
  lower bound); (5) the profile responds 25 to 40 times faster than GRLP's diffusion.
- UNVERIFIED in its file: the critical Shields values it used (from memory). Widths from a figure.

## AW's decision (2026-12-06): three levels

"3-level model: this can work as a better approximation for braiding. In general, it seems a way
to emulate threads that are not rectangular and fully covering the channel belt. Single-thread
channel: channel=threads=belt."

## First draft of the three levels (mine; NOT built; for AW to correct)

Surfaces, per node, with their widths and elevations:

| level | width | elevation | what it is |
|---|---|---|---|
| threads | b (the width law's, as now) | z_t | the bed that carries the load, near threshold |
| belt | B_b, with b <= B_b <= B | z_b | bar tops and abandoned threads, reworked by the threads |
| floodplain | B - B_b | z_f | beyond the belt; changes slowly |

Bank height of the threads against the belt H_b = z_b - z_t; of the belt against the floodplain
z_f - z_b (either sign: an aggrading belt stands above its floodplain; an incised one below, with
the old floodplain as a terrace).

Bed-material balances per unit length (lambda the porosity; Q_c, Q_b, Q_f the loads carried over
each surface; X the exchanges, positive outward):

    (1 - lambda) b           dz_t/dt = - dQ_c/dx - X_tb   (+ the width law's terms, as now)
    (1 - lambda) (B_b - b)   dz_b/dt = - dQ_b/dx + X_tb - X_bf   (+ terms of dB_b/dt)
    (1 - lambda) (B - B_b)   dz_f/dt = - dQ_f/dx + X_bf          (+ terms of dB_b/dt)

Their sum is the valley's Exner equation, whatever the exchanges: mass is conserved by form.

Exchanges, both of the present form (a relaxation of a bank height towards the depth above it, at a
rate of a fraction of the load per channel section):

    X_tb = Xi_b Q_c (h - H_b) / (b h)            threads with belt:   Xi_b near 1 (AW: at most 1)
    X_bf = Xi   Q_c (h - (z_f - z_t)) / (b h)    belt with floodplain: Xi the field value (0.004 to 0.15)

Xi_b near 1 stands for threads that switch and avulse across the belt (XES02: reworking rises with
aggradation by avulsion; near-threshold splits are unbalanced and switch); the sweep on the cobble
river shows that the present model with Xi of 0.3 to 1 aggrades, steepens and widens in one part
per step. Xi stands for the belt's edge moving into the floodplain, the present term.

Limits to hold, as tests:
- B_b = b (no belt): the present two-level model exactly. AW's single thread: channel = threads =
  belt.
- B_b = B (no floodplain) with Xi_b = 1: the present model at full exchange, which a test already
  holds against the self-formed (GRLP) solver.

OPEN, for AW:
1. The belt's width B_b: a state with its own law (it widens where threads erode its edge: the
   width law's widening against the floodplain's bank; it narrows where its surface is abandoned),
   or a closure (B_b / b from the pattern: about 1 single thread, 3 or more braided, the agent's
   reading of Bertoldi et al. 2026)?
2. Water over the belt: at the threads' stage the belt is under h - H_b of water where that is
   positive (AW: much of the braidplain is inundated at effective flow). Does it carry load (Q_b),
   and by what law?
3. The fast exchange: a constant Xi_b = 1, or a rate that rises with aggradation (avulsion after
   about one channel depth of aggradation: DB07)?
4. Stiffness: with Xi_b = 1 the threads' banks are held at the depth, which removes the knife edge
   measured at the head (1 cm of rise against the banks swung the width by tens of km/yr); to be
   checked, not assumed.

## The balance of lateral bed-load fluxes at a bank (2026-12-06; mine; docs/analysis-bank-balance/balance.py)

AW: the Tofelde bed stands at about six times threshold; could lateral transport towards the banks
hold it? "I intuit that we would expect rapid widening." Lajeunesse, Malverti and Charru 2010 (read
by me in his library): turbulent, flat bed; transverse grain velocities Gaussian about zero, spread
0.2 to 1 of the mean streamwise velocity; "identical" to viscous flow.
Balance on the first rise of a bank: diffusion up it over gravity down it,
R = m (lambda / h_0) / (1 - theta_c / theta_0), lambda = 0.12 D (Abramian et al. 2019 as read by an
agent; NOT read by me). R is 0.02 to 0.03 for the Tofelde reference state (h_0 = 8 D, stage 5.7) and
0.005 to 0.007 for the scanned thread; even at Parker's 1.2 it is 0.09 to 0.14. A bank stands only
within about 2 % of threshold. So bed-load diffusion cannot hold a bed at six times threshold:
the net flux is down the bank, and the retreat it gives is fast (4.4 cm/min for a 4.4-mm bank at
the reference load; 0.4 cm/min for the 44-mm valley wall). AW's intuition holds. The observed
widen-and-collapse cycles of 15 to 20 cm in tens of minutes are of that order.
ASSUMED: |dz/dy| / mu = 1 at the bank; stress as the depth; lambda from a laminar flume.

## Downstream against cross-stream transport across the scanned sections (2026-12-06; mine; docs/analysis-bank-balance/cross_stream.py)

AW asked where the net cross-stream input matches the downstream export. On 53 sections of the
Savi-type scan (stage for 95 mL/s; stress from the local depth; Wong and Parker downstream; lateral
flux = diffusion + gravity, lambda 0.12 D, gravity coefficient 0.25 and 0.88):
- downstream load of a section: median 1.51e-6 m3/s of solids, against a supply of 0.84e-6;
- gravity is about 84 times diffusion; the net cross-stream input is NEGATIVE on the flanks (every
  cell shallower than 0.5 of the greatest depth loses) and POSITIVE in the deepest quarter (0.76 of
  cells gain): bed load moves from the flanks into the thalweg;
- no net input at h / h_max of about 0.6 (quartiles 0.45 to 0.83);
- the downstream distance over which the net cross-stream input to a strip equals the downstream
  flux through it: about 1 m (coefficient 0.25) or 0.3 m (0.88), in every depth band;
- in the thalweg the input is 2.1e-5 to 7.4e-5 m/s of solids: a thread 3.6 mm deep fills in minutes.
So the threads are not steady shapes: their flanks cut back and their thalwegs fill, on a length
of a few channel widths. Smoothing 1 cm across the section (my choice); depths a few times the
scan's vertical resolution.

AW (2026-12-06) on the wording of the cross-stream fluxes: what these notes and the scripts call
"gravity" is gravity AND fluid stress: grains set in motion by the fluid stress, deflected down the
cross slope by gravity (the term - G q_x dz/dy is proportional to the stress-driven flux q_x). Read
"gravity" so wherever it stands above.

## IMPORTANT (AW, 2026-12-07: "Save this as an important piece of information.")

On the scanned threads the margin by the lateral balance (outward diffusion of bed load at least
the inward gravity term) and the margin by the threshold of motion are the same place within the
scan's resolution: threshold depth 0.167 mm (1.2 D); the balance cells 0.013 mm deeper (quartiles
0.008 to 0.018 mm; about 8 % above threshold in stress), 0.5 mm across the bed from the threshold
line (pixel 1 mm; wetted width 137 mm); diffusion at least the gravity term over 0.6 % of the
transporting width. `docs/analysis-bank-balance/cross_stream.py` and `.out`. Also kept in the
memory note `margin-diffusion-equals-threshold`. Limits: depths computed from a stage, not
measured; scan not shown to be at equilibrium; 1-cm smoothing; the decay height an agent's reading.

## Thread-by-thread test of closure (2026-12-07; docs/analysis-bank-balance/THREADS-TEST.md; the agent's analysis)

AW's idea, developed with me: a thread that loses water shallows, its flanks still feed its thalweg
while its export falls, so it fills and closes. Tested on two dry scans (minor against main thread:
net lateral input to the thalweg over downstream export, as a filling length).
RESULT: UNDECIDED, and the reasoning has a hole. DEM 1: the sign depends on the smoothing of the
section (minor / main filling length 0.69 at 5 mm, 1.05 at 10 mm, 3.7 at 20 mm); threads are 1 to
3 DEM levels deep. DEM 2: minor threads fill relatively faster (0.20 to 0.37; 16 of 18 pairs), but
they are narrow, fully driven threads against the wall that persist, not starved ones. Across all
threads the filling length follows width and depth, not discharge share. The one thread seen to
end lost water downstream while its filling length GREW to 5 to 10 m; its thalweg rose about 4 mm
against the other's and the bar between them flattened.
THE HOLE (the agent's, and I agree): in this flux law both lateral terms are proportional to the
downstream flux, so a thread that loses export loses lateral input in the same proportion; only
its shape sets the filling length. A starved thread does not fill faster by this mechanism.

## Repeat topography of field braided rivers (2026-12-07; FIELD-REPEAT-TOPOGRAPHY.md; the agent's readings)

- Thread bottoms fill while flanks and bar tops erode (Bakker et al. 2019, nearly every period);
  threads are abandoned after filling by about one thread depth (Waimakariri, Rees, Bès), and new
  channels cut through bars.
- The filling is fed by bed load routed from a nearby ERODING MARGIN, not from the thread's own
  flanks: the downstream-routing route that the thread-closure test (THREADS-TEST.md) lacked.
- Feshie (Wheaton et al. 2013, read in full): braiding mechanisms 61 % of change, net
  depositional; bank erosion 17 %, the largest local source. Tagliamento: margins retreat up to
  half a thread width per flood; avulsive shifts 2 to 3 thread widths.
- Active fraction of the wetted width or braidplain: under 30 % (Sunwapta) to 75 % (Borgne),
  rising with stage. Rees 2-D model: 40 % of the active area at Shields 0.038 to 0.05 at peak flow.
- No repeat-topography paper tabulates thread width / depth (a negative result).
- Smallest open first downloads: Rees example, Zenodo 10.5281/zenodo.7261536 (28.3 MB, two 0.5 m
  DEMs with wetted channels); Feshie example, 10.5281/zenodo.7261352 (33.1 MB, five DEMs).
  NOT DOWNLOADED; AW's word needed.

## Bar fields at field scale in ANUGA (2026-12-07; docs/analysis-bar-field-fieldscale/NOTES.md; the agent's analysis)

Gravel, S 0.005, D 45 mm; threshold thread at 1.2 of critical: depth 0.88 m, 56 m wide for
100 m3/s (width / depth 64). The laboratory agent's staggered bars at that scale, 14 runs (stages
from bar tops barely covered to 1.2 relief over them; relief, margin slope, wavelength, bar width),
plus one sinuous single thread at 0.44 to 2.1 of the threshold width. Converged; mesh check 1 to 9 %
on flow, 25 % on net margin flux.
- ANUGA stress against the depth-slope product: median 0.9 to 1.2; 1.5 on shallow ground, 0.4 in
  pools. The depth-slope product over-predicts the load 1.3 to 5 times.
- Bar field: below bar-top stage the transport is on bar heads and diagonal saddles, crossed by the
  flow at TENS OF DEGREES: ADVECTION by the turning flow is the whole net margin flux; the gravity
  term is 1 to 5 % of the load, diffusion at most 0.6 %. Threads mostly SHIFT (one margin cut, the
  other built) rather than widen or narrow; widening follows the along-stream acceleration of the
  thread (correlation 0.65); the share of threads widening falls from 0.72 at 1.05 of critical to
  0.37 at 1.26.
- Sinuous single thread: flow within about 1 degree of its margins; the gravity term wins at every
  width tried; no width balances.
- Its candidate closure (HYPOTHESIS): margins balance at a section-mean Shields stress of about 1.1
  to 1.15 of critical (pooled 1276 sections; 9 of 12 runs; against it: three runs, the sign follows
  acceleration more than stress, and the sinuous thread never balances). Its plainer reading:
  margins PARALLEL to the flow are cut until they reach threshold (Parker's argument; diffusion is
  far too small at field scale); margins CROSSED by the flow move with its convergence and
  divergence.
- Above bar-top stage: 95 % of the belt transports; threads nearly vanish; the bed is closest to
  balance (imbalance index 13 against 41 to 50 below).
- Not done: a laterally periodic domain (mode had no effect with walls on the outer rows); other
  slopes or grain sizes; unsteady flow; morphodynamic evolution.

## Bar fields at laboratory scale in ANUGA (2026-12-07; docs/analysis-bar-field/NOTES.md; the agent's analysis)

AW's staggered field (Fourier mode 2, lobate unit bars; defaults from the scan: belt 0.48 m, slope
0.077, relief 5 mm, wavelength 1 m) and the REAL scanned bed, 9 runs (three discharges, two
roughnesses), ANUGA 4.1.0, converged (sections within 1 % of the inflow; mesh 10 against 5 mm
within 0.5 degree on flow).
- The water does not stay in the threads: a supercritical sheet (median depth 0.8 to 0.9 mm,
  Froude about 2.2) covers most of the floor, bar tops included.
- Stress against the depth-slope product: 1.2 to 1.6 in sheets under 1 mm, 0.6 in threads 2 to
  4 mm deep, 0.06 in the deepest pools.
- On bar margins the flow runs 16 to 25 degrees DOWN the flanks into the threads; holding a margin
  would need 0.6 to 2.8 degrees UP them. The turning flow carries bed load downslope about 100
  times as much as the gravity term, in the same direction. Bars lose sediment and threads gain it
  on every run: the bars decay.
- ANSWER: at laboratory scale flow steering does NOT supply the missing flux; it adds to the
  gravity term. Hypothesis: at Froude 2 and millimeter depths the water follows the steepest
  descent of the bed.
- Contrast with the field scale (subcritical, previous section), where the flow crosses bar heads
  and saddles and moves margins sideways: the two scales behave differently.
- Not done: field scale by this agent (the other agent did it); a 2.5 mm mesh; a minimum-depth check.

## Thread geometry over time, Trento and Savi NC2 (2026-12-07; docs/analysis-thread-lifecycle/NOTES.md; the agent's analysis)

Downloads authorized by AW (Trento 2.5 MB; Savi NC2 767 MB, unzipped 3.4 GB, git-ignored). Savi
NC2: 17 dry scans 30 min apart, 489 overhead frames about 1 min apart (registered by a fitted
scale and shift). Threads tracked per cross-section.
- Lifetime: median 32 to 35 min (10th to 90th percentile 11 to 95 min; n 216 and 261); lower
  bounds (a thread that moves more than half its width in 30 min counts as death and birth).
- Birth: about half reoccupy old paths; the old bed is cut by 0.80 of the new thread's relief
  below the fan, 0.25 above it (where threads are partly built by deposition beside them).
- NO "deep and narrow, then wide and shallow" pattern: below the fan width grows 86 to 141 mm,
  relief 6.8 to 9.2 mm, width / relief 13 to 17 with age (n 1465 tracks); new threads are no
  steeper than the reach.
- FILL AT ABANDONMENT, in units of the thread's own greatest relief: 0.84 in the aggrading reach
  (n 229), 0.67 below the fan (n 312); over all deaths 1.00 and 0.45. So "abandoned after filling
  by about one thread depth" holds where the bed aggrades, and about half that where it does not.
  35 to 45 % of threads filled with water still on them; 21 to 23 % lost their water first.
- Lateral jump to the nearest new thread: 1.0 to 1.6 thread widths. Trento agrees (fill 0.35 to
  0.50 of relief at death, jump 1.4 to 1.9 widths, no steepening), with too coarse a time spacing
  to resolve life cycles.
FOR THE RESET RATE (mine): in the aggrading reach the fill before abandonment is close to one
thread depth, supporting rate = aggradation rate / thread depth there.

## AW's answers to the four open questions of the three-level draft (2026-12-07, his best guesses)

1. Belt width: "a closure that results from discharge and stress and sediment transport" (not a
   free state).
2. Load over the inundated belt: "should carry sediment load so long as it's capable of carrying
   that sediment."
3. The fast exchange: "I'm not sure if the exchange coefficient should rise with aggradation, or if
   it should just stay the same with the depth part of the equation managing the exchange." (The
   exchange is a relaxation of bank height toward the depth at a rate proportional to the load; the
   depth term already strengthens it as the bed rises. Open; a test could tell the two apart: the
   cobble case at Xi 0.1 with the depth term alone against the reset rate added.)
4. Stiffness: "I'm not sure and slightly afraid." To be measured before it is designed around.
