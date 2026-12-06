# Laboratory experiments on aggrading braided and gravel/sand-bed rivers

STATUS: COMPLETE (2026-12-06)

Question (agent 1 of 2, laboratory): under oversupply or base-level rise, where does
deposition go across the section, what happens to width, depth and thread count, how fast
do channels move laterally, how does slope respond, and which experiments have open data?
Andy's picture to test: deposition across the full bank height, first and strongly along
the banks (bars to the water level), so the channel narrows and keeps its depth; with more
oversupply, braiding into broad, shallow, steep threads that still pass sediment.

Rule: every finding cites a source opened in this session (local path or URL, section or
figure). "NOT READ" marks anything not opened. Interpretation is marked "Interpretation:".

## Findings

### E1. Lateral mobility scales with sediment flux per unit channel cross-section; aggradation rate does not set mobility but makes avulsions (Wickert et al. 2013)

Source: Wickert, A. D., Martin, J. M., Tal, M., Kim, W., Sheets, B., and Paola, C. (2013),
River channel lateral mobility: metrics, time scales, and controls, J. Geophys. Res. Earth
Surf. 118, doi:10.1029/2012JF002386. Local PDF read (abstract; Sections 2, 6.1-6.5;
Table 2 footnotes; Figs. 8, 9).

Note on the citation: the task brief gives doi:10.1002/jgrf.20059 for this paper. That DOI
is Pitlick, Marr and Pizzuto (2013), JGR-ES 118, 553-570 (verified from both PDFs' headers).
Wickert et al. (2013) is doi:10.1029/2012JF002386.

Source says:
- Experiments: SAFL fan deltas DB03-1 (Sheets et al. 2007), DB03-2 (Martin 2007), XES02
  (Kim et al. 2006, subsidence plus cyclic base level), and braided-plus-vegetation BV (Tal
  and Paola 2007, 2010; 16 m long). DB03 deltas prograded to a fixed radius, then base level
  rose to hold "a purely aggradational delta of uniform size" (Sec. 2, [6]).
- Model: P = P_mig + P_av; P_av = b (sigma / h) H(sigma) (avulsion magnitude = total width
  of all threads, frequency = aggradation rate / mean depth, after Jerolmack and Mohrig
  2007); P_mig = epsilon q_s / (1 - lambda_p) with q_s = Q_s / (b h) (Eqs. 25, 29).
- "Rates of channel planform change increase with increasing sediment flux ... Aggradation
  does not noticeably affect channel mobility, but induces avulsions that allow the
  channels to more rapidly rework the fluvial surface." (abstract). Fig. 8C: no relation
  between mobility and the superelevation criterion; XES02 is the key case because its
  aggradation rate (base level) was "decoupled from its constant sediment input" ([34]).
  The authors attribute this to noncohesive banks that "allow the channels to migrate much
  more rapidly than they move by avulsion."
- Fig. 9: faster base-level rise made the channel "more avulsive" and it "more rapidly
  visit[ed] the whole fluvial surface."
- In the braided run BV-1, epsilon = 1: "barforms moved at the same rate as the bed
  material" ([40]). Vegetation cut migration 17-fold (1.56 to 0.09 m/hr) but epsilon only
  2.6-fold ([38]).
- Channel widths are normally distributed about the mean (Sec. 7.1, Fig. 4).
- No data-availability statement found in the text (grep for "availab").

Interpretation: on point 3, this is the cleanest laboratory support for mobility ~ q_s
(per unit width and depth) and for avulsion time ~ h / aggradation rate as a separate
mechanism. It is silent on where deposition sits in the cross-section.

### E2. Avulsion frequency rises steeply with feed rate on an always-depositional sand fan (Bryant, Falk and Paola 1995)

Source: Bryant, M., Falk, P., and Paola, C. (1995), Experimental study of avulsion frequency
and rate of deposition, Geology 23(4), 365-368. Local PDF read (all text). Already summarized
in ../analysis-channel-filling-literature/PHYSICS.md F4; numbers added here.

Source says: basin 1.6 m x 3 m x 0.3 m; Q = 0.151 L/s held; 12 runs at 8 feed rates,
10.25-34.00 cm^3/s; "At no time during the runs was clear water allowed to flow, so the
system was always depositional." Below 15.75 cm^3/s no stable avulsing system developed;
above 19.25 cm^3/s always avulsing. Fans went through three phases: sheet flow (>50% of fan
wet, no channels), then unstable channels "prone to bifurcation" with short-lived crevasse
splays, then "a single channel that was solely responsible for sediment distribution",
distributing sediment by apical avulsions. Avulsion frequency rose with sedimentation rate
then stabilized "as mass flows began to influence deposition"; the added volume needed to
trigger an avulsion fell with sedimentation rate. Introduction cites the superelevation
mechanism: sedimentation "tends to occur at higher rates near the channel than farther out
in the flood plain (Pizzuto, 1987)".

Interpretation: for Andy's picture, the experiment shows a single active channel that fills
and switches, not a channel that narrows and holds depth. It is silent on cross-section
deposition geometry.

### E3. Increased bed-load input to a braided gravel reach: local aggradation, more unit bars, higher braiding intensity, avulsion (Ashmore 1991)

Source: Ashmore, P. (1991), Channel morphology and bed load pulses in braided, gravel-bed
streams, Geografiska Annaler 73A(1), 37-52 (JSTOR 521212). Local PDF read (abstract;
results on bed-load pulses, Fig. 6 description; conclusions).

Source says:
- Abstract: "Increasing bed-load input to a stream reach causes local aggradation,
  increased braiding intensity and an increase in the number of migrating, avalanche-face,
  unit bars."; mean active width and depth follow downstream hydraulic geometry with
  slope and discharge; braiding intensity rises with stream power (Kendall's tau z = 2.33,
  2.14 for P and N).
- Fig. 6 sequence (run 10, 21-24 h): before the pulse "the stream was reduced to a single,
  incised channel ... devoid of unit bars"; with the pulse, anabranches "became occupied by
  advancing, transverse and diagonal unit bars", causing "aggradation, renewed braiding
  activity (cut-off, avulsion and bar dissection), reoccupation by the flow of previously
  abandoned portions of the stream and construction of complex bars". "local aggradation
  promotes anabranch avulsion." "the response of the braiding index is slower and more
  persistent than that of the unit bars."
- "When the bed-load delivery rate declines, degradation begins and the braiding intensity
  (P) decreases." Transfer runs "from one aggradation zone (usually one or more complex
  bars) to another through intervening transport reaches which are usually zones of
  anabranch confluence."

Interpretation: SUPPORTS the second half of Andy's picture (oversupply -> more threads,
braiding; undersupply -> one incised channel). The deposition is as mid-channel unit and
complex bars and reoccupation of abandoned anabranches, i.e. at the scale of the braidplain,
not as bank-attached narrowing of a single thread. Ashmore does not report thread depth
holding constant through a pulse (transects "not measured with sufficient spatial or
temporal frequency" for that).

### E4. Braiding lowers transport capacity at a given discharge and slope, so a braided river needs a steeper gradient; internal aggradation-degradation cycles of 2-10 h (Ashmore 1988)

Source: Ashmore, P. E. (1988), Bed load transport in braided gravel-bed stream models,
Earth Surf. Process. Landforms 13, 677-695. Local PDF read (abstract; Discussion pp.
692-693).

Source says: ten self-formed Froude-scaled gravel braided runs, 60 h each, feed adjusted "to
achieve an equilibrium gradient". "a channel with smaller width and greater depth will have
a greater bed load transport rate for a given total stream power." Citing Gilbert (1914)'s
optimum form ratio (depth:width about 1:20): "the consequence of braiding is a reduction in
transport capacity and the need for increased gradient to maintain continuity ... they are
less 'effective' in transporting sediment than single channels with the same discharge and
slope". Bed-load fluctuations with periods of 2-10 h in the model "appear to consist of
agglomerations of bars causing local aggradation, increasing braiding intensity, and complex
bar development, followed by incision, erosion, and transfer downstream".

Interpretation: SUPPORTS the "steep" part of Andy's picture and adds a constraint: a
braided reach passes the load only by steepening, because spreading the flow over many
shallow threads lowers capacity at fixed Q and S. A model that braids under oversupply
should therefore also steepen; braiding is not by itself a way to pass more sediment at the
same slope. This is equilibrium data, not a measured aggradation transient.

### E5. Active width is a minority of wetted width in braided gravel rivers; braiding intensity rises with discharge and stream power (Ashmore 2009; Ashmore, Bertoldi and Gardner 2011; Bertoldi, Zanoni and Tubino 2009)

Sources (all local PDFs; abstracts and the sections cited):
- Ashmore, P. (2009), Intensity and characteristic length of braided channel patterns,
  Can. J. Civ. Eng. 36, 1656-1666 (abstract): "Only a subset of channels is active at a
  given time and this active braiding intensity reflects the limited number of channels
  that can sustain bed load transport as the flow is divided."
- Ashmore, P., Bertoldi, W., and Gardner, J. T. (2011), Active width of gravel-bed braided
  rivers, ESPL 36, 1510-1521, doi:10.1002/esp.2182. UWO Froude-scaled flume (about 1:35 of
  Sunwapta River), DEMs by photogrammetry during a constant-discharge run. "active width
  ranges up to 50% of the wetted width in formative conditions but the bulk of the results
  fall between 10 and 40%"; active width rises roughly linearly with dimensionless stream
  power (Fig. 11B) and with active braiding index. Sunwapta field reach: active width
  "typically, less than 30% of the wetted width".
- Bertoldi, W., Zanoni, L., and Tubino, M. (2009), Planform dynamics of braided streams,
  ESPL 34, 547-557, doi:10.1002/esp.1755. 14 runs, uniform sand, slopes 0.7, 1.3, 1.7%;
  "The sand feed rate was adjusted to maintain mass balance between long-term input and
  output"; "network complexity increases at higher values of water discharge and a larger
  portion of branches exhibits morphological activity."

Interpretation: all three are at (dynamic) equilibrium, so they are SILENT on the
aggradation transient. They matter for the model because "width" in a braided river splits
into wetted width and a much smaller active (transporting) width; a single-channel width b
in FluvTree corresponds more closely to the active width.

### E6. Imposed confinement at fixed slope: narrow = rectangular, full-width transport; wide = braided with a self-selected active width and nearly constant flux (Garcia Lugo et al. 2015)

Source: Garcia Lugo, G. A., Bertoldi, W., Henshaw, A. J., and Gurnell, A. M. (2015), The
effect of lateral confinement on gravel bed river morphology, Water Resour. Res. 51,
7145-7158, doi:10.1002/2015WR017081. Local PDF read (abstract; Sec. 2 methods; results
around Figs. 2-4).

Source says: 27 runs, flume 25 m x 2.9 m, slope 0.01, D = 1 mm, Q = 1.5-2.5 L/s, channel
width imposed 0.15-1.5 m; feed set "at a constant rate equal to the average sediment flux
exiting the flume". "The narrowest channels (0.15 m) were characterized by a plane-bed, a
near-rectangular cross section and intense sediment transport." 0.2-0.4 m: migrating
alternate bars, wavelength 7-10 widths. At 0.4 m, wetted but inactive areas appeared,
"associated with a significant decrease in the average bed load flux"; at 0.6 m active
width fell "below 70% of the total available width"; "Dry areas started to appear on the
tops of bars at a width of 0.8 m", braiding index > 1.5. For widths of 1, 1.25, 1.5 m "the
active width remained almost constant ... approximately 0.35, 0.42, and 0.5 m" for the three
discharges, and "the average sediment transport flux was almost constant, showing only a
minor decrease with increasing flume width." Up to 30% of the widest channel was dry.

Interpretation: the closest laboratory analog to FluvTree's imposed width b. Forcing a
channel wider than its self-selected active width drops the flux (the FluvTree failure in
a milder form); once there is room, the flow self-organizes an active width of its own and
the flux stops depending on the available width. This SUPPORTS Andy's point that the
braided state "still passes sediment". Equilibrium runs only; no aggradation transient.

### E7. Two- to threefold supply from bank erosion passed downstream with little aggradation, by transient bed fining; a widened channel at the old discharge aggrades (Pitlick, Marr and Pizzuto 2013)

Source: Pitlick, J., Marr, J., and Pizzuto, J. (2013), Width adjustment in experimental
gravel-bed channels in response to overbank flows, J. Geophys. Res. Earth Surf. 118,
553-570, doi:10.1002/jgrf.20059. Local PDF read (abstract; [24]; [43]; run 4-2 paragraph).
Builds on PHYSICS.md F9 (which covered the widening and run 4-2); the sediment-fate result
is new here.

Source says: D50 = 2 mm sand-gravel. "The mass of sediment supplied to the channel from bank
erosion during floods represents anywhere from two to three times the background feed rate.
Some of the sediment eroded from the banks is deposited, leading to slight increases in bed
elevation (Figure 5d), but the majority of the sediment supplied continues in transport"
([24]). "the volume of sediment introduced to the channel by bank erosion was substantial,
yet we did not observe significant aggradation ... the flow was capable of carrying the
additional load with little change in bed shear stress"; they attribute this to "transient
fining of the bed surface" and cite Eaton and Church (2009), where bed-state (texture)
changes "are sufficient to accommodate two to fourfold increases in sediment supply" in a
fixed-bank sinuous channel. "Exceptions to this generalization occur in active braided
rivers where bank erosion is more pervasive, and where higher width-depth ratios favor
deposition of mid-channel bars which then force lateral instability" ([43]). Run 4-2: after
widening, the original bankfull discharge "was no longer able to transport the supply ...
the channel began aggrading" and the run was stopped.

Interpretation: CONTRADICTS (or at least adds a step before) Andy's picture for moderate
oversupply in mixed sediment: the first response observed is surface fining that raises
capacity at nearly fixed geometry, not bank-attached deposition. A unisize-gravel FluvTree
has no access to this response. For a channel already too wide, aggradation follows
(F9); the experiment does not say whether narrowing or braiding came next.

### E8. Fan channels bypass, then backfill from the toe upstream, then flood as sheet flow and re-incise; slope and channel geometry did not change with a fourfold change in feed (Reitz and Jerolmack 2012)

Source: Reitz, M. D., and Jerolmack, D. J. (2012), Experimental alluvial fan evolution:
channel dynamics, slope controls, and shoreline growth, J. Geophys. Res. 117, F02021,
doi:10.1029/2011JF002261. Local PDF read (abstract; [11], [19], [31], [37], [44], [52]-[53];
Figs. 4, 11, 12 captions).

Source says: bimodal coarse/fine noncohesive grains, constant water and sediment influx,
fan in a 1 m x 3 m tank (critical Shields stress about 0.3, laminar regime). Avulsion
sequence (Fig. 4): the system "(a) strongly channelizes, (b) pushes out the shoreline, (c)
flares out locally to establish a semi-circular lobe, (d) backfills, (e) floods, and (f)
channelizes." "for a large part of the avulsion cycle ... the upper reach of the channel
acts mostly as a sediment bypass system, as deposition begins at the shoreline and the
channel slowly backfills" ([11]). "The deposition is then accelerated by the increase in
flow width at the lobe" ([52]). "the slope associated with distraining grains will likely
change as the filling channel forces a wider and shallower flow" ([19]). "measured channel
geometries did not vary much between R5 and R20, though coarse sediment supply was varied by
a factor of four" ([37]); "the slope did not vary between runs, though the (coarse grain)
feed rate varied by a factor of four" ([44]); channel geometry matched threshold
canal (Lacey/Savenije) predictions (Table 3). Avulsion time increases with time and
decreases with feed rate.

Interpretation: CONTRADICTS Andy's picture in this setting. Under steady oversupply on a
fan the channel did not narrow to hold depth; it filled (backfill), the flow went
unconfined (sheet flow), and a new threshold channel was cut elsewhere. Supply set the
avulsion period, not the channel size or slope. The "filling channel forces a wider and
shallower flow" is the FluvTree failure mode, observed. Caveat: laminar, small-scale fan
with a free lateral boundary; the incised channel is a threshold canal, and the
aggradation is driven by progradation (backfilling), not by a rising bank surface.

### E9. Threads of a laboratory braided river are self-similar threshold channels (Reitz et al. 2014)

Source: Reitz, M. D., Jerolmack, D. J., Lajeunesse, E., Limare, A., Devauchelle, O., and
Métivier, F. (2014), Diffusive evolution of experimental braided rivers, Phys. Rev. E 89,
052809, doi:10.1103/PhysRevE.89.052809. Local PDF read (abstract; Sec. II methods; Sec. III
channel geometry, Figs. 3-4).

Source says: glass beads d = 0.261 mm, box 1.5 m x 0.75 m, Qs = 7.56e-8 m^3/s, Qw = 5.00e-5
m^3/s, initial tilt 2.1 degrees, outlet free so slope "free to evolve to an equilibrium
value"; topography and water depth scanned every 5 min for 6.7 h (method of Limare et al.
2011). Mean thread depth h ~ 1 mm, total wetted width W = 0.20 m, Re = 250. Median thread
width/depth = 53, "established within a few scans and thereafter remained approximately
constant". Shields stress "approximately constant with a value tau* ~ 0.06-0.08 across most
of the channel, with a decline at the outer margins" (Fig. 4).

Interpretation: SUPPORTS treating each braided thread as a near-threshold channel of its
own, which is what FluvTree's b, H closure describes. The run is at (approach to)
equilibrium, so it is silent on cross-section deposition during aggradation.

### E10. On fan deltas the aggrading phase is sheet flow (wide, shallow); channels are the erosional phase (Kim and Jerolmack 2008)

Source: Kim, W., and Jerolmack, D. J. (2008), The pulse of calm fan deltas, J. Geol. 116,
315-330. Local PDF read (abstract; results around Figs. 3-4).

Source says: "Sheet flow over the fan surface induces deposition and an increase in fluvial
slope and curvature to a point where the surface geometry is susceptible to a
channelization instability ... Channelized flow results in incision and degrading of the fan
surface to a lower slope, releasing a pulse of sediment". Wet fraction cycled between 15%
and 45% over 2-3 h in XES 02 and between 20% and 75% over 8-10 h in XES 05. The cycle (Fig.
3E): "(1) channel cutting and flow focusing, (2) channel avulsion and lateral migration, (3)
backfilling, and (4) sheet flow deposition." A flow divergence "gradually shifted upstream,
backfilling the fluvial surface and returning the flow to a tabular style"; "During these
backfilling episodes, little sediment reached the shoreline"; "the high deposition
associated with sheet flow tended to smooth the fluvial surface."

Interpretation: CONTRADICTS the "narrow and keep depth" half of Andy's picture for
noncohesive fans: storage happens while the flow is wide and shallow, and the channel
re-forms by incision, not by bank-attached deposition. It SUPPORTS the "broad, shallow,
steep" end state as the aggrading configuration, and steepening during aggradation.

### E11. Steady base-level rise doubled topset aggradation and halved the channel-network time scale in a cohesive delta (Martin et al. 2009)

Source: Martin, J., Sheets, B., Paola, C., and Hoyal, D. (2009), Influence of steady
base-level rise on channel mobility, shoreline migration, and scaling properties of a
cohesive experimental delta, J. Geophys. Res. 114, F03017, doi:10.1029/2008JF001142. Local
PDF read (abstract only).

Source says: base-level rise forced "a twofold increase in topset aggradation"; "channel
network mobility" increased, "reducing the autogenic channel time scale from 23.5 to 12.5
h and supporting a positive correlation between deposition and channel avulsion frequency";
shoreline time scale 28.3 h (progradation) vs 9.5 h (aggradation); "a more active fluvial
surface during fan aggradation by a factor of 2 to 3, similar to the increase in aggradation
rate."

Interpretation: on point 3, SUPPORTS avulsion/mobility time ~ depth / aggradation rate in a
cohesive (persistent-channel) setting, in contrast with the noncohesive XES02 result in E1.

### E12. Narrowing to one thread needed bank strength (vegetation) so that bar deposition could keep pace with bank erosion; oversupply then aggraded, widened, and drove cutoffs and avulsion (Tal and Paola 2010)

Source: Tal, M., and Paola, C. (2010), Effects of vegetation on channel morphodynamics:
results and insights from laboratory experiments, Earth Surf. Process. Landforms 35,
1014-1028, doi:10.1002/esp.1908. Local PDF read (abstract; methods on feed; Results:
morphodynamics; bend growth and cutoffs; avulsion; discussion).

Source says: initial steady braiding in noncohesive sand; feed matched to output over 40-120
h. With alfalfa, the new steady state was one or two single-thread channels "narrower and
deeper than the original braid channels". "In the braided state, bank erosion by local high
shear stresses is rapid, and thus often not matched to deposition on the opposing bank. This
imbalance leads directly to channel widening, bar formation, and in some cases, channel
splitting"; with vegetation, plants "slow the rate of bank erosion ..., allowing deposition
on the opposing bank to keep up". Debris jams caused "a local bottleneck that caused the
channel to widen and aggrade". The avulsion "was driven by superelevation of the active
channel above the mean elevation of the floodplain", caused by "aggradation in the main
channel" plus reactivated floodplain channels. Authors: the channels did not fully meander
partly because of "sediment storage that led to aggradation and drove channel cutoffs and
avulsions. Had the sediment input been simultaneously adjusted to the transport rate ... the
aggradation rate would likely have been slower".

Interpretation: SUPPORTS bank-attached deposition as the narrowing mechanism (point-bar
deposition matched to cutbank erosion), but only when banks are stronger than the bed; in
noncohesive braided sand the mismatch gives widening and splitting instead. Under
oversupply even the vegetated channel aggraded, widened locally, cut off and avulsed; it
did not narrow to hold depth.

### E13. Lowering supply narrows the active fluvial surface and slows channels (Bufe, Paola and Burbank 2016)

Source: Bufe, A., Paola, C., and Burbank, D. W. (2016), Fluvial bevelling of topography
controlled by lateral channel mobility and uplift rate, Nature Geoscience 9, 706-710,
doi:10.1038/NGEO2773. Local PDF read (abstract; discussion around Fig. 6; summary).

Source says: experiments over a 100-fold range in uplift rate and a 6-7-fold range in
sediment flux; mobility time scale T_f = e-folding time to rework the active surface, "which
has been shown to be strongly affected by sediment flux". "a small decrease in sediment flux
or increase in water flux is expected to increase the transport capacity and to cause: a
decrease in channel mobility; and a phase of incision accompanied by a notable decrease in
the area of the active fluvial surface". "in a simple equilibrium case, channel mobility is
controlled by sediment flux". The authors leave open "which mechanistic processes control
the width changes of the active fluvial surface following a change in sediment flux".

Interpretation: the mirror image of oversupply; SUPPORTS active-surface width and mobility
both rising with supply relative to capacity. Silent on cross-section deposition.

### E14. Aggradation adds bars rather than enlarging them; degradation coalesces bars and, in sand, leaves one incised channel with terraces (Germanoski and Schumm 1993) [ABSTRACT ONLY]

Source: Germanoski, D., and Schumm, S. A. (1993), Changes in braided river morphology
resulting from aggradation and degradation, J. Geol. 101(4), 451-466, doi:10.1086/648239.
Full text paywalled (publisher page returned HTTP 403); abstract read via OpenAlex API.
Body text NOT READ.

Source says (abstract): 43 runs in a 1.8 m x 18.3 m flume varying sediment load, size and
gradient. "Subaerially exposed braid bars were formed by the dissection and further
accretion of stalled linguoid dunes"; gravel beds stalled dunes into bars more often and
"were more intensely braided". "Aggradation resulted in the development of more bars rather
than in an increase in the size of preexisting braid bars." In degrading channels "the
number of braid bars decreased and average bar size increased due to the coalescence of
smaller braid bars"; degrading sand beds upstream developed "a single channel flanked by
terraces", while the downstream reach "remained braided as a result of continued delivery
of sediment from the incising reach."

Interpretation: SUPPORTS "more oversupply -> more threads" and gives the mechanism as
mid-channel bar initiation (stalled dunes accreting to emergence, i.e. bars built to and
above the water surface). It does not describe bank-attached deposition or depth holding.

### E15. Aggradation goes with channel multiplication and bar deposition; degradation with simplification and bar emergence (Hoey and Sutherland 1991) [ABSTRACT ONLY]

Source: Hoey, T. B., and Sutherland, A. J. (1991), Channel morphology and bedload pulses in
braided rivers: a laboratory study, Earth Surf. Process. Landforms 16, 447-462 (per
citation), doi:10.1002/esp.3290160506. Abstract via OpenAlex; full text NOT READ (closed).

Source says: 14 m x 3 m sand tray, bedload weighed every 15 min, bed surveyed every 4 h.
"Aggradation was associated with channel multiplication and bar deposition. Channel pattern
simplification occurred when degradation took place, and bars emerged from the water
flow." Bagnold's equation "generally overpredicts measured bedload transport rates when
applied to channels that were in equilibrium or aggrading."

Interpretation: SUPPORTS the oversupply -> multi-thread response; note that here bars
emerge during DEGRADATION (water level falls relative to bar tops), not by bars building up
to the water surface during aggradation.

### E16. Eightfold increase in supply to an aggrading braided river: avulsion frequency rises (sub- or near-proportionally), braidplain deposition nearly uniform across the basin, slope changes only twofold for a tenfold supply change (Ashworth, Best and Jones 2004, 2007) [ABSTRACTS ONLY]

Sources: Ashworth, P. J., Best, J. L., and Jones, M. A. (2004), Relationship between
sediment supply and avulsion frequency in braided rivers, Geology 32(1), 21-24,
doi:10.1130/G19919.1; Ashworth, P. J., Best, J. L., and Jones, M. A. (2007), The
relationship between channel avulsion, flow occupancy and aggradation in braided rivers:
insights from an experimental model, Sedimentology 54, 497-513,
doi:10.1111/j.1365-3091.2006.00845.x. Abstracts via OpenAlex; full texts NOT READ (closed).
(Volume and page numbers from memory, UNVERIFIED; DOIs verified via OpenAlex.)

Source says:
- 2004: "four Froude-scale model experiments of an aggrading braided river ... Ss was
  progressively increased over an eightfold range. The value of Af increases at a rate
  slower than the increase in Ss, contrary to the trend previously reported by Bryant,
  Falk, and Paola"; they suggest the Af-Ss relation depends on bed slope (unconfined
  braided river vs steep fan).
- 2007: "a strong, positive relationship between Ss and Af"; "the degree of channel
  switching does not influence the rate, or spatial pattern, of braidplain sedimentation";
  flow occupied the basin center longer than the margins, yet "braidplain sedimentation
  rates were nearly uniform both downstream and across the basin, and increased at
  approximately the same rate as increases in Ss. As a consequence, less frequent, and
  possibly short-lived, flows at the margins of the braidplain deposited and preserved more
  sediment per unit time". "An approximate order of magnitude change in sediment supply
  resulted in only a factor of two change in bed slope, probably due to both an increase in
  channelization and adjustment of the channel form that maintained sediment transport
  through the basin. This result suggests that linear diffusion models are unlikely to be
  applicable in landscape evolution models that possess aggrading multi-thread rivers".

Interpretation: the most direct laboratory test of points 2 and 4. SUPPORTS Andy's claim
that an aggrading multi-thread river adjusts channel number and form to keep passing
sediment, so that slope rises much less than a fixed-geometry model predicts. On point 1
the evidence is at braidplain scale: deposition is spread nearly evenly across the plain,
with the margins (rarely occupied) aggrading as fast as the center, which is consistent
with the whole surface, not only thalwegs, rising together. Whether this happens by bank
or bar-top deposition inside threads is not in the abstracts.

### E17. Peirce, Ashmore and Leduc (2018); Egozi and Ashmore (2009): active width and active braiding intensity track stream power; total network builds by migration and avulsion of the active network [ABSTRACTS ONLY]

Sources: Peirce, S., Ashmore, P., and Leduc, P. (2018), The variability in the morphological
active width: results from physical models of gravel-bed braided rivers, ESPL,
doi:10.1002/esp.4400; Egozi, R., and Ashmore, P. (2009), Experimental analysis of braided
channel pattern response to increased discharge, J. Geophys. Res. 114, F02012 (number from
memory, UNVERIFIED), doi:10.1029/2008JF001099. Abstracts via OpenAlex; full texts NOT READ.

Source says: Peirce et al.: ~115 h of runs, photogrammetric DEMs, sediment baskets; active
width "increases with total and dimensionless stream power and is strongly and positively
correlated with bulk change ... and active braiding intensity"; all "negligible below a
dimensionless stream power threshold value of ~ 0.09"; "results highlight the importance of
the active width, rather than the morphological active depth, in predicting volumes of
change and bedload transport rates." Egozi and Ashmore: "At equilibrium, the ratio of
active to total braiding intensity stabilized at about 0.4"; the total network "formed
progressively by migration and avulsion of the (less extensive) active network."

Interpretation: discharge-forced, not supply-forced; SILENT on aggradation. Useful because
the UWO runs have DEM time series and measured bed-load output (see Datasets).

### E18. Braided channel belts widen logarithmically then slow as flow shallows; the bed aggrades with sediment eroded from belt margins; deepest scours sit at belt margins and confluences (Limaye 2020; Zhao, Ganti and Limaye 2024)

Sources: Limaye, A. B. (2020), How do braided rivers grow channel belts?, J. Geophys. Res.
Earth Surf., doi:10.1029/2020JF005570 (abstract via OpenAlex; SAFL project page
https://cse.umn.edu/node/77706; full text NOT READ, AGU returned 403). Zhao, F., Ganti, V.,
and Limaye, A. B. (2024), Scour-depth variability controls channel-scale stratigraphy in
experimental braided rivers, J. Sediment. Res. 94, 302-312, doi:10.2110/jsr.2023.118 (full
text read from NSF PAR, https://par.nsf.gov/servlets/purl/10631641: abstract, Table 1,
results pp. 307-308).

Source says: SAFL main channel 37 m x 2.7 m, D50 = 0.42 mm, four runs: Q = 0.25 or 0.12
L/s, Qs = 0.001 or 0.002 L/s, initial slope 0.01 or 0.02 (Zhao Table 1). Limaye abstract:
"three phases ...: (1) meandering; (2) braiding, with logarithmic growth of the channel belt;
and (3) maturity, with slowing, localized growth due to decreasing flow depth". Zhao et al.:
"overall aggradation of the channel bed over time as material was eroded from the margins
of the channel belt and deposited on the bed"; mean net aggradation 0.21, 0.29, 0.18, 0.15
mm/h (Runs 1-4); "The largest scours (> 95th percentile) occur at the channel-belt margins
and confluence scours in the channel belt" (Fig. 6). Mean preserved cut-and-fill unit
thickness 0.31-0.62 of mean flow depth, correlated with normalized aggradation rate.

Interpretation: this is aggradation driven by bank erosion and widening, not by oversupply;
it is the opposite sequence to Andy's picture (bank material moves into the bed; the
channel widens and shallows). It shows what a noncohesive braided belt does when nothing
stops widening. The time-resolved topography makes it a strong candidate dataset (see
Datasets; repository not found).

### E19. In a subsiding experimental basin most deposition is by short-lived unchannelized flow; channels are conduits (Sheets, Hickson and Paola 2002); reworking time ~ flow cross-section / supply on steep braided fans (Cazanacli, Paola and Parker 2002) [ABSTRACTS ONLY]

Sources: Sheets, B. A., Hickson, T. A., and Paola, C. (2002), Assembling the stratigraphic
record: depositional patterns and time-scales in an experimental alluvial basin, Basin
Research 14, doi:10.1046/j.1365-2117.2002.00185.x. Cazanacli, D., Paola, C., and Parker, G.
(2002), Experimental steep, braided flow: application to flooding risk on fans, J. Hydraul.
Eng. 128(3), 322-330, doi:10.1061/(ASCE)0733-9429(2002)128:3(322). Abstracts via OpenAlex;
full texts NOT READ (closed).

Source says: Sheets et al.: "Lack of correlation between flow occupation and sedimentation
indicates that channelized flows serve mainly as conduits for sediment, while most
deposition occurs via short-lived unchannelized flow events"; the time for depositional
events to average to basin-scale patterns "can be scaled in terms of the time required for
a single channel-depth of aggradation, and in this form is constant through a four-fold
variation of experimental subsidence rate." Cazanacli et al.: average flow occupancy 21% of
the surface; "reworking time is proportional to the average cross sectional area of flow
and inversely proportional to the sediment supply."

Interpretation: Sheets et al. CONTRADICT the idea that aggradation is carried inside a
persistent channel by bank and bar-top accretion: in XES-type noncohesive basins, net
deposition is delivered by overbank or unconfined flow events, while channels mostly
bypass. Both SUPPORT point 3 scalings (time ~ h / aggradation rate; reworking time ~ A /
Q_s, i.e. mobility ~ Q_s / (b h), matching E1).

### E20. Fan deltas at constant forcing alternate channelized incision and sheet-flow aggradation to a critical gradient (van Dijk, Postma and Kleinhans 2009) [ABSTRACT ONLY]

Source: van Dijk, M., Postma, G., and Kleinhans, M. G. (2009), Autocyclic behaviour of fan
deltas: an analogue experimental study, Sedimentology 56, doi:10.1111/j.1365-3091.2008.01047.x.
Abstract via OpenAlex; full text NOT READ.

Source says: "The resulting decrease in channel gradient causes a reduction in flow
strength, mouth-bar formation, flow bifurcation and progressive backfilling of the
channel. In the final stage of channel filling, sheet flow coexists for a while with
channellized flow (semi-confined flow) ... During the period of sheet flow, the delta plain
aggrades up to the 'critical' gradient required for the initiation of autocyclic incision.
This critical gradient is dependent on the sediment transport capacity, defined by the
input conditions."

Interpretation: same as E8 and E10: CONTRADICTS narrowing-with-held-depth on noncohesive
fans; backfilling gives semi-confined then sheet flow, and aggradation steepens the plain.

### E21. With fixed banks, a two- to fourfold supply change is absorbed by bed state (texture); with erodible banks, by sinuosity and slope (Eaton and Church 2009) [ABSTRACT ONLY]

Source: Eaton, B. C., and Church, M. (2009), Channel stability in bed load-dominated streams
with nonerodible banks: inferences from experiments in a sinuous flume, J. Geophys. Res.
114, doi:10.1029/2007JF000902. Abstract via OpenAlex; full text NOT READ.

Source says: "bed state adjustments can accommodate a twofold to fourfold change in sediment
supply without otherwise affecting the morphology of a sinuous gravel bed stream channel
with nonerodible banks. In contrast, previously published experiments of the same kind but
with erodible channel banks suggest that changes in sediment supply are taken up almost
exclusively by changes in channel sinuosity and hence the reach-average water surface
gradient."

Interpretation: with E7, the laboratory record says moderate oversupply in mixed gravel is
first absorbed by surface fining (fixed banks) or by slope via sinuosity (erodible banks);
neither is cross-sectional narrowing. Relevant to FluvTree because both mechanisms need a
grain-size mixture or a planform degree of freedom that the model lacks.

### E22. Doubling sediment supply to a single braided sand channel: aggradation upstream, slope +11%, wetted width +83%; halving it back: instant narrowing (Tofelde, Savi, Wickert, Bufe and Schildgen 2019)

Source: Tofelde, S., Savi, S., Wickert, A. D., Bufe, A., and Schildgen, T. (2019), Alluvial
channel response to environmental perturbations: fill-terrace formation and
sediment-signal disruption, Earth Surf. Dynam. 7, 609-631, doi:10.5194/esurf-7-609-2019.
Full text read (open-access PDF: Sec. 2 methods; Sec. 3 results on slope and width, Fig. 6
caption; discussion; data availability).

Source says: SAFL box 4 m x 2.5 m x 0.4 m, quartz sand 144 um, reference Qw = 95 mL/s,
Qs,ref = 1.3 mL/s; seven runs. In IQs,in_DQs,in, Qs,in was doubled to 2.6 mL/s at 240 min
and returned to 1.3 mL/s at 480 min. "Sediment deposition in the channels followed a
decrease in Qw ... or an increase in Qs,in ..., which was, again, most recognizable at the
upstream end of the channel (Fig. 5e, f)." "increasing Qs,in ... led to channel steepening
from a slope of 0.070 to about 0.078 (11 % increase) and increased channel width from about
30 to about 55 cm (~ 83 % increase). The subsequent reduction in Qs,in decreased the channel
slope and caused an instantaneous channel narrowing to < 30 cm, followed by subsequent
widening back to the initial width of ~ 30 cm." "In all experiments, incision and terrace
cutting coincided with an instantaneous decrease in channel width, while aggradation
corresponded to an increase in channel width (Fig. 7)." Width = mean count of wet pixels
over 1200 cross sections (Fig. 6 caption), i.e. wetted width of the braided channel, not
thread width. Control runs varied 20-35 cm with no forcing. "The additional sediment
supplied upstream is deposited within the channel, resulting in aggradation, and is
therefore not detectable at the outlet."

Interpretation: CONTRADICTS "the channel narrows" at the scale of the wetted channel:
oversupply widened it by 83% and steepened it by 11%. It SUPPORTS the "broad, shallow,
steep braided planform" end state, reached quickly. It does not resolve individual thread
width or depth, so it cannot test whether threads hold depth. Andy is a coauthor; the
SEAD data (laser scans, overhead photos, time-lapse) could resolve thread geometry.

### E23. Braided threads do not balance bank erosion and accretion: they widen and fill until abandoned at about three times their initial width (Chadwick, Steel, Passalacqua and Paola 2022) [ABSTRACT ONLY]; channels move one width per ~10% of a depth of aggradation (Chadwick et al. 2021) [ABSTRACT ONLY]

Sources: Chadwick, A. J., Steel, E., Passalacqua, P., and Paola, C. (2022), Differential bank
migration limits the lifespan and width of braided channel threads, Water Resour. Res.,
doi:10.1029/2021WR031236. Chadwick, A. J., Steel, E., Williams-Schaetzel, R. A., Passalacqua,
P., and Paola, C. (2021), Channel migration in experimental river networks mapped by
particle image velocimetry, J. Geophys. Res. Earth Surf., doi:10.1029/2021JF006300.
Abstracts via OpenAlex; full texts NOT READ (Wiley 403; NSF PAR item 10372782 returned
"Not Found").

Source says: 2022: "braided channels in the experiment do not exhibit an equilibrium
between bank erosion and accretion. Instead, bank erosion outpaces lateral accretion,
causing individual threads to widen and infill until they are abandoned. Thread lifespan is
limited to the time it takes for threads to triple their width: tripling of the width
yields enough bank material to aggrade more than half the channel depth, at which point
flow is rerouted to a narrower thread." "Threshold channel theory accurately predicts the
median thread width, which is roughly double the initial width and two-thirds the limiting
width." 2021: migration rates "are reduced under lower sediment supply and during sea-level
rise"; "channel migration rates under non-cohesive conditions can displace channels a
distance comparable to their width in the time needed to aggrade ~10% of the channel depth".

Interpretation: the most direct experimental statement on point 1 for braided threads, and
it CONTRADICTS Andy's picture inside a thread: deposition is not first along the banks
building inward; the banks erode outward faster than they accrete, the eroded bank
material fills the bed, the thread widens and shallows, and the flow abandons it for a
narrower thread. Narrowing happens at the network scale (by switching threads), not inside a
thread. Which experiment and whether it was net aggrading are not in the abstract; check the
paper (the SEAD dataset doi:10.26009/s0ebatwp names it as an experimental braided river).

### E24. Central bar builds up toward the water surface; flanking channels deepen and cut into the banks; divided reaches are wider, steeper and shallower; aggradation alone need not braid (Leopold and Wolman 1957)

Source: Leopold, L. B., and Wolman, M. G. (1957), River channel patterns: braided,
meandering, and straight, USGS Professional Paper 282-B, doi:10.3133/pp282B. Read from the
text extraction already in the session scratchpad
(scratchpad/txt/Leopold__Wolman_-_Unknown_-_River_Cha_ne.txt; OCR quality poor in places):
abstract; island-growth section; flume section and Table 1 discussion.

Source says: "The growth of an island begins as the deposition of a central bar which
results from sorting and deposition of the coarser fractions of the load which locally
cannot be transported. The bar grows downstream and in height by continued deposition on
its surface, forcing the water into the flanking channels, which, to carry the flow, deepen
and cut laterally into the original banks. Such deepening locally lowers the water surface
and the central bar emerges as an island". "The growth of the gravel bar at first does not
affect the width of the stream, but when the bar gets large enough, the channels along its
sides are insufficient in width to remain stable. Widening then occurs by trimming the
edges of the central bar and by cutting laterally against the original sides". Flume:
"The central bar built closer to the water surface and extended itself downstream with
time"; "combination of lateral building and deposition on the bar surface"; in the
braided reach "continued aggradation was accompanied by continued steepening"; "If the
stream is competent to move all sizes comprising the load but is unable to move the total
quantity provided to it, then aggradation may take place without braiding. Hence ... braiding
is not a consequence of aggradation alone." "channel division is associated with increased
width of water surface, increased slope, and with decreased depth"; summed divided widths
1.05-1.70 times the undivided width in the flume, 1.6-2.0 in the rivers measured.

Interpretation: SUPPORTS "bars build to the water level" (vertical accretion on the bar top
until emergence, at constant discharge) and SUPPORTS depth being kept in the flanking
channels (they deepen). CONTRADICTS narrowing: total water-surface width rises, depth
falls, slope rises. The deposition is mid-channel (central bar), not bank-attached. The
remark that a unisize, fully competent stream can aggrade without braiding is directly
relevant to FluvTree's single-size gravel: the central-bar mechanism here needs a coarse
fraction the flow cannot move.

### E25. Four braiding mechanisms, all triggered by local aggradation and loss of competence; bar-top vertical accretion reduces bar-top depth and diverts flow over bar margins (Ashmore 1991, Can. J. Earth Sci.)

Source: Ashmore, P. E. (1991), How do gravel-bed rivers braid?, Can. J. Earth Sci. 28,
326-341. Local scanned PDF ("Unknown - Unknown - Ashmore91WhyGravelBraid_CANJESCI.pdf.pdf"),
OCR'd with tesseract in this session (scratchpad/ocr/ashmore1991cjes.txt); abstract,
definitions, central-bar and transverse-bar sections, discussion read. Page range from the
journal header seen in OCR (vol. 28, 1991); exact pages UNVERIFIED.

Source says: "braiding occurred by four different processes: deposition and accumulation of
a central bar, chute cutoff of point bars, conversion of single transverse unit bars to
mid-channel braid bars, and dissection of multiple bars." "The direct physical sedimentary
cause of primary braiding is essentially the same in all these processes: local
aggradation (often by stalling of bed-load sheets) and loss of competence in a lateral flow
expansion"; "Local short-term pulses in bed-load supply are often the trigger". Central bar:
"Gradually the central bar emerged further and was enlarged by the lateral and headward
accretion of portions of bed-load sheets". Transverse bar conversion occurs at constant
discharge: "dissection of the lobate bar appears to be the result of vertical accretion to
the bar surface causing a reduction in flow depth on the bar top, combined with a decrease
in the longitudinal gradient as the bar progrades downstream. The result is diversion of the
flow over the lateral margins of the bar". Braiding "need not necessarily involve exposure of
an inactive bar above the water surface". Chute cutoff development "depends to some extent
on bank stability" and needs "bend widening".

Interpretation: SUPPORTS bar-top accretion toward the water surface under (local) excess
supply, and the transition from one channel to several. The bars are mid-channel or
bank-attached point/alternate bars that are then cut off; in both cases the outcome is
more threads, not a single narrower channel of the same depth.

### E26. Gravel-mixture flume with alternate bars between fixed walls: moderate oversupply fills the thalweg first and smooths the bed; high oversupply fills the channel flat, then forms mid-channel bars and side channels and steepens it (Madej, Sutherland, Lisle and Pryor 2009)

Source: Madej, M. A., Sutherland, D. G., Lisle, T. E., and Pryor, B. (2009), Channel
responses to varying sediment input: a flume experiment modeled after Redwood Creek,
California, Geomorphology 103, 507-519. Full text read (PDF from
https://wpg.forestry.oregonstate.edu/sites/default/files/seminars/2008_Madejetal.pdf:
abstract; Sec. 3; Secs. 4.2-4.4; discussion of slope).

Source says: flume 12 m x 0.75 m, slope 1.2%, Q = 4.63 L/s, D50 = 1.0 mm, D84 = 3.2 mm,
initial alternate bars, width/depth 20-30; "channel migration was limited by the flume
walls". Moderate feed (A1): "the thalweg and active channel bed filled at the upstream cross
sections"; bar-to-thalweg relief "dropped from 4.0 to 2.8 cm. The bars showed little
change, and the channel planform remained the same"; "80% of increased sediment storage
volume occurred on only 22% of the channel bed area"; "only 47% of the bed exhibited any
fill". High feed (A2): "the channel completely filled in, then mid-channel bars and side
channels formed, and at some locations the main channel shifted to the opposite side of the
flume"; "the channel pattern never became fully braided"; relief fell from 4 to 2.1 cm;
"80% of the bed exhibited fill". Water-surface slope rose from 0.012 to a peak of 0.0132
during A2; bed surface fined during aggradation and coarsened during degradation. After the
final degradation the channel was wider than before, with similar wetted area (132 vs 134
cm^2), and the bed stayed elevated.

Interpretation: direct cross-section evidence on point 1, and it CONTRADICTS "deposition
first and strongly along the banks": under moderate oversupply the deposit went into the
thalweg and active bed while bar tops barely changed, reducing relief; under heavy
oversupply the channel filled flat and then split around mid-channel bars. The walls
prevented widening, so this is closest to FluvTree's fixed-width case, and it shows
filling, flattening, splitting and modest steepening, with surface fining as a parallel
response (as in E7, E21).

### E27. Laboratory threads are threshold channels or wider; sediment transport widens a channel until it splits; braided threads are wider than threshold theory predicts (Métivier, Lajeunesse and Devauchelle 2017)

Source: Métivier, F., Lajeunesse, E., and Devauchelle, O. (2017), Laboratory rivers: Lacey's
law, threshold theory, and channel stability, Earth Surf. Dynam. 5, 187-198,
doi:10.5194/esurf-5-187-2017. Full text read (open PDF: abstract; Sec. on laboratory data,
Fig. 3; reinterpretation of Stebbings 1963, Figs. 4-5).

Source says: "In all the experiments we analyze, the typical size of the channel conforms to
this theory, regardless of the river's planform"; "the threads of braided rivers tend to be
wider than predicted, although they also follow a square-root relationship." Stebbings
(1963): bed-load transport intensifies downstream during the transient, "the river responds
to this increase by widening its channel. In some cases, a bar emerges near the center of
the widened channel, and the river turns into a braid"; steady threshold channels have
detrended width <W*> = 1.07 +/- 0.16. "the theory of Glover and Florey corresponds to the
narrowest possible channel, which forms in the absence of sediment transport ... as the
latter increases, the channel's width departs from this lower boundary." Abstract: "sediment
transport widens the channel until it reaches a limit width, beyond which it destabilizes
into a braided river."

Interpretation: CONTRADICTS narrowing under higher load in noncohesive laboratory channels:
a channel carrying more sediment is wider, not narrower, until it braids. SUPPORTS the
oversupply -> braiding end of Andy's picture and the idea (E9) that each thread stays near
threshold. Andy's "narrow and keep depth" would require banks that resist the widening
(cohesion, vegetation, as in E12).

<!-- END FINDINGS -->

## Synthesis by question (interpretation, built on E1-E27)

**1. Where deposition goes across the section.** The laboratory record mostly CONTRADICTS
"deposition first and strongly along the banks". Under moderate oversupply between fixed
walls, the thalweg and active bed fill first, bar tops barely change, and relief drops
(E26, Madej et al. 2009). In noncohesive braided threads, bank erosion outpaces accretion;
eroded bank material fills the bed until the thread is abandoned at about three times its
starting width (E23, Chadwick et al. 2022; E18). On fans and deltas, channels backfill and
the flow goes to sheet flow; storage is in wide, shallow, unconfined flow (E8, E10, E19,
E20). What SUPPORTS Andy's picture: bars do build vertically toward the water surface and
emerge at constant discharge (E24 Leopold and Wolman; E25 Ashmore 1991 CJES; E14), and at
braidplain scale aggradation is spread nearly evenly across the plain, margins included
(E16, Ashworth et al. 2007), so the whole surface rises together. Bank-attached deposition
that narrows a channel was seen only with strong banks (vegetation, E12). No experiment
read here reports a single channel narrowing to hold its depth while its banks rise with
the bed. SILENT: none measured bank-top elevation against bed elevation through an
aggradation transient.

**2. Width.** Oversupply widens the wetted channel and multiplies threads: wetted width
+83% for doubled supply (E22), more bars and threads (E3, E14, E15), widening to a limit
width then braiding (E27). Threads stay near threshold (E9, E27) and are wider than
threshold theory when active. Active width is 10-50% of wetted width (E5, E17). Forcing a
channel wider than its active width lowers flux; given room, the flow picks its own active
width and the flux stops depending on available width (E6).

**3. Lateral motion.** Mobility scales with sediment flux per unit cross-section, q_s =
Q_s/(b h) (E1; reworking time ~ A/Q_s, E19); avulsion time ~ depth / aggradation rate is
supported for cohesive or channel-filling systems (E2, E11, E16, E19) but was not visible in
noncohesive XES02, where migration dominated (E1). Avulsion frequency rises with supply,
steeply on fans (E2) and more gently in unconfined braided rivers (E16).

**4. Slope.** Oversupply steepens, but less than fixed-geometry models predict: +11% for
doubled supply (E22); about twofold for a tenfold supply change because channel number and
form adjust (E16); 0.012 to 0.0132 between fixed walls (E26). Braiding itself lowers
capacity at a given Q and S, so a braided reach must be steeper (E4, E24). On laminar
laboratory fans, slope did not change with a fourfold feed change (E8). Mixed sediment adds
a texture response (fining) that absorbs two- to fourfold oversupply with little geometry
change (E7, E21).

**5. Data.** See the Datasets table. No dataset found that was built to measure bank-top
versus bed aggradation in a single channel.

**Bottom line (interpretation).** Experiments support the second half of Andy's picture
(oversupply -> more threads, broad, shallow, steeper, still passing sediment, with slope
rising far less than in a fixed-geometry model) and the bar-top accretion to the water
surface. They mostly contradict the first half as a general rule for noncohesive beds:
the first response to oversupply is filling of the thalweg (fixed banks) or widening by
bank erosion (free banks), with bar-top building happening mid-channel and leading to
splitting rather than narrowing. Narrowing with depth held appears to need banks stronger
than the bed (vegetation, cohesion), which matches Andy's separate note on bank-strength
ratio for sand versus gravel.

## Datasets

| Study | What is measured | Where | License / access | Size |
|---|---|---|---|---|
| Tofelde, Savi, Wickert, Bufe and Schildgen 2019 (E22) | 7 runs, single braided sand channel (144 um) in 4 m x 2.5 m box; step changes in Qw, Qs,in (incl. doubling) and base level; laser topographic scans, overhead photos, time-lapse movies, outlet Qs, run logs | SEAD, doi:10.26009/s0ZYPUYN | Not stated in DataCite record; SEAD host did not respond on 2026-12-06 (UNVERIFIED access) | Not stated |
| Savi et al. 2020 (ESurf 8, 303) | Main channel plus tributary fan; DEMs and measured fluxes for several forcing scenarios | SEAD, doi:10.26009/s0ZOQ0S6; one run (NC2) repackaged as netCDF on Zenodo, doi:10.5281/zenodo.7080126 | Zenodo subset: "Creative Commons Attribution 1.0 Generic", open | Not stated |
| Chadwick, Steel, Passalacqua and Paola 2022 (E23) | Braided-thread width, lifespan, bank erosion/accretion by PIV, plus code | SEAD, doi:10.26009/s0ebatwp | Not stated; SEAD access UNVERIFIED | Not stated |
| Chadwick et al. 2021 (E23) | PIV channel-migration fields for a delta experiment, with code and instructions | SEAD, doi:10.26009/s0eckyd5 | Not stated; SEAD access UNVERIFIED | Not stated |
| Johannot and Recking 2026 (ESSD preprint doi:10.5194/essd-2026-197) | Froude-scaled alpine braided gravel flume; daily flood hydrographs with sediment feed; 115 photogrammetric DEMs (0.7 mm/pixel, ~1 mm vertical), outlet bedload by force sensor, 81 transported GSDs, LSPIV videos, input Q and Qs | Recherche Data Gouv, doi:10.57745/QM4ZOO | Not stated in DataCite; preprint page CC BY 4.0 | Not stated |
| Eslami and Radice 2025 | 26 supercritical aggradation runs, PVC grains 3.8 mm, slopes 1.37% and 2.20%, Q 3-9 L/s, load ratio (feed / initial capacity) 1.55-3.2; bed and water-surface elevations vs time and position | Zenodo, doi:10.5281/zenodo.14883164 | CC BY 4.0 | Not stated (Excel files) |
| Limaye, Grimaud, Lai, Foreman, Komatsu and Paola 2018 | Topography, images and flow-model output; 6 density-current runs and 2 subaerial braided-river runs; Qw/Qs varied | DRUM, doi:10.13020/D6R088 | CC BY-NC 3.0 US | Not stated |
| Limaye 2020; Zhao, Ganti and Limaye 2024 (E18) | Four 37 m x 2.7 m SAFL braided channel-belt runs, time-resolved topography | No repository found (searched DataCite, DRUM via web search; AGU page 403) | Unknown | Unknown |
| Cúñez and Yang 2025 | Braided-to-meandering transition with synthetic biofilm, constant sediment feed, high/low flow cycles; laser scans, images, videos, segmentation model | DRUM, doi:10.13020/kr83-8898 | CC0 1.0 | Not stated |
| Leduc, Peirce and Ashmore 2019; Peirce et al. 2018 (E17) | UWO 18.3 m x 3 m gravel braided flume; >1000 SfM DEMs (1.5 mm cells, ~1 mm vertical), 6 runs of 29-68 h; bedload baskets | Not deposited: "available from the corresponding author" | On request | Not stated |
| XES02 (Kim et al. 2006; used in E1, E10) | Base-level record (Excel) listed by SERC as held in the NCED Data Repository | https://serc.carleton.edu/details/files/12180.html (search result only, NOT OPENED) | CC BY-NC-SA per search summary, UNVERIFIED | Unknown |
| Tulane Delta Basin runs (TDB-16-1, -16-2, -16-3, -17-1, -18, -19-1, TDWB) | Delta experiments with topography about hourly (per search summary) | SEAD, prefix 10.26009 (e.g. doi:10.26009/s0uyih3e for TDB-17-1) | Not checked | Not checked |
| Ashworth, Best and Jones 2004, 2007; Ashmore 1988, 1991; Wickert et al. 2013; Bryant et al. 1995 | | No data deposit found or stated in the texts read | | |

## Sources checked (including dead ends)

- READ (local): Wickert et al. 2013; Bryant, Falk and Paola 1995; Ashmore 1991.
- READ (local): Ashmore 1988; Ashmore 2009 (abstract); Ashmore, Bertoldi and Gardner 2011; Bertoldi, Zanoni and Tubino 2009 (abstract, methods); Garcia Lugo et al. 2015.
- NOT READ: Davies and Lee 1988, "Physical hydraulic modelling of width reduction and bed level changes in braided rivers" (cited in Ashmore 1991 reference list; not in local library).
- READ (local): Pitlick, Marr and Pizzuto 2013 ([24], [43], run 4-2).
- READ (local): Reitz and Jerolmack 2012; Reitz et al. 2014; Kim and Jerolmack 2008; Martin et al. 2009 (abstract); Tal and Paola 2010; Bufe, Paola and Burbank 2016.
- READ (web): Zhao, Ganti and Limaye 2024, JSR 94, 302-312, doi:10.2110/jsr.2023.118 (NSF PAR PDF, full text). Limaye 2020 abstract (OpenAlex) and SAFL project page cse.umn.edu/node/77706; Limaye 2020 full text NOT READ (AGU 403).
- ABSTRACT ONLY (OpenAlex API; publisher pages 403 or closed): Germanoski and Schumm 1993; Hoey and Sutherland 1991; Ashworth, Best and Jones 2004 and 2007; Ashworth, Best, Peakall and Lorsong 1999 (doi:10.1002/9781444304213.ch24); Peirce, Ashmore and Leduc 2018; Egozi and Ashmore 2009.
- DataCite search found Ashmore's theses, open as PDFs from U. Alberta (non-commercial terms): MSc 1979 "Laboratory modelling of braided streams" doi:10.7939/r32z12v4g; PhD 1985 "Process and form in gravel braided streams" doi:10.7939/r38s4jv51. NOT READ (large).
- DataCite: Papa, D. V. (2020), EPFL thesis 7504 "Morphology and morphodynamics of braided rivers: an experimental investigation", open access, doi:10.5075/epfl-thesis-7504. NOT READ beyond the metadata.
- Dead end: DataCite creator search "Limaye" returned nothing relevant.
- ABSTRACT ONLY (OpenAlex): Sheets, Hickson and Paola 2002; Cazanacli, Paola and Parker 2002; van Dijk, Postma and Kleinhans 2009; Eaton and Church 2009.
- Dead end: OpenAlex has no abstract for Clarke, Quine and Nicholas (2010, Geomorphology, doi:10.1016/j.geomorph.2009.06.033) or Métivier and Meunier (2003, J. Hydrol., doi:10.1016/S0022-1694(02)00312-8); both closed; NOT READ.
- READ (web, full text): Tofelde et al. 2019 (ESurf open PDF). Leduc, Peirce and Ashmore 2019 ESurf landing page (data availability: "available from the corresponding author").
- ABSTRACT ONLY: Chadwick et al. 2022 (WRR) and 2021 (JGR-ES); Savi et al. 2020 (ESurf 8, 303); Ashmore 1982; Hoyal and Sheets 2009; Warburton and Davies 1994; Moreton, Ashworth and Best 2002; Redolfi et al. 2018.
- Dead end: WebFetch of Wiley full texts (403 for every AGU/Wiley article tried); NSF PAR 10372782 "Not Found"; SEAD landing pages (sead-published.ncsa.illinois.edu, sead2.ncsa.illinois.edu) did not respond from here on 2026-12-06 (doi.org redirects to them). Status of SEAD-hosted files therefore UNVERIFIED.
- CSDMS Experimentalist Data Catalog page lists no individual datasets (points to sedexp.net).
- READ (local, scanned, OCR in this session): Ashmore 1991 Can. J. Earth Sci. Leopold and Wolman 1957 (text already extracted in scratchpad).
- NOT READ: Paola et al. 1999 (local PDF is a scan, 8 pages; not OCR'd for time; topic is transport fluctuations on a sandy braided fan).
- READ (web, full text): Madej, Sutherland, Lisle and Pryor 2009 (Oregon State seminar PDF).
- NOT READ: Lisle, Iseya and Ikeda 1993 (WRR, alternate bars and reduced mixed-size supply; cited second-hand by a Colorado State MS thesis as showing narrowing of the active transport zone); Bankert MS thesis (Colorado State, straight gravel-sand flume, two supply increases), https://www.engr.colostate.edu/faculty/pnelson/wp-content/uploads/sites/23/2024/03/Bankert_MS.pdf; AGU 2016 abstract "Response of a fixed sinuous channel to a doubling of sediment supply" (2016AGUFMEP51A0877B).
