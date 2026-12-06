STATUS: COMPLETE (2026-12-06)

# Channel filling at the threshold of motion: physics and mathematics literature

Agent 2 of 2. Question: is the positive feedback (deposition, lower banks, flow lost
overbank, lower channel capacity, more deposition) described in field and theory
literature; criteria for onset; how threshold gravel channels respond to excess supply or
falling discharge; whether the Saint-Venant/backwater-Exner system with a threshold
transport law is known to become degenerate or stiff where transport switches off, and
the recommended treatments.

Convention: "Source says" = read in the opened PDF or page, with location. "Interpretation"
= mine. "NOT READ" = could not open.

## Findings

### F1. Avulsion setup by in-channel aggradation: superelevation criterion (Mohrig et al. 2000)

Source: Mohrig, D., Heller, P. L., Paola, C., and Lyons, W. J. (2000), Interpreting
avulsion process from ancient alluvial sequences: Guadalope-Matarranya system (northern
Spain) and Wasatch Formation (western Colorado), GSA Bulletin 112(12), 1787-1803.
Local: ~/Dropbox/references/Mohrig et al. - 2000 - Interpreting avulsion process ... .pdf
(read: abstract; section "Avulsion Setup by Levee Slope versus Superelevation"; Table 1;
"Superelevation in the Modern").

Source says:
- Abstract: "Aggradation height (superelevation) of channel margin levees are, on average,
  0.6 and 1.1 times paleoflow depth" in the two systems; "flow depth is the appropriate
  parameter against which to scale the critical superelevation necessary for channel
  avulsion"; "the increase in potential energy due to channel perching drives the lateral
  instability that is needed for avulsion to be successful."
- Two measures of avulsion setup: levee (cross-valley) slope / down-valley slope (Mackey
  and Bridge 1995) versus superelevation / flow depth (Heller and Paola 1996). In five
  modern rivers (Table 1) superelevation/depth is "very similar despite widely different
  discharges," while the slope ratio spans two orders of magnitude.
- Assiniboine River (Rannie 1990): "on average, 65% of the bankfull channel is above the
  elevation of the nearby flood plain" at avulsion sites.

Interpretation (mine): this is the closest established ONSET CRITERION in the literature
for a channel that aggrades relative to its surroundings: avulsion when superelevation
reaches O(0.5-1) flow depth. It is not the same geometry as FluvTree's failure. In the
avulsion setup the levees and channel aggrade TOGETHER so the channel perches above the
distal floodplain; in FluvTree the thalweg rises toward a floodplain that does not keep
pace, so bank height h_bank -> 0. The common element is that in-channel aggradation
measured in units of one channel depth sets the timescale and the threshold.

### F2. Avulsion timescale = time to aggrade one channel depth (Jerolmack and Mohrig 2007)

Source: Jerolmack, D. J., and Mohrig, D. (2007), Conditions for branching in
depositional rivers, Geology 35(5), 463-466, doi:10.1130/G23308A.1. Local PDF read
(abstract, "Process scaling analysis", Eqs. 1-2, Fig. 2).

Source says: "avulsion frequency scales with the time required for sedimentation on
channel beds to produce a deposit equal to one channel depth." T_A = h/v_A, f_A = v_A N/h
(Eq. 1), with v_A "a near-channel or in-channel rate of sediment accumulation"; mobility
number M = T_A/T_C = h v_C / (B v_A) (Eq. 2): M << 1, channels aggrade faster than they
migrate, and avulse / branch; M >> 1, single channel. Compiled 30 field and lab systems.

Interpretation (mine): gives the natural clock for the FluvTree fill, T_A = h_bank /
(in-channel aggradation rate). If the model fills a channel in a time short against T_A
expected from the supply excess, the speed is numerical; if comparable, it is physical.
Note that in nature the outcome at T_A is avulsion or branching (flow relocates), an
outcome a 1-D single-thread model cannot represent.

### F3. Crevasse channels that heal or enlarge (Slingerland and Smith 1998)

Source: Slingerland, R., and Smith, N. D. (1998), Necessary conditions for a
meandering-river avulsion, Geology 26(5), 435-438,
doi:10.1130/0091-7613(1998)026<0435:NCFAMR>2.3.CO;2. Local PDF read (abstract, conceptual
model, Fig. 3).

Source says: 1-D unsteady gradually varied flow plus suspended transport through a main
and a crevasse channel; the crevasse either erodes, heals ("sedimented shut"), or reaches
a steady state; "stable crevasse channels exist only for particular combinations of the
initial height of the crevasse bed relative to the water depth in the main channel and
the ratio of initial crevasse bed slope to main-channel slope." Crevasse capacity can
fall because "the flood basin fills with water or the crevasse channel elongates."

Interpretation (mine): a two-branch flow-partitioning model with a sediment feedback,
giving a stability diagram (heal / avulse) in (l/H, slope ratio). Structurally analogous
to FluvTree's channel/floodplain partition, but the feedback analyzed is on the crevasse
side, not on the main channel losing flow and filling.

### F4. Avulsion frequency rises with sedimentation rate (Bryant, Falk and Paola 1995)

Source: Bryant, M., Falk, P., and Paola, C. (1995), Experimental study of avulsion
frequency and rate of deposition, Geology 23(4), 365-368. Local PDF read (abstract,
Fig. 1, results).

Source says: "avulsion is driven by local superelevation of some part of the channel or
channel complex above its surroundings. This superelevation is produced by
sedimentation"; "Avulsion frequency increased strongly with increasing sedimentation
rate"; "the added volume of sediment needed to trigger an avulsion decreased with
increasing sedimentation rate."

### F5. Sediment plugs, Middle Rio Grande: the feedback is named and documented (Julien, Park, Baird and Holste 2024)

Source: Julien, P. Y., Park, K., Baird, D. C., and Holste, N. (2024), Mechanics of
sediment plug formation in the Middle Rio Grande, NM, Civil Engineering Research Journal
14(4), 555893, doi:10.19080/CERJ.2024.14.555893.
URL: https://juniperpublishers.com/cerj/CERJ.MS.ID.555893.php (read via WebFetch; the
equations are images and were NOT READ; quotes below are from the HTML text).
Related: Park, K. (dissertation, Colorado State Univ.), "Mechanics of sediment plug
formation in the Middle Rio Grande, NM", https://mountainscholar.org/handle/10217/80965
(only the catalog record and a search snippet seen; full text NOT READ).

Source says:
- Abstract: the primary factors are "(1) overbank flow on perched channel floodplains;
  and (2) high near-bed sediment concentration."
- Conclusion: "The increases in width-depth ratio, overbank flow, Rouse number and
  backwater effects result in the decrease of sediment transport capacity, leading to the
  main channel aggradation." Overbank section: "the clear water in the overbank flow
  causes significant aggradation"; the enrichment of concentration left in the main
  channel "accelerates the sediment plug formation process."
- Overbank onset: overbank flow Q_o "occurs when the flow depth h exceeds the bankfull
  height H," computed with a broad-crested weir (C_b ~ 1.4 SI).
- Rates: "All sediment plugs developed within a matter of weeks." Bosque 2008 filling to
  bank height (2.85 ft) "was estimated to be less than 3 weeks." Illustrative bed
  aggradation ~0.08 m/day. In 2017, main channel carried ~1/3 to 1/2 of flow in May and
  ~1/12 in June (the rest overbank).
- Setting: channel narrowed 40% (1962-2002) and 70% more (2002-2008); "perching ratio was
  13 % in 1992 but increased to 87 % in 2002"; Rouse numbers 0.6-1.7 (sand, suspended).
- Width: transport capacity "is maximum at a width-depth ratio xi_m = 18" and falls for
  wider channels; "Narrow channels aggrade faster and are more likely to plug than wide
  channels." Backwater from bridges and bends adds to deposition.
- Criterion: Boroughs et al. (2011) PLGNUM, five parameters including "(1) loss of flow
  to overbank areas; (2) overbank flows that continue for several days or weeks," upstream
  supply exceeding capacity, a load-discharge exponent, and non-uniform vertical
  concentration; "the PLGNUM criterion failed to predict the 2008 Bosque plug."

Interpretation (mine): this is the FluvTree feedback, named "sediment plug," in a real
river: flow lost overbank carries little sediment, the main channel keeps the load but
loses capacity, it aggrades, bank height falls, more flow goes overbank, and the channel
fills to its banks in WEEKS. The Rio Grande is a sand-bed, suspended-load river; for
gravel bedload the overbank flow carries essentially no bed material, so the
disproportion between flow lost and load lost should be, if anything, sharper.
No validated quantitative onset criterion exists: the one published (PLGNUM) failed on
an independent event.

### F6. Boroughs (2005): plugs where flow is forced overbank for weeks

Source: Boroughs, C. B. (2005), Criteria for the formation of sediment plugs in alluvial
rivers, Ph.D. dissertation, Colorado State University.
https://mountainscholar.org/items/2df6cddd-6edf-4883-bee1-2f66fd1dab25/full (abstract
only; full dissertation NOT READ).

Source says (abstract, as returned): plugs "always occurred in alluvial rivers at the
location of a constriction that abruptly forces a significant portion of flow overbank";
"If flows continue to overbank for weeks, the deposition will eventually completely clog
the main channel of the river." Criteria built from a calibrated movable-bed model,
tested against one plug reach and one non-plug reach.
As tabulated by Posner (2011, Table 1, p. ~34; see F7), Boroughs' variables are: flow
lost to overbank as a fraction of reach inflow; number of days flow is lost overbank;
ratio of sediment load to initial main-channel cross-section area; and the exponent of
the total-load power function. Boroughs (2007) as quoted by Posner: "a continued, abrupt,
significant and permanent loss of flow from the main channel of an alluvial river with
high sediment concentrations, accelerated deposition ensues due to the disproportionate
loss of flow to the loss of total sediment load."

### F7. Posner (2011): Delft3D model of the 2008 San Marcial plug; feedback stated as cyclic

Source: Posner, A. J. (2011), River hydro- and morphodynamics: restoration, modeling, and
uncertainty, Ph.D. dissertation, Dept. of Hydrology and Water Resources, University of
Arizona (advisor J. Duan). Appendix A: "3D morphodynamic investigation of sediment plug
formation and development in the Rio Grande."
URL: https://people.wou.edu/~taylors/g407/restoration/Posner_2011_dissertation_restoration_hydraulics_uncertainty.pdf
(PDF downloaded and text extracted; read the conclusions, p. 22-23, and Appendix A
abstract, introduction and "Sediment Plug Formation" / "Stream Stability and Avulsion",
pp. 32-38 by the PDF's printed page numbers).

Source says:
- Conclusions: "Overbank flow, associated with spring snow melt, results in localized
  scour in floodplain areas that become conduits for increasing proportions of discharge,
  reducing the flow rate and sediment transport capacity of the main channel. This
  interrelationship is cyclic, and eventually the main channel becomes completely
  plugged." And: "Channel avulsion is the cause of plugging of the main channel and not
  vice versa."
- Definition: "A sediment plug is the aggradation of sediment in a river reach that
  completely blocks the original channel resulting in plug growth upstream by accretion
  and flooding in surrounding areas. Sediment plugs historically form over relatively
  short periods, in many cases a matter of weeks."
- "Sediment plug formation is due to localized disequilibrium between sediment supply and
  transport capacity." Two competing views: Boroughs (loss of flow from the main channel)
  versus Tetra Tech (2010) "crossing an aggradational critical threshold."
- Results "are asymptotic in their response. These results suggest the existence of
  thresholds for plug formation"; and "the presence of cohesive sediment in the water
  column is required for plug formation" in their model.
- Tetra Tech (2010) site factors (Table 1): channel width ~39.6 m, main-channel capacity
  ~56.6 m^3/s, perching 1.5-3 m above floodplain, bends, variable width, clay layer.
  "the conundrum ... is that sediment plugs do not occur under similar reach conditions
  as those identified."
- Ties plugs to avulsion thresholds (Mohrig et al. 2000; Jerolmack and Paola 2007) and
  tests a "height stability threshold" h_fp/h_mc (Fig. 8, Fig. 17).

Interpretation (mine): Posner adds that once floodplain conduits scour, flow capture is
self-reinforcing on the floodplain side too, i.e., in nature the endpoint is avulsion,
and the plug is the abandoned-channel fill. FluvTree has no floodplain-channel erosion
pathway, so it can only express the channel half of the feedback.

### F8. Origin of the 1.2 tau*_c bankfull stress: Parker (1978b), and the stable-channel paradox

Source: Parker, G. (1978), Self-formed straight rivers with equilibrium banks and mobile
bed. Part 2. The gravel river, J. Fluid Mech. 89(1), 127-146. Local PDF read (abstract;
Section 4 "The stable-channel paradox", p. 131-132; Section 7, p. 138; p. 141-142).

Source says:
- Section 4: if stress exceeds critical anywhere on the bed it does so on the banks;
  "As long as a load is imposed bank erosion must continue and the channel must widen
  indefinitely. Conversely, if the channel is to be stable then the load must vanish."
  Termed "the 'stable-channel paradox'". Resolved by a singular-perturbation (boundary
  layer) stress redistribution: mobile bed, banks at threshold.
- p. 138: "The value of epsilon applicable to self-formed gravel rivers is seen to be
  0.20", i.e., centerline bed stress = (1 + epsilon) times critical = 1.2 tau*_c.
- p. 141: regime relations "apply only to straight reaches with bed and banks composed of
  similar non-cohesive coarse gravel at bankfull or dominant discharge"; suspended fines
  change the bank-maintenance mechanism to "a balance between deposition of material
  from suspension and erosion."

Interpretation (mine): Parker's 1.2 is an EQUILIBRIUM of a channel whose width is free:
excess stress is removed by widening. The theory says nothing about a channel held at a
fixed width when stress falls; narrowing requires a deposition mechanism that his
gravel theory does not contain (he names suspended-fine deposition as the sand-silt
analog).

### F9. Experiments: a widened threshold gravel channel returned to formative discharge AGGRADES (Pitlick, Marr and Pizzuto 2013)

Source: Pitlick, J., Marr, J., and Pizzuto, J. (2013), Width adjustment in experimental
gravel-bed channels in response to overbank flows, J. Geophys. Res. Earth Surf. 118,
553-570, doi:10.1002/jgrf.20059. Local PDF read (abstract; paragraph near p. 556 on the
post-flood run; paragraphs [39], [43]-[46]).

Source says:
- Abstract: floods "increased the Shields stress along the channel perimeter, causing bank
  erosion and rapid channel widening"; at equilibrium "the Shields stress approached a
  constant value of 0.056, about 1.2 times the critical Shields stress"; "the creation of
  a stable channel entirely eliminated overbank flows." Similar processes in nature "only
  where bank sediments are non-cohesive and where channel-narrowing processes cannot
  counteract bank erosion during overbank flows."
- Methods / run description (the closest experimental analog to the FluvTree failure):
  "because the channel had widened in response to the flood, the discharge that
  originally filled the channel to capacity was no longer able to transport the supply
  (due to the reduced depth and shear stress), consequently, the channel began
  aggrading, and would have continued to do so, had we not terminated the experiment."
- [39]: narrowing in nature comes from point-bar growth, inset benches, and vegetation:
  "these processes provide an efficient mechanism for narrowing channels in the
  aftermath of floods."
- [43]: "active braided rivers where bank erosion is more pervasive, and where higher
  width-depth ratios favor deposition of mid-channel bars which then force lateral
  instability."
- [46]: widening time-to-equilibrium 8-10 h in the flume, scaling to ~24-32 h in the
  field.

Interpretation (mine): this is direct laboratory confirmation that the FluvTree
condition (channel too wide for the discharge, supply held) produces sustained
aggradation, and that the response is asymmetric: widening is fast (hours to days),
narrowing needs separate processes (bars, benches, vegetation, fines) that are slower
and not represented in a held-width model. The authors stopped the run, so the
experiment does not tell us whether the channel would have filled to zero bank height
or braided.

### F10. Natural gravel channels sit near 1.1-1.2 of threshold; widening is the restoring mechanism (Phillips and Jerolmack 2016)

Source: Phillips, C. B., and Jerolmack, D. J. (2016), Self-organization of river channels
as a critical filter on climate signals, Science 352(6286), 694-697,
doi:10.1126/science.aad3348. Local PDF read (abstract; Fig. 1 caption; closing
discussion).

Source says: 186 coarse-grained U.S. rivers: "channels adjust their shape so that floods
slightly exceed the critical shear velocity"; near-threshold channel with
"U*/U*c ~ 1.1". Fig. 1A: flow above bankfull "induces transport on the banks, resulting
in erosion and widening of the channel, which returns the system to near-threshold
conditions." Discussion: "Flows greatly exceeding critical conditions cannot occur for
long without leading to bank erosion, channel widening, and the restoration of flow
conditions to near-critical"; "How, and for how long, this adjustment plays out is not
well understood."

Interpretation (mine): the documented self-organization is one-sided (stress above
threshold is removed by widening). Nothing in this paper addresses a fall in stress below
threshold at fixed width.

### F11. Threshold is not universal: high supply raises bankfull stress and fines the bed (Pfeiffer, Finnegan and Willenbring 2017)

Source: Pfeiffer, A. M., Finnegan, N. J., and Willenbring, J. K. (2017), Sediment supply
controls equilibrium channel geometry in gravel rivers, PNAS 114(13), 3346-3351,
doi:10.1073/pnas.1612907114. Local PDF read (abstract; introduction).

Source says: tau*_bf/tau*_c "is significantly higher in West Coast river reaches (2.35,
n = 96) than in river reaches elsewhere on the continent (1.03, n = 245)," correlated
with 10Be erosion rate; "a decrease in bed surface armoring with increasing
tau*_bf/tau*_c, suggesting channels accommodate changes in sediment supply through
adjustments in bed surface grain size." Introduction: "Rivers with very high sediment
supply are often braided, and aggradation occurs when the sediment supply to a channel
is in excess of the channel's capacity to transport that sediment." Threshold channels
"may therefore simply reflect settings with low sediment supplies."

Interpretation (mine): a real gravel river handed supply above capacity has a fast
degree of freedom FluvTree lacks with a single grain size: bed-surface fining (lower
armoring) raises transport capacity at the same stress. With a uniform grain size held,
the only responses left are slope (slow, via aggradation) and depth, and depth here is
what the feedback removes.

### F12. Threshold theory fits thread depth and slope, threads wider than predicted (Métivier et al. 2016)

Source: Métivier, F., Devauchelle, O., Chauvet, H., Lajeunesse, E., Meunier, P.,
Ashmore, P., et al. (2016), Geometry of meandering and braided gravel-bed threads from
the Bayanbulak Grassland, Tianshan, P. R. China, Earth Surf. Dynam. 4, 273-283,
doi:10.5194/esurf-4-273-2016. Local PDF read (abstract).

Source says: braided and meandering threads "share statistically indistinguishable regime
relations. Their depths and slopes compare well with the threshold theory, but they are
wider than predicted"; "a braided river is a collection of intertwined threads, which
individually resemble those of meandering rivers"; they "hypothesize that bedload
transport causes the threads to be wider than predicted by the threshold theory."

Interpretation (mine): braiding is how a near-threshold gravel system carries more load
than one threshold thread can: it multiplies threads. A 1-D single-channel model cannot
do this, so where nature would braid, a held-width single channel can only aggrade.

### F13. Review: "1 + epsilon" threshold channels, stress capped about 22% above critical, excess load causes braiding (Phillips et al. 2022)

Source: Phillips, C. B., Masteller, C. C., Slater, L. J., Dunne, K. B. J., Francalanci,
S., Lanzoni, S., Merritts, D. J., Lajeunesse, E., and Jerolmack, D. J. (2022), Threshold
constraints on the size, shape and stability of alluvial rivers, Nature Reviews Earth &
Environment 3, 406-419, doi:10.1038/s43017-022-00282-z. Read: accepted manuscript
(titled "How the threshold for sediment entrainment constrains the size and shape of
alluvial rivers"),
https://www.research.unipd.it/retrieve/63d838c2-3c77-4829-8673-83831619ca7c/NREE_ThresholdRivers_MainText_Accepted.pdf
(manuscript lines 106-150, 289-320, 394-404; Fig. 2 caption).

Source says:
- Parker's model "predicts a width-averaged formative shear stress <tau> ~ 1.2 tau_c;
  that is, epsilon ~ 0.2. It is important to note that the value for epsilon depends on
  specific model choices."
- IPGP model: "raising the imposed sediment discharge drives increases in channel aspect
  ratio (W/H) and slope ... However, the stress on the river bed cannot exceed a value 22%
  higher than the critical value for sediment motion. This bounds the intensity of the
  sediment flux, and thus forces the river to widen as its sediment load increases.
  Experiments show that, above this value, a single channel destabilizes into multiple
  near-threshold threads akin to a braided river." "the threshold state is like the
  critical angle of a sandpile."
- Averaging: "a reasonable averaging time must include several bankfull flow events";
  for temperate rivers "on the order of a decade."
- Fig. 2d caption: "the transition from threshold, to increasing sediment flux to the
  point of channel instability."
- tau_c "is a moving target": sub-threshold creep and low-intensity transport "strain
  harden the bed and increase tau_c", high-intensity transport decreases it.

Interpretation (mine): the recognized instability of near-threshold gravel channels
under excess load is a PLANFORM instability (single thread to multiple threads, i.e.,
braiding), reached through widening and steepening, not a vertical fill to zero bank
height. Strain hardening implies that a reach falling below threshold also becomes harder
to re-mobilize (a hysteresis that would, if anything, reinforce deposition), but this is
my extrapolation, not a claim of the paper.

### F14. Laboratory rivers: sediment discharge sets shape; widening is the only way to carry more load (Popović, Devauchelle, Abramian and Lajeunesse 2021)

Source: Popović, P., Devauchelle, O., Abramian, A., and Lajeunesse, E. (2021), Sediment
load determines the shape of rivers, PNAS 118(49) (arXiv:2203.03758). Read via
https://ar5iv.labs.arxiv.org/html/2203.03758 (WebFetch summary with short quotes:
abstract; Sections I, IV, VI, VII, VIII). The companion experimental paper, Abramian, A.,
Devauchelle, O., and Lajeunesse, E. (2020), Laboratory rivers adjust their shape to
sediment transport, Phys. Rev. E 102, 053101, doi:10.1103/PhysRevE.102.053101: NOT READ
(only search-result abstract: "laboratory rivers widen to accommodate an increase of
sediment supply").

Source says: as sediment discharge rises, flux intensity saturates and "the river can
only transport more sediment by widening"; the limiting flux "corresponds to a
fluid-induced stress on the river bottom that is about 22%" above critical; "Beyond a
certain value of sediment discharge (about Qs ~ 90 grains/s), the channel destabilizes
into intertwined threads that form a braided river." "the water discharge sets the size
of the river, while the sediment discharge sets its shape." The model treats only
steady shapes and does not address aggradation, hysteresis, or the response to a
decrease in supply or discharge (per the fetched summary).

Interpretation (mine): in a held-width model the widening response is removed; the
remaining responses (slope through aggradation, depth) are the ones FluvTree shows. The
lab literature on the reverse direction (discharge falls at fixed supply) was not found.

### F15. Evolving threshold as a NEGATIVE feedback on aggradation (Johnson 2016)

Source: Johnson, J. P. L. (2016), Gravel threshold of motion: a state function of
sediment transport disequilibrium?, Earth Surf. Dynam. 4, 685-703,
doi:10.5194/esurf-4-685-2016. Local PDF read (abstract; Eq. 1; Section 4.1).

Source says: "Net deposition tends to fill in topographic lows, progressively leading to
less stable distributions of surface grains, decreasing tau*_c(qs) and increasing
transport rates"; "The evolution of tau*_c(qs) is a negative feedback on morphologic
change." Uses Wong and Parker (2006) MPM, q*_s = 3.97 (tau* - tau*_c)^1.5 (Eq. 1).

Interpretation (mine): opposite in sign to the strain-hardening reported in F13. Johnson's
calibrated model says a depositing bed gets EASIER to move, damping the very fill FluvTree
shows; a fixed tau*_c removes that damping. Which sign dominates in nature during a
discharge drop is not settled by these two sources.

### F16. Unisize Saint-Venant-Exner: bed celerity proportional to dq_s/dq; hyperbolicity lost only for mixtures (Siviglia, Stecca and Blom 2017)

Source: Siviglia, A., Stecca, G., and Blom, A. (2017), Modelling of mixed-sediment
morphodynamics in gravel-bed rivers using the active-layer approach: insights from
mathematical and numerical analysis, Chapter 26 in Tsutsumi, D., and Laronne, J. B.
(eds.), Gravel-Bed Rivers: Processes and Disasters, Wiley, pp. 703-728 (the library file
is labeled 2015). Local PDF read (Section 26.3.2.1, Eq. 26.14; Section 26.3.3).

Source says:
- Unisize case (after de Vries 1965, Lyn 1987, Lyn and Altinakar 2002): lambda*_1,2 = 1 +/-
  1/Fr, lambda*_3 = psi/(1 - Fr^2) (Eq. 26.14), where psi is the dimensionless derivative
  of sediment flux with respect to water flux; lambda*_3 is the "bed" celerity. Valid
  "if the Froude number Fr is sufficiently far from unity (say, Fr < 0.8 or Fr > 1.2)";
  near critical the waves couple.
- Loss of hyperbolicity (ellipticity) is a mixed-sediment (Hirano active layer) issue:
  "always hyperbolic under aggradational conditions"; "unconditional hyperbolicity under
  partial transport (i.e. with one immobile fraction)"; ellipticity possible under
  degradation into finer substrate. "ellipticity may indicate that some important
  regularising physics is neglected."

Interpretation (mine, not stated in the source): for a unisize threshold law such as
q*_s = 3.97 (tau* - tau*_c)^1.5, psi is proportional to (tau* - tau*_c)^0.5 and goes to
ZERO at threshold, so the bed celerity vanishes and the system becomes degenerate
(a zero eigenvalue), not ill-posed. In the diffusive (gravel long-profile) limit the same
fact appears as a diffusivity that goes to zero at threshold. This is the mathematical
form of "transport switches off": deposition fed from upstream cannot be advected or
diffused beyond the front, so it piles up at the front. I found NO source that states
this degeneracy for the threshold explicitly; see the negative results below.

### F17. Near-critical and transcritical Saint-Venant-Exner (Lyn and Altinakar 2002)

Source: Lyn, D. A., and Altinakar, M. S. (2002), St. Venant-Exner equations for
near-critical and transcritical flows, J. Hydraul. Eng. 128(6), 579-587,
doi:10.1061/(ASCE)0733-9429(2002)128:6(579). Full text NOT READ (paywalled); abstract
content seen only via a search-engine summary, so treat as secondary.

Reported (abstract, secondary): the quasi-steady model becomes singular as Fr -> 1; in the
full unsteady system "Two bed waves, one traveling upstream and the other traveling
downstream, are found to develop from an initially single localized bed perturbation";
transcritical cases behave as "a hybrid" of sub- and supercritical cases; checked with
the Preissmann scheme.

Interpretation (mine): relevant to the FluvTree failure below a hydraulic jump: a
quasi-steady (backwater) treatment of flow is singular at Fr = 1 (bed celerity
psi/(1 - Fr^2) diverges), so a mobile bed near a jump is a second, separate source of
stiffness from the threshold degeneracy.

### F18. Splitting the flow and bed updates can be unstable; MPM-type laws hyperbolic only under a velocity constraint (Cordier, Le and Morales de Luna 2011)

Source: Cordier, S., Le, M. H., and Morales de Luna, T. (2011), Bedload transport in
shallow water models: why splitting (may) fail, how hyperbolicity (can) help, Adv.
Water Resour. 34(8), 980-989, doi:10.1016/j.advwatres.2011.05.002. Read: HAL preprint
hal-00536267 (abstract; Proposition 2.1; Section 3; Section 4).

Source says: "for some model of the bedload transport rate including the well-known
Meyer-Peter and Müller model, the system is hyperbolic and, thus, linearly stable, only
under some constraint on the velocity"; for their k = 7/6 case a sufficient condition is
|u| < 6 sqrt(gh) (Eq. 22), satisfied by subcritical flows. Splitting (flow first, then
bed) "can create spurious/unphysical oscillations"; the coupled system's largest
eigenvalue exceeds |u| + sqrt(gh), so the hydrodynamic CFL is not sufficient; "in the
supercritical region ... we find a negative eigenvalue of the system", which an upwind
split scheme does not see. Remedy: a stronger CFL or a solver for the full coupled system.

Interpretation (mine): FluvTree's fully coupled implicit step avoids the splitting error,
but the supercritical result is a reminder that bed information travels upstream below
a jump; a solver that assumes downstream-only bed propagation there will misbehave.

### F19. With self-adjusting (threshold) width the threshold drops out of the long-profile equation (Wickert and Schildgen 2019)

Source: Wickert, A. D., and Schildgen, T. F. (2019), Long-profile evolution of
transport-limited gravel-bed rivers, Earth Surf. Dynam. 7, 17-43,
doi:10.5194/esurf-7-17-2019. Local PDF read (Section 2, around Eqs. 19-20).

Source says: "the assumption of an equilibrium-width river (Parker, 1978) results in the
removal of the threshold associated with tau*_c from the sediment-transport equation";
the resulting Eq. (20) "has the general form of a nonlinear diffusion equation, with the
nonlinearity being a combination of |dz/dx|^(1/6)" and the Q(x), B(x) terms; it
maintains tau*_b = 1.2 tau*_c (epsilon = 0.2).

Interpretation (mine): this is the cleanest statement of why the problem appears only
once width is HELD. In the equilibrium-width formulation, width absorbs the stress
excess and the diffusivity never approaches zero. With a held width, q_s depends on
(tau* - tau*_c)^1.5 and the effective diffusivity dq_s/dS scales as (tau* - tau*_c)^0.5,
which goes to zero at threshold (my derivation; see F16 and F20).

### F20. Parker's e-book: diffusivity order one "except right near the threshold"; standard 1-D treatments spread deposition over the floodplain or cap the load at bankfull

Source: Parker, G. (2004), 1D Sediment Transport Morphodynamics with Applications to
Rivers and Turbidity Currents, e-book, http://hydrolab.illinois.edu/people/parkerg/morphodynamics_e-book.htm.
Read: lecture files (PowerPoint, converted to text) for Ch. 14 "1D Aggradation and
Degradation of Rivers: Normal Flow Assumption" (RTe-bookCh14AgDegNormal.ppt), Ch. 15
"Extension of 1D Model to Include Bank Erosion and Floodplain Deposition"
(RTe-bookCh15AgDegBankFloodplain.ppt), Ch. 20 "Aggradation and Degradation of Rivers:
Backwater Formulation" (RTe-bookCh20AgDegBackwater.ppt). Ch. 16 (bedrock-alluvial
transitions) downloaded, not yet read in detail. Ch. 27 (gravel-sand transitions) NOT READ.

Source says:
- Ch. 14, slide 13: "Including the floodplain, however, is more difficult ... because
  when the floodplain is inundated and the floodplain depth is substantial, the thread of
  high velocity may no longer completely follow the river channel. The simplest
  reasonable assumption is that the bed material load at above-bankfull flows is equal to
  that at bankfull flow."
- Ch. 14, slide 16: the normal-flow formulation is a "NONLINEAR DIFFUSION PROBLEM" with a
  kinematic diffusivity that depends on S.
- Ch. 20, slide 7: linearization of the backwater formulation, "where N_h is an order-one
  constant (except right near the threshold of motion)." Slides 9-10: the linearized
  problem adds an advective term; waveforms travel with c = N_h/(1 - Fr^2), "downstream
  (c > 0) for subcritical flow (Fr < 1) and upstream (c < 0) for supercritical flow".
- Ch. 15, slides 11-12: Missouri River above Lake Sakakawea: "Aggradation gradually fills
  the entire width of the floodplain through gradual channel migration and sudden channel
  avulsion." Exner with channel shift: load "transported within a channel of constant
  width B, but is deposited across the width of the floodplain B_f", giving
  (1 - lambda_p) d(eta)/dt = -(Omega B / B_f) d(q_t)/dx (sinuosity Omega; "applies for
  d(eta)/dt > 0"); "Floodplain deposition suppresses but does not stop channel
  aggradation." Cites Parker et al. (1998) and Cui and Parker (1998) "The arrested gravel
  front."

Interpretation (mine): Parker explicitly flags the threshold as the place where his
order-one linearization fails, without developing it. More important for FluvTree, the
two standard reach-averaged closures in the 1-D literature each REMOVE the feedback by
assumption: (1) the load above bankfull is held at the bankfull value, so overbank flow
does not lower channel capacity; (2) deposition is spread across the floodplain width
B_f by channel migration and avulsion, so the channel and floodplain rise together and
bank height is preserved. FluvTree's divided-channel exchange model is more physical
than either, and so it exposes the feedback both closures hide.

### F21. Moving-boundary (front-tracking) treatments of a transition in 1-D Exner models (Parker e-book Ch. 16; Swenson et al. 2000)

Sources:
- Parker, G. (2004), e-book Ch. 16 "Morphodynamics of Bedrock-Alluvial Transitions",
  lecture file RTe-bookCh16BedrockAlluvTrans.ppt (converted to text; slides 13-19 read).
- Swenson, J. B., Voller, V. R., Paola, C., Parker, G., and Marr, J. G. (2000),
  Fluvio-deltaic sedimentation: a generalized Stefan problem, Eur. J. Appl. Math. 11,
  433-452. Full text NOT READ; citation and abstract content via search results only.

Source says (Parker Ch. 16): "MOVING-BOUNDARY FORMULATION FOR RIVER MORPHODYNAMICS WITH A
BEDROCK-ALLUVIAL TRANSITION": the transition s_ba(t) is tracked with the coordinate
transformation x_hat = (x - s_ba(t))/(s_d - s_ba(t)); "There is one more variable to
solve than before, i.e. the speed s_ba of the moving boundary, but there is one more
equation as well"; a discretized "shock condition" gives s_ba_dot; "If the bed aggrades,
the transition moves upstream; and if the bed degrades the transition moves downstream."
Swenson et al. (secondary): "mass transfer in a fluvio-deltaic basin is analogous to heat
transfer in a generalized Stefan problem, where the basin's shoreline represents the
phase front."

Interpretation (mine): these are the established precedents for treating a front between
two regimes in a 1-D Exner model as a moving boundary with its own jump condition rather
than resolving it on a fixed grid. A mobile/immobile (above/below threshold) front is
not treated this way in any source I found, but the machinery transfers directly.

### F22. Non-capacity (adaptation-length) bed load: adaptation is fast for bed load (Cao, Li, Pender and Hu 2012; Li et al. 2014)

Sources (abstract pages only; full texts NOT READ):
- Cao, Z., Li, Z., Pender, G., and Hu, P. (2012), Non-capacity or capacity model for
  fluvial sediment transport, Proc. ICE Water Management 165(4), 193-211,
  doi:10.1680/wama.10.00035.
  https://researchportal.hw.ac.uk/en/publications/non-capacity-or-capacity-model-for-fluvial-sediment-transport/
- Li, Z., Cao, Z., Pender, G., and Hu, P. (2014), Numerical analysis of
  adaptation-to-capacity length for fluvial sediment transport, J. Mountain Sci. 11(6),
  1491-1498, doi:10.1007/s11629-014-3031-3.

Source says (as summarized from the abstract pages): bed load adapts to local flow fast
enough for a capacity model to apply, but a non-capacity model "is needed" to resolve the
flow when bed evolution alters it considerably; a capacity model "may become ill-posed
because it requires extra boundary conditions" (paraphrase of the abstract summary).
Li et al.: "the adaptation-to-capacity length of bed load sediment is limited to tens of
times of the flow depth."

Interpretation (mine): a relaxation of q_s toward capacity over L_a ~ O(10 h) is a
physically defensible regularizer: it replaces the instantaneous switch-off at threshold
with deposition spread over L_a, and it gives the system a finite rate (q_s/L_a) instead
of a zero-celerity degeneracy. It does not remove the physical feedback; it removes the
singular concentration of deposition at one node.

### F23. Gravel sediment pulses mostly disperse in place (Cui, Parker, Lisle et al. 2003)

Source: Cui, Y., Parker, G., Lisle, T. E., Gott, J., Hansler, M. E., Pizzuto, J. E.,
Allmendinger, N. E., and Reed, J. M. (2003), Sediment pulses in mountain rivers: 1.
Experiments, Water Resour. Res. 39(9), 1239, doi:10.1029/2002WR001803. Full text NOT
READ; content via EarthRef and EPA NCER abstract pages (secondary).

Reported (secondary): pulses in steep gravel streams are digested mainly by dispersion
with little translation; Part 2 model reproduces this, and predicts substantial
translation as well for low-Froude sand-bed rivers.

Interpretation (mine): in gravel, an excess supply builds a wedge that diffuses from its
source rather than a translating wave, consistent with a diffusive Exner limit; near
threshold the diffusivity shrinks and the wedge steepens toward a front.

### F24. Exner with a threshold flux law as a DEGENERATE parabolic equation (Faye, Frénod and Seck, mathematics)

Source: Faye, I., Frénod, E., and Seck, D., Singularly perturbed degenerated parabolic
equations and application to seabed morphodynamics in tided environment, Discrete
Contin. Dyn. Syst. A 29(3), 1001-1030 (arXiv:0911.4041, 2009). PDF downloaded and read in
part (Section 1 assumptions (1.4) and Remark 1.1; Section 2, Eqs. 2.3-2.7, 2.21).

Source says: the sand flux is q_f = alpha chi(g(|u|) - g(u_c)) u/|u| (Eq. 2.3), with
chi = 0 for negative argument and |sigma|^(3/2) for positive (Eq. 2.7), "where ... u_c is
the threshold under which the water velocity does not make the sand move. Every law
encountered in the literature, for instance Meyer-Peter and Müller ... is recovered"; the
resulting bed equations "are degenerated parabolic equations which are, moreover,
singularly perturbed"; extra assumptions "are necessary when g_a may vanish", including
that where |U| <= U_thr the solution is frozen (dU/dt = 0). For the existence proof they
then set u_c^2/u_bar^2 = 0 (Eq. 2.21).

Interpretation (mine): this is the one source I found that states in mathematical terms
that a threshold flux law (with a slope term) makes the Exner equation degenerate
parabolic, with a frozen region where flow is sub-threshold. Their existence result
sidesteps the threshold (u_c = 0), so the threshold-degenerate case is acknowledged but
not analyzed. Context is tidal dunes, not rivers.

### F25. A model that tracks channel bottom and top, aggrades in place, and avulses at a superelevation threshold (Jerolmack and Paola 2007)

Source: Jerolmack, D. J., and Paola, C. (2007), Complexity in a cellular model of river
avulsion, Geomorphology 91, 259-270. Local PDF read (abstract).

Source says: the model "tracks two elevations in each cell, a high elevation representing
the channel (levee) top and a low one representing the channel bottom. The channel
aggrades in place until a superelevation threshold for avulsion is met. After an avulsion
is triggered a new flow path is selected by steepest descent"; outcomes include
"avulsion-related sediment storage and release, leading to pulsed sediment output even
for constant input."

Interpretation (mine): the same two-elevation state as FluvTree (thalweg and
floodplain/bank top). Here the in-place aggradation is allowed to run to a threshold, and
the model then changes topology (relocates flow) by RULE. That is the reduced-complexity
answer to what happens when a channel fills: an event, not a continuous solution.

## Synthesis (interpretation, built on the findings above)

1. Is the feedback recognized? Yes, in two literatures, under different names.
   (a) Engineering, Middle Rio Grande: "sediment plug" (F5-F7). The loop is written out:
   overbank flow carries little sediment, the main channel keeps its load but loses
   capacity, it aggrades, and flow loss increases ("This interrelationship is cyclic",
   Posner 2011). Filling to bank height takes WEEKS (Bosque 2008: < 3 weeks).
   (b) Geomorphology and stratigraphy: in-channel aggradation leading to perching,
   superelevation and avulsion (F1-F4, F25); channel abandonment and fill are the
   aftermath. The physics of flow capture overbank is shared; the plug literature is the
   one that treats the channel side.
   (c) Laboratory: Pitlick et al. (2013, F9) saw a widened threshold gravel channel,
   returned to formative discharge, begin aggrading and keep aggrading.
2. Onset criteria. No validated quantitative criterion for plug onset: Boroughs' PLGNUM
   (fraction of flow lost overbank, days of overbank loss, load / channel area, load
   exponent, concentration profile) "failed to predict the 2008 Bosque plug" (F5). The
   best-supported quantitative threshold is the avulsion one: superelevation of about
   0.5-1 flow depth (F1), with timescale T_A = h/v_A (F2). Julien et al. give capacity
   maximum at W/h ~ 18 and say narrower channels plug faster (F5).
3. What real threshold gravel channels do instead of filling to zero: widen (fast, hours
   to days in flume), fine their bed surface, steepen by aggradation, and, beyond about
   1.22 tau_c, split into multiple near-threshold threads, i.e., braid (F9-F14). Narrowing
   back after a discharge drop needs bars, benches, vegetation or fines (F9). Ultimately
   flow relocates (avulsion) rather than holding a filled channel (F1, F7, F25).
4. Mathematics. Unisize Saint-Venant-Exner is hyperbolic; ill-posedness (ellipticity) is
   a mixed-sediment active-layer problem and not the issue here (F16). The threshold makes
   the bed equation DEGENERATE: bed celerity psi/(1 - Fr^2) and the diffusive-limit
   diffusivity both scale with dq_s/dtau, which vanishes at threshold for an MPM-type
   law (my derivation; consistent with Parker's "order-one ... except right near the
   threshold", F20, and with the degenerate-parabolic statement in Faye et al., F24). A
   second, independent singularity is Fr -> 1 near a hydraulic jump (F17, F20). With
   equilibrium width the threshold drops out (F19), which is why the problem appears only
   with held width.
5. Treatments in the literature: (i) closures that remove the feedback: hold the load
   above bankfull at its bankfull value, or spread deposition over the floodplain width
   (F20); (ii) non-capacity (adaptation-length) bed load, L_a ~ tens of depths (F22);
   (iii) moving-boundary / front tracking with a jump condition (F21); (iv) a
   rule-based topology change (avulsion) at a superelevation threshold (F25); (v) for
   explicit split schemes, a CFL based on the coupled eigenvalues (F18). I found NO
   source that regularizes the threshold itself for an implicit Newton solver.

## Negative results (where I looked and did not find it)

- No source analyzes a near-threshold GRAVEL channel's response to a DROP in discharge at
  fixed supply and fixed width, other than the single stopped run in Pitlick et al. 2013.
  Phillips and Jerolmack 2016, Phillips et al. 2022, Popović et al. 2021 and Pfeiffer et
  al. 2017 all treat the above-threshold (widening) side.
- No recognized "bistability" of near-threshold channels found; the recognized
  instability is planform (single thread to braided) under excess load (F13, F14).
- No river-hydraulics paper found that names the threshold degeneracy of
  Saint-Venant/backwater-Exner or proposes a remedy for it (searches logged below).
- Sediment-plug literature is for a sand-bed, suspended-load river; I found no
  gravel-bed sediment-plug study.

## Sources checked (including dead ends)

- READ: Mohrig et al. 2000 (local PDF); Jerolmack and Mohrig 2007 (local); Slingerland and Smith 1998 (local); Bryant, Falk and Paola 1995 (local).
- READ (web): Julien, Park, Baird and Holste 2024 (CERJ HTML; equations as images NOT READ); Boroughs 2005 dissertation (abstract only); Posner 2011 dissertation (full PDF text, Appendix A read in part).
- NOT READ: Park dissertation full text (CSU); Boroughs et al. 2011 PLGNUM paper (seen only as cited by Julien et al. 2024); Tetra Tech 2010 report (seen only as cited by Posner); Diehl 2000 (USGS, cited by Posner for "matter of weeks").
- Search "Posner Duan 2012 sediment plug": no journal paper found; the dissertation appendix is the available version.
- READ (local): Parker 1978 Part 2; Pitlick, Marr and Pizzuto 2013; Phillips and Jerolmack 2016; Pfeiffer, Finnegan and Willenbring 2017; Métivier et al. 2016 (abstract).
- Phillips et al. 2022 (Nature Reviews Earth & Environment, doi:10.1038/s43017-022-00282-z): local file is the SUPPLEMENT only; main text NOT READ locally.
- Not in library: Abramian, Devauchelle and Lajeunesse; Seizilles et al.; Popović et al. (laboratory threshold rivers). Checked by filename grep.
- READ (web): Phillips et al. 2022 accepted manuscript (Padova repository PDF, downloaded and text-extracted); Popović et al. 2021 (ar5iv HTML, via WebFetch summary).
- NOT READ: Abramian, Devauchelle and Lajeunesse 2020 (Phys. Rev. E), search-result abstract only.
- READ (local): Johnson 2016; Siviglia, Stecca and Blom (chapter, 2017); Ancey 2010 (abstract; stochastic Exner at incipient motion, NOT relevant to the fill feedback or threshold degeneracy).
- READ (web): Cordier, Le and Morales de Luna 2011 (HAL preprint PDF). Lyn and Altinakar 2002: abstract via search summary only, full text NOT READ.
- Schmidt and Wilcock 2008 (WRR, sediment surplus/deficit metric below dams): abstract only via USU Digital Commons; PDF download returned an HTML block page; NOT READ beyond the abstract. Not used as a finding.
- Web search "Exner equation threshold of motion degenerate diffusion moving boundary gravel front" (extended): NO source linking a threshold transport law to degenerate diffusion or a free boundary in the Exner equation. Dead end.
- READ (local): Wickert and Schildgen 2019 (Section 2).
- READ (web): Parker e-book lecture files Ch. 14, 15, 20 (PowerPoint downloaded from hydrolab.illinois.edu and converted with LibreOffice). Ch. 13, 22, 27 and Word "extended explanation" files NOT READ.
- READ (web): Parker e-book Ch. 16 lecture (moving boundary); Faye, Frénod and Seck (arXiv PDF, parts). Abstract pages only: Cao et al. 2012; Li et al. 2014; Cui et al. 2003 (secondary pages); Swenson et al. 2000 (search snippet).
- Web search "regularization of critical Shields threshold ... implicit Newton ... smoothing": NO source on regularizing the threshold for implicit solvers. Dead end.
- Web search "Exner threshold degenerate parabolic / free boundary / variational inequality" (extended): only Faye et al. (tidal dunes) and a homogenization paper (arXiv:2306.13925, NOT READ). No river (Saint-Venant/backwater-Exner) analysis of the threshold degeneracy found.
- NOT READ (not found open or not reached): Hudson and Sweby 2003 (J. Sci. Comput., formulations for sediment transport hyperbolic systems); Castro Díaz, Fernández-Nieto and Ferreiro 2008; Stecca, Siviglia and Blom 2014 (only as summarized in their 2017 chapter, F16); Slingerland and Smith 2004 (Annu. Rev.); Hajek and Wolinsky 2012; Parker 1976; Grant, Schmidt and Lewis 2003; Diehl 2000; Abramian et al. 2020; Park dissertation.
- READ (local): Jerolmack and Paola 2007 (abstract).
