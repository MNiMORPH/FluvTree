STATUS: COMPLETE

# HEC-RAS (and predecessors HEC-2, HEC-6): how it handles the ten problems

Survey for FluvTree, 2026-11-28. Assignment and rules: `BRIEF.md` in this directory.
Every claim carries its source. A claim that could not be verified is marked UNVERIFIED.
Source keys (S1 to S8) are defined in "Sources checked" at the end. "TR" is the online 1D Sediment Transport
Technical Reference Manual and "UM" the online 1D Sediment Transport User's Manual (both S3); for these the
citation is the page's path under `https://www.hec.usace.army.mil/confluence/rasdocs/rassed1d/`, because the
online manuals have no page numbers. Page numbers of the form "p. 2-9" are those of S1 (the Version 5.0 PDF).
Equations are transcribed into plain text from the manuals; the wording in quotation marks is exact.

## 1. What we now have, in one paragraph

HEC-RAS solves the fixed-bed part of our problem (standard-step backwater on a channel with overbanks) the
conventional way and documents every choice; its mobile-bed part is a split, explicit, first-order scheme with all
quantities at cross sections, and its manuals record, as modeling notes, the same grid-scale troubles we have met.
Three of its documented experiences bear directly on our open decisions: (1) its sediment option that takes the
transport slope as the energy-line drop across two reaches, centered on a section (our center slope), is stated to
cause "numerical instabilities (leap-frog errors)", and a one-sided, downstream ("downwind") drop was added in
version 6.2 in response; (2) HEC-6's three-section smoothing of hydraulics (weights 0.25, 0.5, 0.25), introduced
to damp alternating erosion and deposition, is now "not recommended" because it produces a "Saw Tooth"
instability; (3) its Rouse-Diffusion floodplain method integrates each grain class's Rouse profile above the bank
elevation to find what can leave the channel, which is AW's arrival rule. It has no law for channel width: banks
only retreat (BSTEM, or a trapezoid with a user-set maximum width), nothing narrows a channel, and a channel that
fills stops the run. It is closed source, so it can be neither a dependency nor a source to adapt. It can be an
independent check of the fixed-bed backwater and, with more effort, of a fixed-width mobile-bed run, on Windows.

## 2. Identity

| Item | Finding | Source |
| --- | --- | --- |
| Name | HEC-RAS (Hydrologic Engineering Center's River Analysis System) | S1 title page |
| Maintainer | U.S. Army Corps of Engineers, Hydrologic Engineering Center (CEIWR-HEC), Davis, California | S1, S6 |
| URL | https://www.hec.usace.army.mil/software/hec-ras/ | S6 |
| Current release | 7.0.2 (download page read 2026-11-28; release date not read); a "HEC-RAS 2025 Beta" is listed in the site menu | S6 |
| Alive | Yes. Archived releases 6.0 to 7.0.1 and 6.7 betas are listed beside 7.0.2 | S6 |
| Open source | No. "CEIWR-HEC generally discourages the distribution of CEIWR-HEC source code." | S7 |
| License | No software license in the open-source sense. "Use is not restricted and individuals outside of USACE may use the program without charge." Subject to HEC's Terms and Conditions of Use (not read). | S6, S7 |
| Compatible with GPL-3.0-or-later | Not applicable as code: there is no source to combine. Running the executables as a separate program and reading their output does not touch FluvTree's license. | S7 |
| Language | UNVERIFIED (from memory: Fortran compute engines, a Windows graphical interface in Visual Basic and .NET) | none |
| Install | Windows installer (Windows 10/11, 64-bit). "Linux (compute engines only)". No pip or conda package. | S6 |
| Python interface | None official. Third-party: the `HECRASController` COM object installed with the Windows program (driven through `win32com`), and `ras-commander` (MIT, on PyPI, last push 2026-11-28). See Sect. 5. | S8 |
| What it solves | 1D steady gradually varied flow (energy equation, standard step; momentum at jumps, bridges, junctions); 1D and 2D unsteady flow; 1D mobile-bed sediment transport by grain class with quasi-unsteady or unsteady hydraulics; bank failure (BSTEM); 2D sediment | S1 Ch. 2, S3 |

Predecessors. **HEC-2** (S5) is the steady-flow standard-step program; HEC-RAS's friction-loss equations, default
and guidance are carried over from it unchanged (S5 Sect. 2.5 and 4.7; S1 pp. 2-9 to 2-10, 4-3). The one
computational difference that matters here is the subdivision of overbank conveyance (below, problem 2).
**HEC-6** (S4, "Scour and Deposition in Rivers and Reservoirs", August 1993) is the mobile-bed predecessor: a
"one-dimensional continuous simulation model that uses a sequence of steady flows to represent discharge
hydrographs" (S4 Sect. 1.5, p. 4). HEC-RAS's quasi-unsteady sediment model inherits from it the control volume
centered on a cross section, the explicit Exner update, the veneer bed change, the movable bed limits, the
entrainment limiter, the Thomas ("Exner 5") mixing method, the bed exchange iterations (SPI), and the section
weighting factors (S3 pages cited below; S4 Sect. 2.3.1).

## 3. The ten problems

### Problem 1. Where the friction slope lives; averaging; staggering; odd-even modes

**Hydraulics: everything at cross sections, friction slope averaged over the reach between two sections.**

Energy equation, solved from one section to the next "with an iterative procedure called the standard step
method" (S1 p. 2-2, Eq. 2-1):

    Z2 + Y2 + a2 V2^2 / (2g) = Z1 + Y1 + a1 V1^2 / (2g) + he

Head loss (S1 p. 2-3, Eq. 2-2), with "L = discharge weighted reach length", "Sf = representative friction slope
between two sections", "C = expansion or contraction loss coefficient":

    he = L Sf + C | a2 V2^2 / (2g) - a1 V1^2 / (2g) |

    L = (Llob Qlob + Lch Qch + Lrob Qrob) / (Qlob + Qch + Qrob)                      (2-3)

"Friction loss is evaluated in HEC-RAS as the product of Sf and L (Equation 2-2), where Sf is the representative
friction slope for a reach and L is defined by Equation 2-3. The friction slope (slope of the energy gradeline) at
each cross section is computed from Manning's equation as follows" (S1 pp. 2-9 to 2-10):

    Sf = (Q / K)^2                                                                    (2-12)

"Alternative expressions for the representative reach friction slope Sf in HEC-RAS are as follows" (S1 p. 2-10):

    Average Conveyance Equation            Sf = ( (Q1 + Q2) / (K1 + K2) )^2            (2-13)
    Average Friction Slope Equation        Sf = (Sf1 + Sf2) / 2                        (2-14)
    Geometric Mean Friction Slope Equation Sf = sqrt(Sf1 x Sf2)                        (2-15)
    Harmonic Mean Friction Slope Equation  Sf = 2 (Sf1 x Sf2) / (Sf1 + Sf2)            (2-16)

Default: "Equation 2-13 is the 'default' equation used by the program; that is, it is used automatically unless a
different equation is selected by the user. The program also contains an option to select equations, depending on
flow regime and profile type (e.g., S1, M1, etc.)." (S1 p. 2-10).

Which to use for which profile (S1 p. 4-3; the online text of version 7.0 is word for word the same, S2):

"Any of the above friction loss equations will produce satisfactory estimates provided that reach lengths are not
too long. The advantage sought in alternative friction loss formulations is to be able to maximize reach lengths
without sacrificing profile accuracy."

"Equation 2-13, the average conveyance equation, is the friction loss formulation that has been set as the default
method within HEC-RAS. This equation is viewed as giving the best overall results for a range of profile types (M1,
M2, etc). Research (Reed and Wolfkill, 1976) indicates that Equation 2-14 is the most suitable for M1 profiles.
(Suitability as indicated by Reed and Wolfkill is the most accurate determination of a known profile with the
least number of cross sections.) Equation 2-15 is the standard friction loss formulation used in the FHWA/USGS
step-backwater program WSPRO (Sherman, 1990). Equation 2-16 has been shown by Reed and Wolfkill to be the most
suitable for M2 profiles."

"Another feature of this capability is to select the most appropriate of the preceding four equations on a cross
section by cross section basis depending on flow conditions (e.g., M1, S1, etc.) within the reach. At present,
however, the criteria for this automated method (shown in Table 4-1), does not select the best equation for
friction loss analysis in reaches with significant lateral expansion, such as the reach below a contracted bridge
opening."

Table 4-1, "Criteria Utilized to Select Friction Equation" (S1 p. 4-4):

| Profile type | Is friction slope at current cross section greater than friction slope at preceding cross section? | Equation used |
| --- | --- | --- |
| Subcritical (M1, S1) | Yes | Average Friction Slope (2-14) |
| Subcritical (M2) | No | Harmonic Mean (2-16) |
| Supercritical (S2) | Yes | Average Friction Slope (2-14) |
| Supercritical (M3, S3) | No | Geometric Mean (2-15) |

A fifth entry in the option list, "HEC-6 Slope Averaging Method" (S1 p. 4-3), is not defined in S1. HEC-6's own
manual gives its friction loss (S4 Sect. 2.2.2.1, p. 9, "calculated by Method II (USACE 1959)"; read from the page
image), which averages the geometry of the two sections, not their slopes or conveyances:

    hf = ( Q / K't )^2                                                                (2-3)
    K't = sum over j = 1..NSS of (1.49 / nj) ((A2 + A1)/2)_j ( ((R2 + R1)/2)_j )^(2/3) / Lj^(1/2)      (2-4)

That the HEC-RAS menu entry is this equation is my reading; the manual does not say so (UNVERIFIED).

Solution of one step (S1 pp. 2-11 to 2-12): assume a water surface, compute conveyance and velocity head, "compute
Sf and solve Equation 2-2 for he", solve Eq. 2-1, repeat "until the values agree to within .01 feet (.003 m), or
the user-defined tolerance"; second trial by 70 % of the error, then a secant method; at most 20 iterations by
default; on failure the "minimum error water surface" or critical depth is used with a warning. "In general, when
the program cannot balance the energy equation at a cross section, it is usually caused by an inadequate number of
cross sections (cross sections spaced too far apart) or bad cross section data."

**No staggering.** Water surface, energy, conveyance and friction slope all belong to the cross section; only the
loss term belongs to the reach. Nothing in S1 mentions odd-even modes of the fixed-bed profile; the remedy offered
for a profile that will not balance is closer sections (S1 p. 2-12; interpolation, S1 p. 4-4).

**Sediment: the transport slope is a separate choice, and here the manual records grid-scale modes.** "This slope
does not affect the hydraulic calculations. HEC-RAS only uses it in the sediment transport equations." Three
options (UM `1d-sediment-transport-user-s-manual/simulating-sediment-transport/sediment-computation-options-and-tolerances/sediment-transport-energy-slope`):

1. "Local Energy Slope Method (Default)": "By default HEC-RAS computes this slope locally at the cross section by
   back calculating the friction slope from Manning's equation", `Sf = (Flow / Conveyance)^2`.
2. "Average Energy Slope - Cell Centered": "computes a gradient between the Energy Grade Lines ... upstream and
   downstream of the computational cross section":
   `Sf = (EGL_US XS - EGL_DS XS) / (DS Dist_US XS + DS Dist_XS)`.
3. "Average Energy Slope - Downwind": "Sometimes the Cell Centered Average Energy Slope (Average Energy Slope (Cell
   Centered)) causes numerical instabilities (leap-frog errors). Therefore, versions 6.2 and later include an
   alternate form that computes the slope of the energy grade line between the computational cross section and the
   next cross section downstream": `Sf = (EGL_XS - EGL_DS XS) / DS Dist_XS`.

"Users choose the alternate methods most often when modeling headcuts or dam removals."

Option 2 is the slope FluvTree now uses at cell centers ("across two cells", `docs/FRAME.md`); option 3 is the
slope FluvTree uses at faces. HEC-RAS's statement that option 2 causes leap-frog errors is the closest thing in its
manuals to our remaining cell-to-cell alternation of width. Whether the two are the same mode is a hypothesis, not
something the manual establishes.

**Smoothing across sections: tried in HEC-6, now discouraged.** (UM `.../sediment-computation-options-and-tolerances/cross-section-weighting-factors-default-recommended`):
"Transport capacity fluctuates from cross section to cross section due to random changes in transport capacity.
Sediment scoured from one cross section is often deposited in the next cross section. This numerical artifact
often generates oscillations, alternating erosion-deposition patterns, particularly early in a simulation."
"HEC 6 introduced cross section weighting factors to smooth out these effects. Cross section weighting factors
average the hydrodynamic parameters of several cross sections to compute transport capacity. Earlier versions of
HEC-RAS adopted this feature as well as the 0.25-0.5-0.25 weighting default." "However, these weighting factors can
also cause model instabilities". "A 'Saw Tooth' instability often indicates errors propagated by cross section
weighting factors. Weighting factors are particularly problematic with rectangular, trapezoidal, or other simple
cross sections. Try setting weighting factors to 0-1-0, which will only use hydrodynamics from the current cross
section for sediment capacity calculation." The feature is retained "for backward compatibility" and is "not
recommended for most models".

### Problem 2. Depth and transport capacity at a face between unlike sections

HEC-RAS has no faces. Each cross section owns a control volume, and the capacity of the section is the load that
leaves that volume.

- "HEC-RAS sediment control volumes are 'centered' around each cross section ... Control volumes extend from the
  midpoint between the cross section and the next one upstream to the same midpoint downstream." (UM
  `.../entering-and-editing-sediment-data/initial-conditions-and-transport-parameters/maximum-depth-or-minimum-elevation`).
- "HEC-RAS solves the sediment continuity equation by computing a sediment transport capacity for control volume
  (Qs-out) associated with each cross section, comparing it to the sediment supply (Qs-in) entering the control
  volume from the upstream control volume or local sources (e.g. lateral sediment loads). If capacity is greater
  than supply, HEC-RAS satisfies the deficit by eroding bed sediments. If supply exceeds capacity, HEC-RAS deposits
  the sediment surplus." (TR `1d-sediment-transport-technical-reference-manual/sediment-continuity`).
- HEC-6 states the same scheme: "The sediment load, Gd, is calculated by considering the transport capacity at
  point P, the sediment inflow, availability of material in the bed, and armoring." "The sediment leaving the
  control volume, Gd, becomes the Gu for the next downstream control volume." (S4 Sect. 2.3.1.3, p. 18).

So the flux between two sections is the capacity of the upstream one (first-order upwind), reduced by limiters; no
depth or section is constructed between them. The only averaging between unlike sections is the weighting-factor
option of problem 1.

Subdivision of conveyance between channel and overbanks (S1 pp. 2-4 to 2-5): "The approach used in HEC-RAS is to
subdivide flow in the overbank areas using the input cross section n-value break points (locations where n-values
change) as the basis for subdivision". Per subdivision, in US customary units:

    Q = K Sf^(1/2)                 (2-4)
    K = (1.486 / n) A R^(2/3)      (2-5)

"The program sums up all the incremental conveyances in the overbanks to obtain a conveyance for the left overbank
and the right overbank. The main channel conveyance is normally computed as a single conveyance element. The total
conveyance for the cross section is obtained by summing the three subdivision conveyances (left, channel, and
right)." HEC-2 instead computed conveyance "between every coordinate point in the overbanks"; the option is kept,
and "the HEC-RAS default approach will provide a lower total conveyance for the same water surface elevation"
(S1 p. 2-5). One water surface and one energy per section; the velocity-head coefficient from the three
conveyances (S1 p. 2-9, Eq. 2-11):

    alpha = At^2 ( Klob^3/Alob^2 + Kch^3/Ach^2 + Krob^3/Arob^2 ) / Kt^3

This is the divided-channel method FluvTree's `CompoundChannelFlow` uses.

What hydraulics feed the capacity: the channel's. "transport capacity is based on the results from the hydraulic
channel (the portion of the model between the hydraulic bank stations)" (UM
`.../sediment-properties-options/bed-change-options`); HEC-6: "Sediment transport potential is based upon the
hydraulic and sediment characteristics of the channel alone." (S4 Sect. 1.4, p. 3). The width that multiplies a
transport rate per unit width is "the wetted top width between the Movable Bed Limits" (UM
`.../initial-conditions-and-transport-parameters/movable-bed-limits`), so "movable bed limits that are farther
apart, often generate more transport capacity" (TR `.../computing-transport-capacity`). The floodplain carries no
bed-material transport of its own.

Exner equation as written (TR `.../sediment-continuity`), with B "channel width", eta "channel elevation",
lambda_p "active layer porosity":

    (1 - lambda_p) B (d eta / dt) = - d Qs / dx

HEC-6's finite-difference form (S4 p. 18, Eqs. 2-33 and 2-34; read from the page image), with Bsp the "width of
movable bed at point P", Gu and Gd the "sediment loads at the upstream and downstream cross sections", Lu and Ld
the reach lengths, Ysp the "depth of sediment", and 0.5 "the 'volume shape factor'":

    (Gd - Gu) / (0.5 (Ld + Lu)) + Bsp (Y'sp - Ysp) / dt = 0
    Y'sp = Ysp - (dt / (0.5 Bsp)) (Gd - Gu) / (Ld + Lu)

Capacity by grain class: transport potential of each class computed "as if it were the only grain class in the
system", then prorated by its fraction in the active layer (TR `.../computing-transport-capacity`). Transport
functions include Meyer-Peter and Mueller in the form of Vanoni (1975), `q* = 8 (tau* - 0.047)^(3/2)` with a
form-drag correction, with a "Use Wong and Parker Correction to MPM" option, and Engelund and Hansen
(TR `.../sediment-transport-potential-functions/meyer-peter-mueller` and `/engelund-hansen`; UM
`.../sediment-properties-options/transport-function-and-calibration`).

### Problem 3. Partition between channel and floodplain; overbank deposition

HEC-RAS has one bed gradation and one sediment balance per cross section; channel and floodplain are not separate
stores. What it partitions is where the computed deposit is put on the cross section.

Default, the veneer method (TR `.../bed-change/veneer-method`): "The veneer method changes all the wetted nodes
within the movable bed limits the same vertical distance." "an alternate method which allows overbank deposition is
available. This option handles erosion in precisely the same way as the default method, confining erosion to the
movable bed limits. For the depositional case, however, HEC-RAS distributes bed change equally between all of the
wetted points regardless of whether they are between the erodible bed limits or not ... The principle behind this
method is that eroding velocities or shears are limited to the channel, but deposition can occur in the floodplain
where slowly moving water allows material to settle out." (This is the older option "allow deposition outside
movable bed limits"; in HEC-6, "Deposition is allowed to occur in all wetted areas, even if the wetted areas are
beyond the conveyance or movable bed limits. Scour occurs only within the movable bed limits.", S4 p. 3.)

Current interface: a 2 x 2 choice, by process (erosion, deposition) and place (channel, overbank), where
"'Channel' and 'Overbank' in these methods are determined by Movable Bed Limits NOT Bank Stations" (UM
`.../sediment-properties-options/bed-change-options`). The four permutations (UM
`.../bed-change-options/four-global-channel-overbank-mobile-bed-permutations`): (a) channel only, the default,
which "can overpredict channel deposition. It can even lead to the Unrealistic Vertical Adjustment or 'Channel
Filled with Sediment' Errors, that can crash the sediment model. It can also lead to a perched channel or an
inverted channel"; (b) deposition, not erosion, in the overbank, which "may, actually, be the appropriate method in
more models than the default" but "tends to over-predict overbank deposition (which can lead to artificial channel
erosion)"; (c) erosion everywhere, "rarely an appropriate modeling approach"; (d) overbank erosion only, "almost
never appropriate".

Why the veneer over-deposits on floodplains, in the manual's words (UM
`.../bed-change-options/floodplain-deposition-methods/floodplain-mass-partition-methods`): it "deposits the same
grain classes in the floodplain as the channel (based on channel hydraulics)"; "allows bed load to deposit on the
floodplain when floodplain deposition is usually limited to wash load or, at least, suspended bed-material load";
"deposits the same sediment thickness on the floodplain as the channel, which is rarely observed"; "does not
conserve mass within the grain classes, converting floodplain deposits to the channel active-layer gradations when
the water falls to only inundate the channel"; "only deposits in the floodplain if the channel deposits (when these
processes are often separate)"; "assigns mass to the floodplain based on the total wetted width of the floodplain".

Version 6.6 and later split the choice in two (UM `.../bed-change-options/floodplain-deposition-methods`): a
Floodplain Partition (how much mass goes overbank: None; Veneer, in which "the floodplain gets mass proportional to
the ratio of its wetted width relative to the total wet width"; Reservoir; Grain Class threshold, in which classes
at or coarser than a user's threshold "only deposit between the movable bed limits") and a Floodplain Distribution
(where it lands: Veneer, Linear with distance from the movable bed limit, or Distance Decay after Walling and He,
1998, which "simulates the shape of natural levees").

Two classes of partition, stated in a way that matches our design question (UM `.../bed-change-options`): "Some of
the methods compute the mass available for floodplain deposition before the Exner equation (sediment mass balance),
remove the sediment from the mass balance, then compute sediment continuity (Exner) on the sediment remaining in
the channel, applying that bed change only to the channel. These models may deposit in the floodplain and erode
the channel in the same time step because the algorithms are separated. The other class ... If the Exner equation
and limiters computes a sediment surplus for that time step, HEC-RAS then uses the Floodplain Partition Method to
determine how much of that mass deposits on the floodplain, forcing the rest to deposit in the channel."

**The Rouse-Diffusion method is AW's arrival rule for water leaving a channel** (TR
`.../bed-change/rouse-diffusion-method`): "First, it uses the Rouse equation to compute how much of each grain
class is available for floodplain deposition. Then it uses a diffusion equation to compute how much of that
available sediment can diffuse out to each floodplain node. Finally, it does a mass balance and fall velocity
analysis". HEC-RAS "uses the Rouse distribution to distribute those computed concentrations and determine the
fraction of sediment that is transporting above the bank stations"; "Then the model integrates the concentration in
the portion of the water column between the bank elevation and the water surface elevation (for each grain class).
That concentration is the 'floodplain available' concertation (Cfp)." Lateral spreading uses "an equation
developed by Yotsukura and Cobb (1972) and applied to sediment in Pizzuto (1987)". Its stated liability: "This
method does not account for floodplain deposition by advection ... advection is often an order of magnitude more
important for floodplain deposition (Pizzuto, personal communication)", and the method "tends to chronically
under-predict floodplain deposition"; "The Rouse Diffusion Method is not available in version 6.6" (UM
`.../floodplain-mass-partition-methods`). The equations on that page are images and were not transcribed.

Nothing returns sediment from floodplain to channel when water returns: the floodplain is a sink, and "Minor
deposition on very large floodplains during large floods can introduce an artificial sediment sink causing illicit
scour in the channel" (UM `.../bed-change-options`).

### Problem 4. A channel that fills, or widens to its valley walls; minimum depth

- **A filled channel stops the run.** Runtime error "No flow in channel at river/station (channel may have
  overfilled with sediment)": "If the channel fills with sediment - pushing all flow to the overbanks - the model
  will stop." Remedies offered: move bank stations "up/out"; "Switch to allow deposition outside the channel. If the
  model only deposits in the channel (the default) the channel can fill with sediment that should be depositing in
  the floodplain." (UM `1d-sediment-transport-user-s-manual/trouble-shooting/common-sediment-transport-error-messages`).
  The related "Unrealistic Vertical Adjustment" error "occurs most often at the upstream cross section. If the
  transport function, load, bed gradation, and load gradation are not in quasi-equilibrium at the beginning of the
  simulation, the upstream cross section will often deposit until it is full." (same page). This is our filling
  head cell.
- **No minimum channel depth** was found in either sediment manual. The veneer keeps the channel's shape while it
  rises; with movable bed limits inside the banks a depositing bed makes "inverted" sections "where the depositing
  nodes rise above those that do not move" (UM `.../movable-bed-limits`).
- **Filling deepest first** exists as the "Reservoir" option, which deposits "proportional to water depth", but
  "Depth dependent deposition cross sections converge on flat channels and can presently lose the channel shape";
  it "performs best in settings of monotonic channel deposition" (UM
  `.../bed-change-options/alternate-channel-deposition-method`).
- **Floor.** "Max Depth" or "Min Elev" bounds erosion below ("known bedrock control"); when a section scours to it,
  "Recent versions of HEC-RAS partition capacity based on the initial bed gradation", because with an empty active
  layer the capacity is zero and "it will deposit all of the sediment in one time step, and erode in the next,
  causing oscillating errors" (UM `.../maximum-depth-or-minimum-elevation`; TR `.../computing-transport-capacity`,
  "Partition Gradations for Empty Sediment Control Volumes").
- **Valley walls.** No cap of channel width at valley walls. The Simplified CEM (problem 5) "will still clip the
  cross section at the specified slope, 'eroding' the bluff or bank" (UM
  `.../bed-change-options/alternate-erosion-method-cem`).

### Problem 5. Evolving channel width

The base model has none: "The classical mobile bed algorithms in HEC-RAS only compute vertical movement of the bed"
(TR `.../bstem-technical-reference-manual/toe-erosion-fluvial-or-hydraulic-erosion`); HEC-6: "There is no provision
for simulating the development of meanders or specifying a lateral distribution of sediment load across a cross
section." (S4 p. 4). Two additions widen a channel; none narrows it.

1. **BSTEM** (USDA-ARS Bank Stability and Toe Erosion Model; TR `.../bstem-technical-reference-manual` and
   children). Bank failure: planar failure surfaces, factor of safety by the Layer Method or Method of Slices,
   searched over 100 elevations up the bank; "if FScr is less than one, fail the bank, update the cross section,
   and send the bank sediments to the routing model". Toe scour: "If the clay content of the layer is greater than
   twenty percent, the software uses an excess shear cohesive equation ... For clay content less than twenty
   percent, scour is computed using a transport function." Geometry: "Nodes between the movable bed limits are
   adjusted vertically (and uniformly) and the wetted nodes outside the movable bed limits are adjusted laterally
   (and independently)." It needs geotechnical parameters by bank layer.
2. **Simplified Channel Evolution Model** for reservoir deposits (UM `.../alternate-erosion-method-cem`): erodes "in
   the shape of a trapezoidal channel" with user-set "Max Width" and "Side Slope" "(after Cui et al., 2005 and
   Cantelli et al., 2004)". "the channel will expand until it reaches a maximum width (after Morris et al., 2008).
   Once it scours to the Max Width it incises ... until it reaches the bottom of the sediment volume"; then "the
   trapezoidal channel will expand laterally". "Selecting a maximum bottom width is difficult and uncertain."

A search of all 185 pages of S3 for "accretion", "bank deposition" and "narrow" found no bank-accretion or
narrowing law. HEC-RAS has nothing to offer for our width law beyond the BSTEM toe-scour form.

### Problem 6. Boundary conditions

Sediment, upstream (UM `.../entering-and-editing-sediment-data/sediment-boundary-conditions` and children):

- **Equilibrium Load.** "HEC-RAS computes the equilibrium sediment transport capacity - for each time step and
  grain class - at the upstream cross section and introduces these capacities as load time series into the next
  cross section. Since load is set to capacity at this boundary, equilibrium load cross sections are essentially
  pass through nodes. They will not aggrade or degrade." Warning: "the equilibrium boundary condition is extremely
  sensitive to the bed gradation at the upstream cross section and the selected transport function ... assign it to
  a cross section well upstream of the area of interest".
- **Rating Curve.** Paired flow and load (or concentration), with a gradation per flow. "If flows occur that exceed
  the upper bound of the rating curve, HEC-RAS will not extrapolate"; below the lowest flow it interpolates to
  "zero-sediment load at zero flow".
- **Sediment Load Time Series** (entered by hand or from DSS).
- **Clear Water** (6.0 and later): "The model will bring flow in at this cross section but no sediment."

There is no ghost node: the imposed load is the inflow to the first control volume, which then deposits or erodes
like any other (and is where "Unrealistic Vertical Adjustment" usually appears). There is no downstream sediment
boundary condition; sediment leaves at the last section's capacity. **Pass-through nodes** can be set anywhere:
"Capacity for the node is set equal to supply. The cross section will not deposit or erode." (UM
`.../sediment-properties-options/set-pass-through-nodes`).

Flow (UM `.../flow-data-and-event-conditions/entering-and-editing-quasi-unsteady-flow-data/boundary-conditions`):
"Each upstream boundary ... requires a Flow Series boundary. Quasi-unsteady flow models must be dendritic, which
means they will have one and only one downstream boundary. HEC-RAS includes three options for setting
quasi-unsteady downstream boundary conditions: Stage Time Series, Rating Curve, or Normal Depth."

### Problem 7. Confluences

**Flow** (steady; S1 pp. 4-9 to 4-18). "The default method is an energy based solution. This method solves for
water surfaces across the junction by performing standard step backwater and forewater calculations through the
junction. The method does not account for the angle of any of the tributary flows." For subcritical combining flow,
"backwater calculations are performed separately across the junction for each of the two upstream reaches ...
Friction losses are based on the length from station 4.0 to 3.0 and the average friction slope between the two
sections. Contraction or expansion losses are also evaluated across the junction." (S1 p. 4-10, Eq. 4-4):

    WS4 + a4 V4^2/(2g) = WS3 + a3 V3^2/(2g) + L4-3 Sf4-3 + C | a4 V4^2/(2g) - a3 V3^2/(2g) |

So each tributary gets its own energy balance against the section below the junction; the two upstream water
surfaces are not forced equal. The momentum method "uses the same logic" but balances specific force along the
direction of the downstream reach, with tributary angles (S1 p. 4-17, Eq. 4-5):

    SF3 = SF4 cos(theta1) - Ff4-3 + Wx4-3 + SF0 cos(theta2) - Ff0-3 + Wx0-3

with `SF = Q^2 beta / (g Am) + At Ybar` (Eq. 4-3), friction and weight forces in two half-reaches (Eqs. 4-6 to
4-9), and the assumption that "The water surface elevations at section 4.0 and 0.0 are solved simultaneously, and
are assumed to be equal to each other. This is a rough approximation ... the cross sections around the junction
should be closely spaced". At a flow split the user sets the division of discharge by trial (S1 p. 4-12). "This
option is only available for steady flow water surface profile calculations." (S1 p. 4-9).

**Sediment** (UM `.../sediment-boundary-conditions/junctions-and-flow-splits`): "Dendritic junctions, those with
two upstream reaches and one downstream reach, simply combine sediment. Flow splits ... split the sediment of each
grain class proportional to the flow." Options at a split: potential-weighted, flow-weighted with a grain-class
threshold, and by grain class. A confluence is thus the sum of the two upstream sections' outflows entering the
first control volume below, with no junction cell. (HEC-6: "Sediment transport in distributaries is not possible.",
S4 p. 4.)

### Problem 8. Coupling of flow and bed; time stepping

Split and explicit, with the flow quasi-steady.

- "HEC-RAS computes hydraulics each time step before it routs sediment or updates cross sections." (TR
  `.../hydrodynamics-in-a-sediment-model`).
- Quasi-unsteady flow: "representing a continuous hydrograph with a series of discrete steady flow profiles ... The
  steady flow profiles are more stable than the matrix solution of the unsteady Saint-Venant equations, but
  approximating a hydrograph with a series of steady flows does not conserve flow or explicitly account for
  volume." Three nested steps: Flow Duration; Computational Increment ("the primary quasi-unsteady hydraulic and
  sediment time step"; "HEC-RAS updates the bed geometry and hydrodynamics after each computational increment");
  Bed Mixing Time Step (TR `.../quasi-unsteady-flow`).
- The explicit split is named as the source of instability: "Model stability can be sensitive to the Computation
  Increment, because HEC-RAS assumes that hydraulics and bed geometry are constant. If the bed changes rapidly,
  large computation increments decouple the feedbacks between sediment and hydraulic processes, leading to
  unreasonable deposition or erosion, which can cause the model to crash." (same page). HEC-6's guidance: "Good
  results have been achieved by using either 1 ft or 10% of the water depth, whichever is less, as the allowable bed
  change in a computational time interval." (S4 p. 18).
- Bed exchange iterations: "if Bed Exchange Increments variable is 10 (default) HEC-RAS will update the mass and
  gradation of the bed layers every 10% of the computation increment ... The recommended range for this parameter
  is 1 to 50." (UM `.../sediment-computation-options-and-tolerances/sediment-computational-options`). These update
  gradation only: "HEC-RAS holds hydraulic parameters and cross section elevation constant over all mixing time
  step in a computation increment" (TR `.../quasi-unsteady-flow`).
- "Exner 5" is not a time scheme. It is the old name of the Thomas mixing method, "the default sorting and armoring
  method in HEC-RAS ... a three-layer bed mixing algorithm ... (Thomas, 1982), which was the default method in
  HEC-6. It subdivides the active layer into a cover layer and a subsurface layer" (TR
  `.../continuity-limiters/sorting-and-armoring/thomas-mixing-method-exner-5`).
- Limiters stand between surplus or deficit and bed change (TR `.../continuity-limiters/...`): deposition
  efficiency `Cd = Vs(i) dt / De(i)` (fall velocity times step over effective depth, capped at one); entrainment
  coefficient `Ce = 1.368 - exp( -L / (30 D) )`, from HEC-6, "based on undocumented flume experiments", so that
  "the program will always allow at least 36.8% of the deficit to erode"; and the armoring algorithms. An option
  limits sediment velocity to water velocity, since plain Exner routing "often moves sediment faster than the water
  velocity" (UM `.../sediment-properties-options/transport-method`).
- Mass to bed elevation (TR `.../bed-change/volume-change-and-area-change-conversions/...`): the volume is spread as
  a wedge to the neighboring sections. Simpson's rule, the default for new models:
  `dz = dVolume / ( (1/8) W3 L32 + (3/8) W2 L32 + (3/8) W2 L21 + (1/8) W1 L21 )`; end area; or the single control
  volume `dz = dVolume / ( W2 (L32/2 + L21/2) )`. The legacy mix of two rules "could compute a positive volume
  change (deposition) in the control volume but lower the cross section nodes".
- Unsteady sediment (5.0 and later) uses the implicit Saint-Venant solver for flow, still split from the bed; it is
  "Less stable. Bed change can exacerbate the unsteady model instabilities" (UM
  `1d-sediment-transport-user-s-manual/flow-data-and-event-conditions`, Table 1-1).

Nothing in HEC-RAS solves flow and bed together, and nothing is implicit in the bed. FluvTree's coupled Newton
solve has no counterpart here.

### Problem 9. Run speed

What the manuals credit: (1) steady backwater per increment instead of Saint-Venant ("Individual time steps take
longer, but the variable time step feature usually translates into shorter model runs", Table 1-1 as above): the
Computational Increment is set per flow record, long at low flow and short at high; (2) thresholds that skip work:
"Minimum Bed Change Before Updating Cross Sections" ("The default is 0.02 feet") and "Minimum Bed Change Before
Updating Hydraulics", although "They do not often improve run times dramatically and can introduce instabilities,
particularly in simplified channels" (UM `.../sediment-computational-options`); (3) fewer bed exchange iterations;
(4) a carried-over remainder in place of iterating the mass-to-elevation conversion (same page, "Volume Change
Method"); (5) critical depth only where needed, by a parabolic fit, since "long-term sediment models can call the
steady flow engine tens- or hundreds-of-thousands of times" (UM
`.../simulating-sediment-transport/mixed-flow-quasi-unsteady-sediment-simulation`); (6) for unsteady runs, a
sediment step that is a multiple of the hydraulic step (UM `.../sediment-computation-run-time-multiplier`);
(7) cross sections filtered to fewer than 100 points (UM `.../movable-bed-limits`). No timings are given. The
standard step itself is a scalar secant iteration per section (S1 p. 2-11), with no linear system.

### Problem 10. Supercritical and transcritical flow, hydraulic jumps

Steady flow (S1 pp. 4-7 to 4-8): "The Specific Force equation is used in HEC-RAS to determine which flow regime is
controlling, as well as locating any hydraulic jumps."

    SF = Q^2 beta / (g Am) + At Ybar                                                  (4-3)

Procedure: (1) a subcritical profile from the downstream boundary, flagging every section where the program
"defaults to critical depth"; (2) a supercritical profile from upstream, started at the upstream boundary or at a
flagged critical section; (3) wherever a section has both answers, "Whichever answer has the greater specific force
is considered to be the correct solution"; when the subcritical answer wins, "the program assumes that a hydraulic
jump occurred between that section and the previous cross section". In a subcritical run a balanced water surface
on the wrong side of critical is replaced by critical depth with a warning; the check is triggered at a Froude
number of 0.94 (S1 p. 2-12). "Whenever the water surface passes through critical depth, the energy equation is not
considered to be applicable." (S1 p. 2-15).

Sediment runs (UM `.../simulating-sediment-transport/mixed-flow-quasi-unsteady-sediment-simulation`): earlier
quasi-unsteady versions "would default to critical depth for anything that might be super-critical"; recent
versions add a mixed-flow option that "follows the steady flow, mixed regime approach precisely, but on the
downstream, super-critical, computational pass during each time step, it begins with a calculated critical depth at
the upstream cross section", at the cost of "two computational passes per time step". Caution: "none of the
sediment transport functions in HEC-RAS were developed for super-critical flow regimes."

## 4. What FluvTree can take from this (ideas, since no code can be taken)

1. The four reach averages, the default, and Table 4-1 are a ready-made, cited menu for the friction slope of a
   reach (problem 1). The average-conveyance form, Eq. 2-13, is ten lines to implement and try at our faces.
2. HEC's record on the transport slope: local `(Q/K)^2` by default; centered energy drop reported as causing
   leap-frog errors; one-sided downstream drop added as the remedy; three-point smoothing of hydraulics withdrawn
   as a default because of saw-tooth instability. This is evidence about our center slope from a code with a large
   user base; it is a statement in a user's manual, with no analysis behind it in the text.
3. The Rouse-Diffusion method is prior art for AW's arrival rule and should be cited where the rule is written up
   (Pizzuto, 1987; Yotsukura and Cobb, 1972), together with HEC's finding that diffusion alone under-predicts
   overbank deposition.
4. The two classes of floodplain partition (take the overbank share out before the Exner balance, or split the
   surplus after it) are a clear statement of a choice we also face.
5. Using the initial gradation for capacity on an emptied bed is HEC's fix for an on-off oscillation at a bedrock
   floor; our tapered floor addresses the same thing.

## 5. Driving it from Python, and use as an independent check

| Route | What it can do | What it cannot, or what is unknown | Source |
| --- | --- | --- | --- |
| `HECRASController` (COM, Windows, installed with HEC-RAS; from Python through `win32com`) | Open a project, set the current plan, `Compute_CurrentPlan`, read hydraulic output | Windows only. Whether `Compute_CurrentPlan` runs a quasi-unsteady sediment plan, and whether the controller exposes any sediment data or results, is UNVERIFIED: a search found a 2018 paper in Water (10(10), 1382) said to drive sediment runs from Python, but the page returned HTTP 403 and was not read; a forum report says the call computed only unsteady plans for a water-quality case | S8 (search results only) |
| `ras-commander` (MIT, `pip install ras-commander`, repository pushed 2026-11-28) | Edits HEC-RAS text files, launches plans, reads HDF results; `RasControl` wraps the COM controller; Docker and Apptainer back ends run "Wine preprocessing followed by native Linux unsteady computation" | Its sediment reader (`ras_commander/hdf/HdfResultsSediment.py`) is for "2D mobile-bed" results; its documentation says "Sediment, quasi-unsteady, and water-quality engines are inventoried ... but they are not signalled until their exact native command signatures are qualified" (`docs/user-guide/plan-execution.md`). No 1D quasi-unsteady sediment workflow found | S8 (repository at 4baa626) |
| Linux compute engines from HEC | "Linux (compute engines only)", shipped inside the Windows + Linux installer of 7.0.2 | Which engines are in the Linux set, and whether any of them runs 1D sediment, is UNVERIFIED. `ras-commander`'s process list names separate Windows executables `rasquasisediment.exe` and `rasunsteadysediment.exe` (`ras_commander/_process_inspection.py`), and its Linux containers cover only `RasUnsteady`; a university wiki found by search names `RasGeomPreprocess`, `RasSteady`, `RasUnsteady` (not opened) | S6, S8 |
| Text input files and HDF5 output | Geometry (`.g##`), quasi-unsteady flow (`.q##`), sediment (`.z##`) and plan files are text (UM `.../simulating-sediment-transport/creating-a-plan`); sediment results are in `*.p##.hdf` under "Results→Sediment→Output Blocks→Base Output→Sediment Time Series" and can be read with `h5py` (UM `.../sediment-output-options-and-tolerances/hdf5-output`) | The `.z##` format is undocumented in the pages read; a test river would be set up once in the interface, then varied by script | S3 |

Could it check our test rivers?

- **Fixed-bed backwater: yes, and it is the cheap case.** A prismatic channel with a flat floodplain, Manning,
  three conveyance subdivisions and a known downstream stage is a standard HEC-RAS steady run; compare water surface
  and energy line section by section with `CompoundChannelFlow`. Conditions for a like-for-like comparison:
  expansion and contraction coefficients set to zero, the same friction-slope average on both sides (or ours added
  to match Eq. 2-13), the same alpha (Eq. 2-11), tolerance tightened from the default 0.003 m, SI units. Needs a
  Windows machine or Wine; whether `RasSteady` runs natively on Linux for this is UNVERIFIED.
- **Mobile bed at fixed width: possible, with caveats that must be removed first.** Rectangular sections, one grain
  class, Engelund and Hansen or MPM with the Wong and Parker option, rating-curve or equilibrium load, quasi-unsteady
  flow. To be comparable the entrainment limiter (`Ce`, which never falls to zero but scales erosion where the
  control volume is shorter than 30 depths), the deposition limiter, armoring and the form-drag correction of MPM
  must be neutral or accounted for, and the upwind flux at sections differs from our flux at faces by a first-order
  term. A disagreement would therefore need an overlap check on a case with an analytical answer before it could be
  read as an error on either side.
- **Evolving width, two stores, exchange, a filling channel: no.** HEC-RAS has no counterpart, and stops where a
  channel fills.

## 6. Recommendation

**Independent check for the fixed-bed backwater (and, second, for fixed-width aggradation and incision); not a
dependency; not a source to adapt.** Reasons: (1) closed source and Windows-bound for the sediment model, so it
cannot be imported, vendored or read; (2) its mobile-bed scheme (explicit, split, upwind at sections, veneer bed
change) is the kind of scheme we are replacing, not one to copy; (3) it has no width dynamics and no two-store
exchange; (4) its fixed-bed solver is the reference that reviewers of a backwater model will know, and its manuals
are the most complete written account of the choices we face. The manuals are worth more to us than the program.

## 7. Open items and things not done

- UNVERIFIED items, collected: implementation language; that the "HEC-6 Slope Averaging Method" menu entry is S4
  Eqs. 2-3 and 2-4; whether `HECRASController` runs and reads 1D sediment plans; what the Linux engine set contains
  and whether it runs 1D sediment or steady flow natively; release date of 7.0.2; HEC's Terms and Conditions of Use
  (linked from S7, not read).
- Equations that are images online and were not transcribed: Rouse number and profile, the Yotsukura and Cobb
  lateral diffusion equation, the distance-decay floodplain distribution, the Toffaleti and Laursen functions. The
  pages are listed in "Sources checked".
- Not read: the 1D unsteady-flow junction treatment (S1 Ch. 2, unsteady section; the steady section says only that
  the energy and momentum options are "only available for steady flow"); the 2D sediment manual; Reed and Wolfkill
  (1976) itself, which is the origin of the profile-type guidance and would be the paper to read before choosing an
  average for FluvTree; USACE (1959) "Method II".
- HEC-RAS was not installed or run; nothing here is a test result.

## Sources checked

- S1. HEC-RAS Hydraulic Reference Manual, Version 5.0, February 2016 (CPD-69), PDF, 538 pages:
  https://www.hec.usace.army.mil/software/hec-ras/documentation/HEC-RAS%205.0%20Reference%20Manual.pdf
  Fetched (HTTP 200, 8.7 MB). Read: Ch. 2 pp. 2-2 to 2-17 (energy equation, conveyance, alpha, friction loss,
  computation procedure, momentum); Ch. 4 pp. 4-3 to 4-18 (optional friction loss, mixed flow, junctions); p. 12-35
  (hydraulic parameters of the stand-alone capacity calculator, which sums left overbank, channel and right
  overbank; this is the Hydraulic Design tool, not the mobile-bed model). Its Ch. 13 holds the 2016 version of the
  sediment text (quasi-unsteady flow p. 13-1, continuity p. 13-3, sorting p. 13-12, bed change p. 13-28); the
  online manuals (S3) were used instead because they are current.
- S2. HEC-RAS Hydraulic Reference Manual, online (Confluence; versions 6.0 to 7.0 selectable):
  https://www.hec.usace.army.mil/confluence/rasdocs/ras1dtechref/latest . Fetched. Read
  `.../overview-of-optional-capabilities/optional-friction-loss-equations`, `.../mixed-flow-regime-calculations`,
  `.../modeling-stream-junctions`, `.../theoretical-basis-for-one-dimensional-and-two-dimensional-hydrodynamic-calculations/1d-steady-flow-water-surface-profiles`,
  `.../introduction`. Equations are images or macros (references print as ".Friction Loss Evaluation v6.0:2") and
  child pages are loaded by script, so equations and page numbers come from S1. The friction-loss page is word for
  word S1 p. 4-3. Dead end: `.../appendix/computational-differences-between-hec-ras-and-hec-2` returned only a
  stub of 822 characters.
- S3. HEC-RAS 1D Sediment Transport Technical Reference Manual and User's Manual, online:
  https://www.hec.usace.army.mil/confluence/rasdocs/rassed1d . 185 pages fetched (all HTTP 200) and converted to
  text; the pages cited above were read in full, the rest (dredging, output, BSTEM user's manual, sample
  calculations, cohesive transport, bed roughness predictors) were searched by keyword only. Dead ends:
  `.../rassed1d/latest`, `.../rassed1d/1d-sediment-technical-reference-manual/latest` and
  `.../rassed1d/1d-sediment-user-s-manual/latest` (HTTP 404; the working paths are
  `.../rassed1d/1d-sediment-transport-technical-reference-manual` and
  `.../rassed1d/1d-sediment-transport-user-s-manual`).
- S4. HEC-6 User's Manual, "Scour and Deposition in Rivers and Reservoirs", August 1993 (CPD-6), PDF, 288 pages:
  https://www.hec.usace.army.mil/publications/ComputerProgramDocumentation/HEC-6_UsersManual_(CPD-6).pdf
  Fetched. Read Sect. 1.4 and 1.5 (pp. 3 to 4), Sect. 2.2.2 (p. 9), Sect. 2.3.1 (pp. 15 to 18). Equations 2-3,
  2-4, 2-33 and 2-34 read from page images, because the text layer drops them.
- S5. HEC-2 User's Manual (CPD-2A), PDF, 334 pages:
  https://www.hec.usace.army.mil/publications/ComputerProgramDocumentation/HEC-2_UsersManual_(CPD-2a).pdf
  Fetched. Read Sect. 2.5 (friction loss; Eqs. 7 to 10, default Eq. 7, the average conveyance equation), Sect. 4.7
  (optional friction loss equations; same guidance as S1 p. 4-3) and the note on cross-section spacing ("cross
  section spacing may be maximized when calculating an M1 profile with the average friction slope equation or when
  the harmonic mean friction slope equation is used to compute M2 profiles"). The equations themselves are not in
  the text layer and were not read from images.
- S6. HEC-RAS download page: https://www.hec.usace.army.mil/software/hec-ras/download.aspx . Fetched 2026-11-28.
  Also https://www.hec.usace.army.mil/software/hec-ras/ (fetched, not used).
- S7. HEC Software Distribution Policy: https://www.hec.usace.army.mil/software/distribution_policy.aspx .
  Fetched 2026-11-28.
- S8. Python routes. `ras-commander`: https://github.com/gpt-cmdr/ras-commander , shallow clone at commit 4baa626
  (2026-11-26), license MIT per the GitHub API; files read: `README.md`, `ras_commander/_process_inspection.py`,
  `ras_commander/hdf/HdfResultsSediment.py` (docstring), `docs/user-guide/plan-execution.md`,
  `docs/user-guide/execution-backends.md`, `docs/user-guide/container-execution.md` (by keyword). Web searches
  (three) for the Linux engines and for `HECRASController` with sediment plans returned no primary source; results
  noted but not opened: Docker Hub `rascommander/hec-ras-linux-unsteady_*`, hydrowiki.isnew.info "how to install
  HEC-RAS on Linux", irhpcwiki.hi.is HEC-RAS page, The RAS Solution forum threads. Dead end:
  https://www.mdpi.com/2073-4441/10/10/1382 (HTTP 403).
- Local context: `docs/FRAME.md` (first 120 lines) and `docs/analysis-centered-slope/README.md` (first 40 lines,
  including the table that defines the face and center slopes; the center slope there, "drop of the energy line
  from the node above to the node below, over that distance", is HEC-RAS's "Cell Centered" form). Not read:
  `src/fluvtree/solvers/evolving_channel.py`, `src/fluvtree/hydraulics.py`; the statements above about FluvTree's
  own scheme rest on those two documents and the brief.
- One British spelling remains on purpose: "signalled", inside an exact quotation from `ras-commander`'s
  documentation (Sect. 5).
