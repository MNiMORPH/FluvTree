STATUS: COMPLETE (2026-11-28). Not verified in a primary source: Deal et al. (2023) main text (numbers are
from the authors' data release and Extended Data Table 1), Wiberg and Smith (1987), Komar and Li (1986),
Li and Komar (1986), Grass (1970), Diplas et al. (2008), Valyrakis et al. (2010), Lajeunesse et al. (2010),
Charru et al. (2004), Houssais and Jerolmack (2017), Paintal (1971), Benavides et al. (2022, 2023). Each is
marked where it appears.

# Grain shape and the physics of the onset of bed-load motion as a continuous transition

Report for the brief in `BRIEF.md` (2026-11-28). Reading only. Every number below carries a
note on where it was read. "READ" means read in the paper itself (publisher page, open
full text, or PDF text) during this session; "ABSTRACT" means only the abstract was read;
"SECONDARY" means read in another paper or a search-engine summary; "UNVERIFIED" marks
anything not read in the primary source.

## Source log (every source checked, dead ends included)

The full log is the last section of this file ("Source log"). Each finding block (F1 to F13) also states
how its source was reached.

## Findings

### F1. Houssais, Ortiz, Durian and Jerolmack (2015), Nature Communications 6:6527, doi 10.1038/ncomms7527

Access: READ. Full PDF from https://www.nature.com/articles/ncomms7527.pdf (open access), pages 2 to 5.
(Log: PMC copy PMC4366508 returned a browser-check page, dead end; nature.com PDF worked.)

- Setup (p. 2): closed annular flume, laminar shear (Re <= 3), acrylic spheres d = 1.5 mm, particle density
  1.19 g/ml, fluid viscosity 72.2 mPa s, fluid density 1.05 g/ml, channel width 17 d, six runs at
  0.04 <= tau* <= 0.45, each 10 h to several days. Velocities resolved over seven orders of magnitude.
- Flux law (Fig. 2a caption, p. 3): Q/V_p = a tau* (tau* - tau*_c), tau*_c = 0.1 (taken from earlier similar
  experiments, their ref. 5), fitted a = 0.91 +/- 0.13 1/s. This is a laminar law, not a gravel law.
- Below threshold (p. 4): the run at tau* = 0.04, which is 0.4 of the nominal tau*_c, "exhibits creep in the
  absence of bed load". Bed-load layer thickness h_b/d ~ tau*/tau*_c - 1 for tau* > tau*_c (Fig. 4), so the
  bed-load layer vanishes at a finite Shields number, but "Owing to subcritical creep, transport does not
  totally vanish" (p. 5).
- Velocity profile (p. 3 to 4, Fig. 3): exponential decay with depth in the bed-load layer (regime II) with
  decay length lambda, h_b/lambda = 3 +/- 1; a second, slower exponential-like decay in the creep layer
  (regime III). The boundary between them sits at a constant viscous number I_c ~ 1e-7 for all tau*.
- Size of the creep flux (p. 5): "its contribution to overall mass flux is negligible for flows in excess of
  2 tau*_c", and "the creep fraction rapidly approaches one as the stress decreases towards tau*_c"
  (their Supplementary Fig. 8, NOT read here). No functional form for creep flux against tau* is given in the
  main text; with one sub-critical run there is no exponent to take from this paper.
- Averaging time (Fig. 2b, p. 2): the time for the flux to converge diverges as tau* approaches tau*_c; they
  state that determination of the threshold "depends on the resolution of the measurement".
- Second estimate of the threshold (Fig. 4 caption): the point where the bed-load layer vanishes gives a
  tau*_c "somewhat < 0.1".
- Field relevance: laminar, viscous, spheres. The creep velocities (down to 1e-6 mm/s in Fig. 1d) are far too
  slow to matter for a gravel flux budget; the paper bears on the concept (no true zero) and not on the
  width of the transition in a turbulent gravel river.

### F2. Paehtz, Clark, Valyrakis and Duran (2020), Reviews of Geophysics 58, e2019RG000679

Access: READ in the arXiv copy (arXiv:2002.07614v2, "manuscript submitted to Reviews of Geophysics"; page
numbers below are of that manuscript, section numbers should match the journal). Sections 1, 3.1 to 3.2,
4.2.2, 4.2.3 and 5.1 read; the rest skimmed by keyword.

What a "threshold" is, in their scheme (Sect. 5.1, Fig. 19, ms. pp. 49 to 52):

| Name | Meaning | Number given |
|---|---|---|
| Creeping, Theta > 0 | slow rearrangement in the bed below any yield criterion; "sediment likely is always transported (albeit slowly) for arbitrarily small values of the Shields number" (5.1.1) | none |
| Viscous yield stress Theta_t^max | laminar flow: above it motion never stops | literature values "between 0.1 and 0.4"; about 0.12 for spheres (Sect. 2.1, citing Charru 2004, Houssais 2015 and others) |
| Initiation threshold Theta_t^In | Shields number at which the probability of fluid entrainment exceeds zero; depends on the size of the largest eddies, so on flow depth or boundary-layer thickness (5.1.3) | no number; "much below the Shields curve" |
| Rebound (cessation) threshold Theta_t^Rb | least stress at which the mean flow can keep an already moving grain rebounding; bulk transport vanishes here; capacity load M ~ Theta - Theta_t^Rb (their Eq. 29) (5.1.4) | this is what the Shields curve records, about 0.05 for gravel in their reading |
| Impact entrainment threshold Theta_t^ImE | above it, impacts alone resupply the moving layer and transport is continuous; between Rb and ImE transport is intermittent (5.1.5) | Theta_t^ImE about (1.5 to 2) Theta_t^Rb (4.2.2 and 5.1.7; "very roughly", from Carneiro 2015, Martin and Kok 2018, Gonzalez 2017) |

Numbers that bear on the width of the transition:

- Paintal (1971), as reported by Paehtz et al. (Sect. 1, ms. p. 3; Sect. 4.2.3, ms. p. 40): for weak flow over
  gravel, Q* ~ Theta^16, changing to Q* ~ Theta^2.5 above a transition point (Theta, Q*) about (0.05, 0.007).
  Q* > 0 was measured even at Theta about 0.007, which is 0.14 of the nominal threshold; the weakest flows
  needed tens of hours of measurement. SECONDARY for Paintal himself: Paintal (1971, J. Hydraul. Res.) was
  not read here, so the exponent 16 and the point (0.05, 0.007) are UNVERIFIED against the primary source.
- Dey and Ali (2019, their Fig. 5) and Shih and Diplas (2019, Fig. 8b), as reported by Paehtz et al.
  (ms. p. 40): the power-16 range splits in two, a milder power law for Theta below about 0.04 and a steeper
  one for 0.04 to 0.05, with a jump of Q* by about an order of magnitude at Theta about 0.04. SECONDARY,
  UNVERIFIED against those papers.
- For turbulent fluvial bed load, Theta_t^In << Theta_t^Rb (5.1.6): transport "can be initiated much below
  the Shields curve by occasional turbulent fluctuation events. However, whenever this happens, transport
  will very rapidly stop again. This is, indeed, the typical situation for gravel-bed rivers".
- Standard capacity laws hold only for Theta >= Theta_t^ImE, about 1.5 to 2 times the rebound threshold
  (5.1.7). Read against the brief: the range from far below the nominal threshold up to 1.5 to 2 times it is
  the transition zone in which a law of the form (Theta - Theta_t)^n is not expected to hold for the
  long-time mean flux.
- Field against flume (5.1.7): the initiation threshold falls as the boundary layer (flow depth) grows,
  because larger eddies exist; the rebound and impact thresholds and the capacity law are set by the mean
  flow and "should therefore be similar in laboratory and field".

Turbulence and impulse, as reviewed (Sect. 3.1 to 3.2, ms. pp. 15 to 18): Diplas et al. (2008) found that
force magnitude alone does not decide entrainment; the product of force above critical and its duration must
exceed a critical impulse (their Eq. 2), and their data follow F_D/F_Dmin = (T_D/T_Dmax)^-1 (their Fig. 4).
Valyrakis et al. (2010) derived the critical impulse for rolling out of a pocket (their Eqs. 3 and 4); it
diverges as the force approaches the critical force. Valyrakis et al. (2013) gave an energy criterion (Eqs. 7
to 9); the work to roll out is of order 0.1 of the work to hop one diameter. None of these passages gives a
coefficient of variation of bed stress. SECONDARY for Diplas and Valyrakis.

### F3. Paehtz et al. (2026), J. Fluid Mech. 1041, A38 (arXiv:2404.07689v5): the published test of Deal's law

Access: READ in arXiv v5 (Table 1 and Sects. 3.1.2, 4.2). Authors: Paehtz, Chen, Xie, Monthiller, Maurin,
Tholen, Lin, Ho, Hu, He, Duran. Deal is not an author. What this paper reports about Deal et al. (2023) is
SECONDARY for Deal and is repeated in F4 with that mark.

- Their statement of Deal's law (Fig. 8 caption): Q*_D23 = 12 (Theta_D23 C*/mu* - 0.05)^(3/2), with
  Theta_D23 = tau_b / (rho_p g~ d_o), d_o the volume-equivalent sphere diameter, C* the sphere-normalized
  effective drag coefficient, mu* = (mu_s - tan alpha)/(mu_o - tan alpha), mu_o = tan 24 degrees.
- Deal's materials as tabulated by Paehtz et al. (Table 1; S_f = Corey shape factor, C_D, mu_s, range of
  Theta, bed slope tan alpha):

  | Material | S_f | C_D | mu_s | Theta | tan alpha | b/h |
  |---|---|---|---|---|---|---|
  | spheres | 1 | 0.43 | 0.46 | 0.056 to 0.22 | 0.03 to 0.13 | 0.09 to 0.16 |
  | ellipsoids | 0.83 | 0.60 | 0.60 | 0.071 to 0.16 | 0.03 to 0.09 | 0.10 to 0.14 |
  | chips | 0.51 | 0.39 | 0.65 | 0.092 to 0.21 | 0.04 to 0.08 | 0.10 to 0.13 |
  | gravel | 0.68 | 0.54 | 0.78 | 0.086 to 0.26 | 0.04 to 0.11 | 0.10 to 0.15 |
  | prisms | 0.88 | 0.79 | 0.86 | 0.071 to 0.14 | 0.03 to 0.06 | 0.09 to 0.12 |

  (C_D here is Paehtz et al.'s effective drag coefficient, their Eq. 3.5, and may differ from the C_D that
  Deal et al. tabulate.)
- Range of Deal's shape factor in Deal's own runs: C*/mu* = 0.84 to 1.05 (Sect. 4.2). So in Deal's own data
  shape moves the effective threshold by about -5 % to +19 % (1/1.05 to 1/0.84 of 0.05, my arithmetic).
- Their test (Sect. 4.2, Fig. 8): on independent data Deal's correction increases scatter, with a maximum
  scatter of about a factor of 3 at corrected Shields number about 0.14, driven by a data set with
  C*/mu* = 0.69. Their reason: with a constant bed friction coefficient, a higher drag coefficient is offset
  by a lower fluid-particle velocity difference, so drag should not enter the Shields correction.
- Their own threshold (Eq. 3.4): Theta_t = c_t r_b (mu_s - s/(s-1) tan alpha - chi*)/C_D, with c_t = 0.032;
  for spheres mu_s about 0.46, C_D about 0.43, Theta_t about 0.05. This is a rebound threshold, linear in the
  friction coefficient and inverse in the drag coefficient. (The factors r_b and chi* are defined in parts
  of the paper not read in detail here.)
- Their model explains "almost all the compiled data within a factor of only 1.3" (abstract).

### F4. Deal, Venditti, Benavides, Bradley, Zhang, Kamrin and Perron (2023), Nature 613, 298 to 302, doi 10.1038/s41586-022-05564-6

Access (so far): PAYWALLED at nature.com (redirect to login). The MIT repository copy
(dspace.mit.edu/handle/1721.1/148153, file grain_shape_eartharxiv.pdf) returned HTTP 429 twice; ResearchGate
403; Europe PMC lists it as not open access. Abstract read through the EGU23-12076 abstract and the MIT news
story. Everything below is therefore SECONDARY unless a later entry in this report says the paper was read;
it comes from two papers that restate the law: Zhang, Deal, Perron, Venditti, Benavides, Rushlow and Kamrin
(2025), which shares five authors with it (F5), and Paehtz et al. (2026) (F3).

- What was measured (MIT news; Zhang et al. 2025 Sect. 3.1): steady-state bed-load flux in a narrow inclined
  flume fed with water and sediment until the flux equaled the feed; bed slope and depth measured; high-speed
  camera; flux averaged over at least 30 s. Flume 10.2 mm wide, about two to three grain diameters. Drag from
  settling tests of single grains in still water; friction from the angle of repose of a poured pile.
- Materials: glass spheres, ellipsoids, glass chips, rectangular prisms, natural river gravel (five shapes).
  Natural gravel: volume-equivalent diameter 4.1 mm, bounding box 5.8 by 4.4 by 3.3 mm, Corey shape factor
  0.67, density 2471 kg/m3, settling velocity 0.286 m/s against 0.436 m/s for the equivalent sphere, so
  C_Dsettle = 0.67 and C_o = 0.42; angle of repose 38.0 +/- 0.8 degrees (Zhang et al. 2025, Sect. 2.3, who
  say the methods are those of Deal et al. 2023). The other four materials' sizes: not read.
- How shape enters (Zhang et al. 2025, Eqs. 1 to 5):
  - q* = q_s / (d_p sqrt(((rho_s - rho_f)/rho_f) g d_p)), tau* = tau_b / ((rho_s - rho_f) g d_p), with d_p
    the volume-equivalent sphere diameter.
  - Drag: C* = C_D / C_o = C_Dsettle S_f / C_o, with S_f the Corey shape factor (short axis over the square
    root of the product of the other two) and C_o the drag coefficient of the volume-equivalent sphere.
  - Friction: mu* = (mu_s - S) / (mu_o - S), with mu_s the bulk friction coefficient (tangent of the angle of
    repose), mu_o that of spheres (tan 24 degrees according to Paehtz et al. 2026), S the bed slope.
  - Transport law: q* = alpha_o ( (C*/mu*) tau* - tau*_co )^(3/2), with alpha_o and tau*_co "the transport
    coefficient and threshold of motion for idealized" spheres.
  - Constants: alpha_o = 12 and tau*_co = 0.05 according to Paehtz et al. (2026, Fig. 8 caption). UNVERIFIED
    in Deal et al. (2023) itself, with any uncertainties they give.
- Consequence for the threshold: in this law the critical Shields stress of a shaped grain is
  tau*_c = tau*_co mu*/C*. Friction raises it in proportion, drag lowers it in inverse proportion. For the
  natural gravel above, from the numbers quoted: C* = 0.67 x 0.67 / 0.42 = 1.07 (my arithmetic), and
  mu* at zero slope = tan 38 / tan 24 = 1.75 (my arithmetic), so C*/mu* about 0.61 at zero slope. This does
  NOT agree with the range C*/mu* = 0.84 to 1.05 that Paehtz et al. (2026) quote for Deal's runs; the
  difference may come from the slope term S (0.03 to 0.13 in those runs), from a different mu_o, or from my
  misreading. It is flagged as unresolved, and the per-material C*, mu* must be taken from Deal's own table.
- Size of the shape effect: "a five-fold variation of the sediment flux in well-controlled lab experiments"
  (Zhang et al. 2025, Introduction). The Nature abstract (via the MIT record) says shape changes transport
  rates by an amount comparable to the scatter in many transport data sets.
- Near the threshold: the law is a strict-threshold 3/2 power law, zero below tau*_c. The lowest Shields
  numbers in Deal's runs are 0.056 (spheres) to 0.092 (chips) (Paehtz et al. 2026, Table 1), so the data do
  not sample the region below the threshold and the paper gives no information on sub-threshold transport.
- Limits for a river: bed slopes 0.03 to 0.13, width-to-depth ratio about 0.1, sidewall correction factor of
  about 3 on the bed stress (3.3 +/- 0.2 from the velocity profile for spheres; 2.7 +/- 1.4 for spheres and
  2.1 +/- 1.6 for gravel from the Darcy-Weisbach procedure; Zhang et al. 2025, Sect. 3.1). A Nature
  correction of November 2023 (s41586-023-06853-4, reported by a search summary, not read) notes the
  width-to-depth ratio of about 0.1 against more than 1 in rivers.

### F5. Zhang, Deal, Perron, Venditti, Benavides, Rushlow and Kamrin (2025), JGR Earth Surface 130(5), doi 10.1029/2024JF007937

Access: READ (ETH Research Collection open copy). "Discrete Simulations of Fluid-Driven Transport of
Naturally Shaped Sediment Particles". This is later work by Deal and coauthors.

- Coupled discrete-element and lattice-Boltzmann simulations of CT-scanned natural gravel (the gravel of the
  2023 flume runs), built as multi-sphere particles; d_p = 3.9 mm; simulated angle of repose
  37.0 +/- 0.9 degrees against 38.0 +/- 0.8 measured (Sect. 2.3).
- They vary the drag coefficient alone (C* = 1.41, 1.55, 1.92, Fig. 7 caption), which a flume cannot do, in
  the narrow flume (W = 10.5 mm, 2.7 d_p) and in a wide wall-free domain. Result (Sect. 4.2): Eq. 5 above
  "still works" and collapses spheres and gravel from both geometries. This is the group's answer to the
  narrow-flume objection; Paehtz et al. (2026) reach the opposite conclusion on independent data (F3).
- Bearing on the threshold: "decreases the hydrodynamic force, leading to a higher threshold of motion and
  lower transport rate" (Sect. 3.1, on lower drag). Low transport is "highly intermittent"; points whose
  relative standard deviation of flux is >= 0.5 were excluded from the averages (Sect. 3.1). So this paper
  too does not resolve the sub-threshold tail.

### F6. Houssais, Ortiz, Durian and Jerolmack (2016), "Rheology of sediment transported by a laminar flow", Phys. Rev. E (arXiv:1509.08395v1)

Access: READ in arXiv v1 (abstract, Eq. 3, Sect. III end, Sect. IV by keyword). Fetched while looking for
Houssais and Jerolmack (2017); it is the companion data paper of F1.

- Rheology (their Eq. 3, after Boyer et al. 2011): mu(I_v) = mu_s + (mu_d - mu_s)/(I_0/I_v + 1)
  + I_v + (5/2) Phi_c I_v^(1/2), with I_0 = 0.005, mu_s = 0.32, mu_d = 0.7, Phi_c = 0.585.
- All runs collapse on this curve for 1e-5 <= I_v <= 1. For I_v < 1e-5 the friction coefficient "decays
  continuously below mu_s with decreasing I_v" with no saturation: creep at stress ratios below the static
  yield value, which the local rheology cannot describe.
- Critical Shields number in this analysis: collapse is "reasonably good" for 0.03 <= tau*_c <= 0.05; they
  use 0.04 (Sect. III). Compare 0.1 quoted in F1 for the same apparatus: the value depends on the method by
  a factor of 2 to 3 even for one bed of spheres in laminar flow.

Houssais and Jerolmack (2017), "Toward a unifying constitutive relation for sediment transport across
environments", Geomorphology 277, 251 to 264: NOT READ (no open copy found in this session; the arXiv number
tried, 1509.08395, is the 2016 paper above). Its existence and title are from the reference list of Paehtz
et al. (2020). UNVERIFIED for content.

### F7. Lamb, Dietrich and Venditti (2008), JGR 113, F02008, doi 10.1029/2007JF000831, and the Wiberg and Smith (1987) force balance as they restate it

Access: READ (author copy, lamb.caltech.edu/documents/19599/Lamb_et_al_JGR_2008.pdf), pp. 3 to 14.
Wiberg and Smith (1987, Water Resources Research 23(8), 1471 to 1480) itself: PAYWALLED (Wiley returned a
login page). The force balance below is therefore Wiberg and Smith AS RESTATED by Lamb et al., who write that
their Eq. 9 "is identical to the formula derived by Wiberg and Smith [1987a] except for the term in the
brackets" (grain emergence). SECONDARY for Wiberg and Smith.

Slope regression (Eq. 3, Fig. 1, p. 3):

    tau*_c = 0.15 S^0.25,   r^2 = 0.41

Flume and field data together, Re_p > 100, slopes about 1e-3 to 1e-1 ("an obvious lack of data for S < 1e-3
and S > 1e-1"). "much of the data does not fall within 0.03 < tau*_c < 0.06". An r^2 of 0.41 means 59 % of
the variance in log tau*_c is left unexplained by slope; they attribute the scatter to "differences in
friction angles, drag from channel walls and morphologic structures on the bed, sediment shapes, and size
distributions" and to the criterion used for incipient motion (par. 13). The scatter is not given as a
number; it would have to be read off Fig. 1.

Force balance (Eqs. 4 and 9, p. 4), grain about to move when
F_D + (F_G - F_B) sin(beta) = [(F_G - F_B) cos(beta) - F_L] tan(phi_0), which gives

    tau*_cg = (2/C_D) (u*^2 / <u^2>) cos(beta) [ (tan phi_0 - tan beta) / (1 + (F_L/F_D) tan phi_0) ]
              x [ V_p/(A_xs D) (1/r) (rho_s/rho - V_ps/V_p) ]

phi_0 friction (pocket) angle, beta bed slope angle, <u^2> the squared velocity averaged over the exposed
cross-section A_xs, r the submerged specific density. Values used: F_L/F_D = 0.85, C_D = 0.9, r = 1.65,
phi_0 = 60 degrees for D = k_s (par. 48).

Friction angle against relative size (Eq. 24, p. 13; from Wiberg and Smith fitting Miller and Byrne 1966):

    phi_0 = arccos[ (D/k_s + z*) / (D/k_s + 1) ],   k_s = D50

with z* of magnitude 0.02 "for natural sand". The sign of z* did not survive the text extraction (minus signs
are dropped throughout the extracted text); I recall -0.02 from Wiberg and Smith but that is UNVERIFIED. The
sign changes phi_0 at D = k_s by about 1.4 degrees (60.7 against 59.3).

Other friction angles quoted (par. 57): phi_0 about 52 degrees for D/k_s = 1 on gravel beds (Buffington et
al. 1992; Johnston et al. 1998); friction angles "can vary substantially for the same value of D/k_s due to
variable pocket geometries [Kirchner et al., 1990]"; the slope data are "consistent with friction angles
ranging from about 60 to 70 degrees".

Sensitivity (MY ARITHMETIC on the friction factor f = tan(phi_0)/(1 + 0.85 tan(phi_0)) of Eq. 9 at zero
slope; not numbers printed in either paper):

| phi_0 (degrees) | f | change of tau*_c per degree |
|---|---|---|
| 30 | 0.387 | 2.7 % |
| 40 | 0.490 | 2.1 % |
| 52 | 0.613 | 1.7 % |
| 60 | 0.701 | 1.6 % |
| 70 | 0.824 | 1.6 % |

So a 10 degree spread in pocket angle about 52 to 60 degrees is a spread of about 16 to 17 % in tau*_c from
the friction term alone; 52 to 70 degrees is a factor of 1.34. The lift term caps the effect: without lift
the factor would be tan(phi_0), 3.5 % per degree at 60 degrees.

Relative size or protrusion through Eq. 24 (MY ARITHMETIC, z* = -0.02): D/k_s = 0.25, 0.5, 1, 2, 4 give
phi_0 = 79, 71, 61, 49, 37 degrees and friction factors 1.36, 1.19, 1.00, 0.82, 0.65 times the D = k_s value.
This is the friction term only. In the full Wiberg and Smith model a larger D/k_s also puts the grain
higher into the velocity profile (larger <u^2>/u*^2), so tau*_c falls faster than this with D/k_s; the full
curve (their Fig. on tau*_cr against D/k_s) was NOT read. Lamb et al. (par. 58) state the net result: the
dimensional critical stress for different sizes on one bed varies by "typically less than a factor of three".

Turbulence (Sect. 4.7, Eqs. 21 to 23, Fig. 5, p. 9 to 11):

- Peak near-bed turbulence intensity sigma_u,max/u* is 2.2 to 2.8 over smooth beds and for deep flow, and
  falls as relative roughness k_s/h grows.
- Fit: sigma_u,max/u* = a_2 [5.62 log10(h/k_s) + 4], a_2 = 0.2; "peak turbulent fluctuations are typically
  20 % of the depth-averaged velocity".
- In their model the entrainment velocity is mean plus sigma_u,max. Deep, low-slope flow therefore has
  stronger relative fluctuations than a steep flume flow. For a lowland gravel river (h/k_s of order 10 to
  100) the fit gives sigma_u,max/u* about 1.9 to 3.0 (my arithmetic from Eq. 23).

Morphologic drag (par. 61 to 62, Fig. 10): the model fits the data with morphologic drag between 0 and 60 %
of the total stress; Parker et al. (2007) are quoted for 21 % to 57 % in bankfull gravel rivers. Because
tau*_cT scales as 1/(1 - tau_m/tau_T), this is a factor of 1 to 2.5 on the apparent critical Shields stress
(my arithmetic). Fitted curves (Eq. 25): tau*_cT = exp(P4 X^4 + P3 X^3 + P2 X^2 + P1 X + P0),
X = 0.407 ln(142 S), valid 1e-4 < S < 0.5; the P coefficients are printed for 0, 40 and 60 % morphologic
drag but their signs were lost in extraction, so they are NOT copied here.

### F8. Prancevic and Lamb (2015), "Particle friction angles in steep mountain channels", JGR Earth Surface 120, doi 10.1002/2014JF003286

Access: READ (author copy, lamb.caltech.edu/documents/19651/Prancevic_Lamb_JGR_2015a.pdf): abstract, Sect. 1
to 2, Tables 1 and 2, Sect. 4.1 to 4.3.

- Measured: the least force needed to pull single grains (pebbles to boulders) out of the bed with a
  handheld force gauge, and the grain weight, at eight California sites, bed angles 0.5 to 23 degrees,
  widths 2 to 16 m, 29 to 46 grains per site.
- Result (abstract): friction angles in natural streams "average 68 degrees and are 16 degrees larger than
  those typically measured in laboratory experiments", attributed to interlocking and burial; no systematic
  change of the mean with bed slope; grains in steps "twice as stable as grains outside of steps".
- Spread WITHIN one site (Table 2): mean normalized friction angle 65.4 to 71.4 degrees across the eight
  sites; standard deviation at a site 11.7 to 14.5 degrees; tenth-percentile friction angle 44.1 to 58.5
  degrees. "the standard deviation observed at any given site is much higher than the range of average
  values when comparing between sites" (Sect. 4.2). This is the most direct field number in this report for
  the grain-to-grain spread of resistance: about 13 degrees, with the easiest tenth of grains 12 to 21
  degrees below the mean.
- Relative size (their Eq. 2 and Table 1): phi/phi_D50 = (D/D50)^(-beta), with literature ranges
  phi_D50 = 46 to 66 degrees and beta = 0.21 to 0.46 for natural grains; their own sites beta = 0.014 +/-
  0.032 for slopes below 5 degrees and 0.180 +/- 0.032 above. (Minus signs are lost in the extracted table;
  the text says large grains are less stable in earlier work, and that in their data larger grains are
  "disproportionately more stable than predicted by existing models".)
- Shape and protrusion as predictors, for single grains in the field (Sect. 4.1): correlation of friction
  angle with protrusion p/D, R^2 = 0.05; with Corey shape factor, R^2 = 0.006. In natural interlocked beds
  neither shape nor protrusion predicts the resistance of an individual grain; burial and interlocking
  dominate.
- Force balance used (their Eq. 4, after Lamb et al. 2008):
  tau*_c = [1/(1 - tau_F/tau_b)] (2/(C_D delta)) (u*^2/<u^2>) (tan(phi) cos(theta) - sin(theta)) /
  (1 + (F_L/F_D) tan(phi)), with C_D = 0.9 and 0 <= F_L/F_D <= 1 considered.
- Hiding exponent quoted (Sect. 5): tau_c proportional to (D/D50)^(1 - gamma) form with "gamma = 0.79 +/-
  0.16 (standard deviation)" from earlier compilations (the defining equation was only partly read; treat
  the form as UNVERIFIED and the number as read).

Table 1 of this paper also gives the tilt-table values of earlier work, which stand in for sources not read
here (SECONDARY for those sources):

| Study, sediment | phi_D50 (degrees) | beta |
|---|---|---|
| Miller and Byrne (1966), natural sand | 57.3 | 0.30 |
| Miller and Byrne (1966), glass spheres, poorly sorted | 45.7 | 0.32 |
| Miller and Byrne (1966), glass spheres, well sorted | 44.9 | 0.44 |
| Li and Komar (1986), crushed basalt (angular) | 51.3 | 0.33 |
| Li and Komar (1986), spheres | 20.4 | 0.75 |
| Li and Komar (1986), ellipsoidal natural grains | 31.9 | 0.36 |
| Kirchner et al. (1990), natural, water worked | 55.2 | 0.31 |
| Kirchner et al. (1990), natural, unworked | 66.1 | 0.46 |
| Buffington et al. (1992), five natural surfaces | 46 to 60 | 0.21 to 0.28 |
| Johnston et al. (1998), four rivers | 49.1 to 61.9 | 0.14 to 0.45 |

Li and Komar's three materials differ only in shape and angularity: 20 degrees (spheres), 32 degrees
(ellipsoidal natural pebbles), 51 degrees (crushed angular basalt) for a grain on a bed of its own size.

### F9. Celik, Diplas, Dancey and Valyrakis (2010), "Impulse and particle dislodgement under turbulent flow conditions", Physics of Fluids 22, 046601

Access: READ (Virginia Tech repository copy, vtechworks.lib.vt.edu/bitstream/10919/24392/1/1.3385433.pdf):
abstract, Sect. II to IV A, Tables I and II.

- Setup: one fully exposed Teflon sphere, d = 12.7 mm, resting on densely packed spheres of the same size;
  bed slope 0.25 %; laser Doppler velocity one diameter upstream; particle motion by photodetector; eight
  uniform flows, each run about 120 min to get a stable entrainment frequency.
- Table I: Shields stress tau* = 0.008 to 0.011 (a fully exposed light sphere, so far below 0.05);
  Re* = 364 to 424; entrainment frequency f_E = 0.14 to 6.93 per minute; near-bed turbulence intensity
  u_rms/u_mean = 0.26 to 0.27 in all runs.
- Steepness below threshold (Sect. IV A): "a 14 % increase in Re* (about 35 % increase in bed shear stress)
  is accompanied by a nearly 50-fold increase in f_E", which they say agrees qualitatively with Paintal
  (1971) and Helland-Hansen et al. (1974). As a local power law that is f_E ~ tau^13
  (ln 50 / ln 1.35, my arithmetic), the same order as Paintal's 16.
- Impulse statistics (Table II): impulses (<u^2> T over excursions above the critical u^2) are log-normal;
  coefficient of variation of impulse (they call it impulse intensity) delta = 0.84 to 1.01 across runs.
- Turbulence intensity hardly changes between runs while entrainment changes 50-fold: they warn against
  threshold models that rest on local turbulence intensity alone.
- For bed stress: with drag ~ u^2, a velocity intensity of 0.26 to 0.27 gives a coefficient of variation of
  the instantaneous drag on the grain of about 0.5 to 0.55 to first order (2 x intensity, MY ARITHMETIC, not
  a number in the paper).

Diplas, Dancey, Celik, Valyrakis, Greer and Akar (2008), Science 322, 717 to 720: NOT READ (paywalled; not
attempted beyond the review). SECONDARY via Paehtz et al. (2020, Sect. 3.2.1 and Fig. 4), see F2: constant
critical impulse, required force inversely proportional to duration.

Valyrakis, Diplas, Dancey, Greer and Celik (2010), Water Resources Research 46, W04530 ("Role of
instantaneous force magnitude and duration on particle entrainment"; title from recall, UNVERIFIED): NOT
READ. Wiley returned a login page; the Southampton eprint URL returned HTML, not a PDF. SECONDARY via
Paehtz et al. (2020, Eqs. 3 to 6), see F2.

### F10. Cassel, Lave, Recking, Malavoi and Piegay (2021), "Bedload transport in rivers, size matters but so does shape", Scientific Reports 11:508

Access: READ (open access PDF, nature.com/articles/s41598-020-79930-7.pdf): abstract, results, discussion
Eqs. 2 to 8, Table 1.

- Measured: travel speeds, travel distances and resting times of molded artificial pebbles with radio tags
  in an annular flume, mixed with about 65 kg of natural limestone pebbles (mean diameter about 5 cm);
  four shapes of equal volume (49.3 cm3) by four densities; constant hydraulic conditions. This is a
  transport experiment at one flow, NOT a measurement of critical stress.
- Shapes (Table 1; axes in mm; Sneed and Folk sphericity Psi_P = (S^2/(L I))^(1/3)): sphere 45.5 x 45.5 x
  45.5, Psi 1; compact blade 68.1 x 46 x 30, Psi 0.66; disc 65 x 63 x 23, Psi 0.51; elongated blade
  97.2 x 46.1 x 21, Psi 0.46.
- Results: spread of mean virtual velocity with shape about 100 %, with density about 30 %; discs 0.14 to
  0.17 m/s and elongated blades 0.19 to 0.21 m/s whatever the density; fraction of time at rest about 50 %
  for spheres, >= 85 % for elongated blades; travel distance against Psi_P, R^2 = 0.94 (abstract).
- Their pivoting argument after Komar and Li (1986) (Eqs. 3 to 6):
  tau*_c = (Psi_ref/Psi_P)^2 tau*_c,ref, the factor 1/Psi_P^2 standing "more or less" for tan(phi) of Komar
  and Li. For their shapes this predicts tau*_c of 2.3 (compact blade), 3.8 (disc) and 4.7 (elongated blade)
  times that of the sphere (MY ARITHMETIC from 1/Psi^2). The exponent 2 is a scaling argument checked
  against travel velocity (their Fig. 5), not fitted to threshold measurements, and the bed was the flat
  flume floor with resting pebbles ("a low roughness bed surface"). They used tau*_c = 0.036 for the mean
  gravel in the Wilcock and Crowe (2003) similarity function.
- Background number (Introduction): thresholds for motion in rivers of similar size and form vary "up to
  tenfold around the mean empirical Shields curve" (their refs. 30 to 32, not read).
- Direction of the shape effect on a rough bed is not settled: they note Demir and Walsh found flat shapes
  favored where D < K.

### F11. Komar and Li (1986), Sedimentology 33, 425 to 436; Li and Komar (1986), Sedimentology 33, 413 to 423

Access: NOT READ (Wiley, paywalled; not found open). SECONDARY, from three papers read here.

- Pivoting-angle relation (Powell 1998, Progress in Physical Geography 22, p. 8 to 9, Eq. 4, who attributes
  the form to Miller and Byrne 1966): Phi = e (D_i/D50)^(-f); Komar and Li (1986) found 20 <= e <= 64 and
  0.32 <= f <= 0.75, "the effects of particle shape, angularity, bed structure and the manner in which a
  particle moves from the pocket". "pivoting angles increase as relative particle size, roundness and
  sphericity decrease."
- Li and Komar's tilt-table values as tabulated by Prancevic and Lamb (2015, Table 1), see F8: spheres
  e = 20.4, f = 0.75; ellipsoidal natural grains e = 31.9, f = 0.36; crushed (angular) basalt e = 51.3,
  f = 0.33. The value e = 64 at the top of Powell's range is not in that table; I recall it as their
  imbricated-pebble case but that is UNVERIFIED.
- Size of the effect (MY ARITHMETIC with the friction factor of F7, F_L/F_D = 0.85): pocket angles of
  20.4, 31.9 and 51.3 degrees give factors 0.283, 0.407 and 0.606. Ratios of critical stress: angular over
  ellipsoidal = 1.49, ellipsoidal over sphere = 1.44, angular over sphere = 2.14. With no lift (tan phi)
  the ratios are 2.01, 1.67 and 3.36.
- The same arithmetic on the field spread of F8 (mean 68 degrees, standard deviation about 13 degrees):
  55 and 81 degrees give 0.81 and 1.24 times the critical stress at 68 degrees with F_L/F_D = 0.85, so a
  coefficient of variation of roughly 0.2; with no lift, 0.58 and 2.55 times. The tenth-percentile angles
  (44.1 to 58.5 degrees) give 0.67 to 0.86 times the mean-angle stress with lift.
- Powell (1998, p. 9): pivoting angle, projection and exposure "vary widely for a given grain on a given
  bed surface" (Kirchner et al. 1990; Buffington et al. 1992), so "Particle critical shear stresses should,
  therefore, be characterized by probability distributions, rather than single values."

### F12. Cheng, Law and Lim, "Probability distribution of bed particle instability" (Advances in Water Resources; NTU repository author copy)

Access: abstract and introduction READ; body only scanned. Found while looking for Grass's numbers.

- Theory: for a flat bed of uniform grains with random exposure, the "effective shear stress" at which each
  grain moves follows a Rayleigh distribution; the probability of instability is proportional to the square
  of the bed shear stress at low transport (abstract).
- A Rayleigh distribution has a coefficient of variation of sqrt((4 - pi)/pi) = 0.52 (a property of the
  distribution, my arithmetic, not a number quoted from the paper).

Grass (1970), "Initial instability of fine bed sand", J. Hydraul. Div. ASCE 96(HY3), 619 to 632: NOT READ
(ASCE, paywalled; search found citations only). What the search results confirm: Grass treated the
distribution of critical stress of the bed grains and the distribution of instantaneous bed stress
separately, with motion where they overlap. The numbers usually attributed to him, a coefficient of variation
of instantaneous bed shear stress of about 0.4 and of grain critical stress of about 0.3, are FROM RECALL
and UNVERIFIED; I could not find them in any source read in this session.

### F4b. Deal et al. (2023): PRIMARY numbers from the authors' own data release (supersedes the secondary numbers in F4 where they differ)

Access: the Nature main text stayed out of reach (see F4), but the authors' data and code release was READ:
Harvard Dataverse, "Grain Shape Dataset (MIT 2017-2022)", four data sets (doi 10.7910/DVN/GBSC2U flume
data; 10.7910/DVN/NQ33OD Extended Data figures; 10.7910/DVN/5PYJFP main-text figures; 10.7910/DVN/31KT36
grain properties). Files read: `Deal_EDtable1.jpg` (the paper's Extended Data Table 1, as an image),
`grain_shape_effects_data_proc_adjusted_stress-1.py` (the fitting code behind Fig. 3), `mu_c_star_2022.py`,
`3_var_ARS.csv`, `grain_database_2022_new.csv`. Nothing was run.

Extended Data Table 1, the five flume materials (values as printed, +/- as printed):

| | Spheres | Faceted ellipsoids | Rounded chips | Natural gravel | Rectangular prisms |
|---|---|---|---|---|---|
| density (kg/m3) | 2558 +/- 128 | 2412 +/- 148 | 2349 +/- 59 | 2471 +/- 122 | 2392 +/- 290 |
| axes a, b, c (mm) | 4.9, 4.9, 4.9 | 6.0, 6.0, 5.0 | 8.7, 5.7, 3.6 | 5.8, 4.4, 3.3 | 4.4, 3.4, 3.4 |
| volume-equivalent diameter d_o (mm) | 4.9 | 5.0 | 5.7 | 4.1 | 3.9 |
| settling velocity w_s (mm/s) | 486 | 360 | 286 | 285 | 263 |
| equivalent-sphere settling velocity w_o (mm/s) | 499 | 478 | 500 | 436 | 413 |
| C_Dsettle | 0.43 | 0.61 | 0.64 | 0.67 | 0.93 |
| Corey shape factor S_f | 1.00 | 0.83 | 0.51 | 0.68 | 0.88 |
| C_D (= C_Dsettle S_f) | 0.43 | 0.50 | 0.33 | 0.45 | 0.81 |
| C_o | 0.41 | 0.41 | 0.41 | 0.42 | 0.43 |
| C* | 1.06 +/- 0.02 | 1.47 +/- 0.05 | 1.56 +/- 0.10 | 1.58 +/- 0.09 | 2.16 +/- 0.08 |
| angle of repose (degrees) | 24.7 +/- 0.31 | 31.0 +/- 1.54 | 33.2 +/- 1.16 | 38.0 +/- 0.78 | 40.7 +/- 0.36 |
| mu_s | 0.46 | 0.60 | 0.65 | 0.78 | 0.86 |
| mu* | 1.04 +/- 0.02 | 1.41 +/- 0.10 | 1.54 +/- 0.08 | 1.87 +/- 0.06 | 2.08 +/- 0.03 |
| C*/mu* | 1.02 +/- 0.02 | 1.05 +/- 0.08 | 1.01 +/- 0.08 | 0.84 +/- 0.06 | 1.04 +/- 0.04 |

Six further materials were characterized but not run in the flume (same table): tempered glass chips
C*/mu* = 1.52 +/- 0.06; shell fragments 1.09 +/- 0.09 (S_f = 0.27); natural gravels 2 to 5: 1.03 +/- 0.04,
1.02 +/- 0.06, 0.87 +/- 0.05, 1.03 +/- 0.07, with angles of repose 32.4 to 37.6 degrees.

Two notes on definitions, from the code. (1) `mu_c_star_2022.py` computes
C* = (w_o/w_s)^2 x S_f and mu* = (tan(phi) - tan(bed angle)) / (tan(24.736 degrees) - tan(bed angle)) with a
bed angle of 3.5 degrees for the additional materials. The printed C* (for example 1.58 for gravel) follows
that formula and is NOT equal to the printed C_D/C_o (0.45/0.42 = 1.07); the table is copied as printed
and the mismatch between the C* row and the C_D, C_o rows is left for the paper's Methods to explain. This
resolves the conflict flagged in F4: my 0.61 there used C_D/C_o and zero slope, and is wrong as an estimate
of the paper's C*/mu*. (2) mu* depends on the bed slope of each run, so a mu* for a low-slope river
(slope term negligible) is tan(phi)/tan(24.7 degrees): 1.70 for the 38 degree gravel (my arithmetic)
against 1.87 at flume slopes.

The fitted law, from the fitting code (class `Fits`, method `plot_final_new`, and the per-material fits):

    q* = alpha_o [ (C*/mu*) tau* - tau*_co ]^(3/2),   alpha_o = 11.991,   tau*_co = 0.0506

- Each material is first fitted alone with q* = c (tau* - x_c)^(3/2), exponent fixed at 3/2, x_c free
  between 0.01 and the lowest measured tau*. The collapse is then tested as
  C* tau*_c = tau*_co mu* and alpha/C*^(3/2) = alpha_o/mu*^(3/2) (plot labels in the code), that is,
  tau*_c = 0.0506 mu*/C* and alpha = 11.99 (C*/mu*)^(3/2).
- The code hard-codes these two constants; uncertainties on alpha_o and tau*_co are not in the files read
  and are UNVERIFIED. The goodness of the collapse is computed as a root-mean-square deviation in log10(q*)
  (`rmsd_final`); its value is not in the files read.

What this says about the threshold (my arithmetic from the table and the law): tau*_c = 0.0506/(C*/mu*)
gives 0.050 (spheres), 0.048 (ellipsoids), 0.050 (chips), 0.060 (natural gravel), 0.049 (prisms). Over all
eleven materials C*/mu* runs 0.84 to 1.52, so tau*_c runs 0.033 to 0.060; over the five natural gravels
alone, 0.84 to 1.03, tau*_c = 0.049 to 0.060, a spread of about +/- 10 %. The point for the brief: in Deal's
framework drag and friction largely cancel for natural gravel, and shape moves the threshold by tens of
percent, not by factors. The larger effect (the "five-fold" flux variation) is in flux at a fixed
Shields stress close to the threshold, where the 3/2 law is steep. The law itself is a strict threshold
law with nothing below tau*_c.

Later work by Deal and coauthors found (list from Deal's own web page, ericdealgeomorph.github.io, read via
fetch summary, plus F5):
- Zhang, Deal et al. (2025), JGR Earth Surface 130(5): READ, see F5.
- Benavides, Deal, Venditti, Bradley, Zhang, Kamrin and Perron (2023), "How fast or how many? Sources of
  intermittent sediment transport", Geophysical Research Letters 50, e2022GL101919: NOT READ (MIT repository
  rate-limited; Wiley blocked). Search summary only: on-off intermittency near the threshold resides in the
  speeds of grains rolling on the bed, not in the number of moving grains; time-averaged flux can be off by
  up to an order of magnitude if intermittency is ignored. UNVERIFIED.
- Benavides, Deal, Rushlow, Venditti, Zhang, Kamrin and Perron (2022), "The impact of intermittency on bed
  load sediment transport", Geophysical Research Letters 49, e2021GL096088: NOT READ. UNVERIFIED. These two
  are the papers of this group that bear directly on transport near and below the threshold and should be
  read by whoever takes this further.
- Zhang, Deal, Perron, Venditti, Benavides, Rushlow and Kamrin (2022), "Fluid-driven transport of round
  sediment particles: from discrete simulations to continuum modeling", JGR Earth Surface 127,
  e2021JF006504: NOT READ.
- No Deal-authored paper of 2024 or 2026 on sediment transport was found beyond these.

### F13. Lajeunesse, Malverti and Charru (2010), JGR 115, F04001, doi 10.1029/2009JF001628; Charru, Mouilleron and Eiff (2004), J. Fluid Mech. 519, 55 to 80

Access: Lajeunesse et al. (2010) NOT READ in the original (Wiley login page; the HAL copy insu-03605280 is
behind a bot check; the IPGP poster PDF extracted as scrambled text). Its laws are SECONDARY here, from
(a) Houssais and Lajeunesse (2012, JGR 117, F04015, par. 9, Eqs. 8 to 10), read in the copy bound into
M. Houssais's thesis (ipgp.fr/~houssais/public/files/TheseHoussais.pdf), Lajeunesse being a coauthor;
(b) the thesis text itself (Sect. 2 and 4, in French); (c) the Wiley abstract via a search summary.
Charru et al. (2004) NOT READ; SECONDARY via Seizilles, Lajeunesse, Devauchelle and Bak (2014, Physics of
Fluids, "Cross-stream diffusion in bedload transport", author copy at ipgp.fr/~devauchelle), Sect. II.

Lajeunesse et al. (2010): quartz grains in a small tilted flume, steady uniform turbulent flow over a flat
bed, high-speed imaging of single grains (grain sizes 1.15, 2.2 and 5.5 mm according to the thesis figure
captions; one series at H/D = 8, S = 0.0087).

    q_s = dv n V                                  (flux = grain volume x surface density of movers x velocity)
    n / sigma = a (theta - theta_c),      a = 4.6 +/- 0.2,   sigma = 1/D^2
    (V - V_c)/V_s = b (theta^(1/2) - theta_c^(1/2)),   b = 4.4 +/- 0.2,   V_c/V_s = 0.11 +/- 0.03,
    V_s = sqrt(R g D)

so that, with dv = (pi/6) D^3,

    q* = (pi/6) a (theta - theta_c) [ b (theta^(1/2) - theta_c^(1/2)) + V_c/V_s ]     (assembled by me from
                                                                                      the three relations)

- Form near the threshold: the mean velocity keeps "a finite nonzero value at threshold"; the number of
  movers goes to zero linearly. The flux near the threshold is therefore LINEAR in the excess Shields
  stress, q* about 0.265 (theta - theta_c) to leading order (0.524 x 4.6 x 0.11, my arithmetic), and bends
  towards the 3/2 power only when b (sqrt(theta) - sqrt(theta_c)) exceeds 0.11, that is, above about
  theta/theta_c = 1.24 for theta_c = 0.05 (my arithmetic). A law of exponent 3/2 from the threshold up
  under-predicts the slope right at the threshold; neither form gives anything below it.
- Erosion-deposition model behind it (thesis Eqs. 2.39 to 2.47): erosion rate proportional to
  (theta - theta_c), deposition rate n V_s/D (flight time proportional to D/V_s), steady state
  n_sat proportional to (c_e/c_d)(theta - theta_c), with c_e/c_d = 12.2 +/- 0.5 in the thesis's
  normalization. Out of equilibrium the flux relaxes over a deposition length; this is the model's main
  use (bedforms).
- The values of theta_c found for each grain size and slope were NOT read.
- Houssais and Lajeunesse (2012) and the thesis: the same two laws hold for a bimodal bed (their fit
  V* = (5.1 +/- 0.5)(sqrt(theta) - sqrt(theta_c)) + (0.11 +/- 0.02)) if theta_c of each size depends on
  the surface fraction of small grains: the whole effect of the mixture goes into the threshold.

Charru et al. (2004), viscous (laminar) case, as restated by Seizilles et al. (2014, Eqs. 8 to 14):
entrainment rate ~ (V_s/d^3)(theta - theta_t), settling rate ~ n V_s/d, so n ~ (theta - theta_t)/d^2 and

    q_x = alpha V_s theta_t (theta - theta_t) / d^2,   fitted alpha = 0.025, theta_t = 0.125 (Seizilles Fig. 2)

again linear in excess Shields stress; "linear extrapolation of our data yields a threshold Shields stress of
about 0.12". Paehtz et al. (2020, Sect. 2.1) quote about 0.12 for the viscous yield threshold of spheres
from Charru et al. (2004) and others. The slow rise of the threshold as the bed compacts under shear in
Charru's experiments is from recall and UNVERIFIED.

## What the sources give for the brief's four questions

Functional forms (all written out with constants in the blocks above):

| Form | Constants | Data range | Source and status |
|---|---|---|---|
| q* = alpha_o [(C*/mu*) tau* - tau*_co]^(3/2) | alpha_o = 11.991, tau*_co = 0.0506 | tau* 0.056 to 0.26; slopes 0.03 to 0.13; 4 to 6 mm grains; flume 10 mm wide | Deal et al. (2023); constants read in the authors' code, F4b |
| q* = (pi/6) a (theta - theta_c)[b(sqrt(theta) - sqrt(theta_c)) + V_c/V_s] | a = 4.6, b = 4.4, V_c/V_s = 0.11 | quartz 1.15 to 5.5 mm, turbulent, small flume | Lajeunesse et al. (2010), SECONDARY, F13 |
| q_x = alpha V_s theta_t (theta - theta_t)/d^2 | alpha = 0.025, theta_t = 0.125 | laminar | Seizilles et al. (2014) after Charru et al. (2004), F13 |
| Q/V_p = a tau* (tau* - tau*_c) | a = 0.91 +/- 0.13 1/s, tau*_c = 0.1 | laminar, tau* 0.04 to 0.45 | Houssais et al. (2015), READ, F1 |
| Q* ~ Theta^16 below, Q* ~ Theta^2.5 above (Theta, Q*) = (0.05, 0.007) | as given | gravel flume, Theta down to 0.007 | Paintal (1971) via Paehtz et al. (2020), SECONDARY, F2 |
| entrainment frequency ~ tau^13 (50-fold for +35 % stress) | derived from Table I | single exposed sphere, tau* 0.008 to 0.011 | Celik et al. (2010), READ; exponent is my arithmetic, F9 |
| tau*_c = 0.15 S^0.25 | r^2 = 0.41 | S 1e-3 to 1e-1, flume and field | Lamb et al. (2008) Eq. 3, READ, F7 |

None of the grain-physics transport laws read here (Deal, Lajeunesse, Charru, Houssais) is nonzero below
its threshold. The only quantitative statements about transport below the nominal threshold in turbulent
flow over gravel are Paintal's steep power law (exponent 16, traced down to 0.14 of the threshold) and
Celik's entrainment frequency for one grain (local exponent about 13); both say the same thing, a power
law of order 13 to 16 in stress below the threshold. In log terms that is a decade of flux for each 15 to
19 % of stress (10^(1/16) = 1.155, 10^(1/13) = 1.19, my arithmetic). That is the nearest thing in this
reading to a data-based width of the transition, and it comes from a secondary citation for Paintal.

Width of the transition, in three independent views:

1. Flux against stress below the threshold: exponent 13 to 16 (above).
2. Upper side: capacity laws of the (Theta - Theta_t)^n kind are expected to hold only above about 1.5 to 2
   times the cessation threshold (Paehtz et al. 2020, Sect. 5.1.7); Lajeunesse's law is linear, not 3/2,
   up to about 1.24 times the threshold (my arithmetic, F13); Houssais et al. (2015) find creep negligible
   in the flux above 2 tau*_c.
3. Spread of grain resistance and of forcing: grain-to-grain friction angle standard deviation 12 to 15
   degrees in the field (Prancevic and Lamb 2015), worth a coefficient of variation of about 0.2 in tau*_c
   through the force balance with lift (more without lift); near-bed velocity intensity 0.26 to 0.27
   (Celik et al. 2010), so instantaneous drag varies by about 0.5 of its mean.

Field against flume:

- Turbulence is stronger relative to u* in deep flow: sigma_u,max/u* = 0.2 [5.62 log10(h/k_s) + 4]
  (Lamb et al. 2008, Eq. 23). A flow spread thin over a valley floor (small h/k_s) has weaker relative
  fluctuations than the channel, which narrows the sub-threshold tail there.
- The initiation threshold falls with flow depth (larger eddies), while the cessation threshold and the
  capacity law should carry over from flume to field (Paehtz et al. 2020, Sect. 5.1.7).
- Field friction angles are about 16 degrees above tilt-table values and their spread within a reach
  exceeds the difference between reaches (Prancevic and Lamb 2015).
- Morphologic drag takes 0 to 60 % of total stress in the data Lamb et al. fit (21 to 57 % at bankfull in
  gravel rivers after Parker et al. 2007), a factor of up to 2.5 on the apparent critical Shields stress
  computed from total stress.
- Deal's flume was 10 mm wide with slopes of 0.03 to 0.13 and a sidewall correction of about 3 on the bed
  stress; the group's own simulations say the law survives in a wide domain (F5), and Paehtz et al. (2026)
  say the drag part of the correction fails on independent data (F3). For natural gravel both sides agree
  on the size of the effect: tens of percent on the threshold.

## Closing table: cause of variation, size of its effect on the critical Shields stress, source

"READ" = the number was read in the source named; "ARITH" = my arithmetic on numbers read; "SEC" =
secondary; "RECALL" = not found in any source this session.

| Cause of variation | Size of effect on critical Shields stress | Source | Status |
|---|---|---|---|
| Grain shape through drag and bulk friction, natural gravels | C*/mu* = 0.84 to 1.03 across five gravels, so tau*_c = 0.049 to 0.060, about +/- 10 % | Deal et al. (2023), Extended Data Table 1 and code | READ (data release); tau*_c values ARITH |
| Grain shape, all eleven materials (spheres to shell fragments and glass chips) | C*/mu* = 0.84 to 1.52, tau*_c = 0.033 to 0.060, a factor of 1.8 | same | READ; ARITH |
| Grain shape, effect on flux at fixed Shields stress | up to five-fold | Zhang, Deal et al. (2025), Introduction | READ |
| Deal's shape correction applied to independent data | scatter grows to a factor of about 3 where C*/mu* = 0.69 | Paehtz et al. (2026), Sect. 4.2 | READ |
| Shape and angularity through the pivoting angle on a bed of like grains: spheres 20.4, ellipsoidal pebbles 31.9, crushed angular basalt 51.3 degrees | factor 1.44 (pebbles over spheres), 1.49 (angular over pebbles), 2.14 overall with F_L/F_D = 0.85; 1.67, 2.01, 3.36 with no lift | Li and Komar (1986) via Prancevic and Lamb (2015) Table 1; force balance of Lamb et al. (2008) Eq. 9 | SEC; ARITH |
| Pivoting-angle coefficient over all shapes, angularity and bed structure (imbrication included) | e = 20 to 64 degrees in Phi = e (D/D50)^(-f), f = 0.32 to 0.75 | Komar and Li (1986) via Powell (1998) | SEC |
| Flatness (Sneed and Folk sphericity 1.0 to 0.46) | model tau*_c ~ 1/Psi^2: factors 2.3 to 4.7 over a sphere; measured: time at rest 50 % to >= 85 % | Cassel et al. (2021), Eqs. 4 to 6, Table 1 | READ; factors ARITH; scaling not fitted to thresholds |
| Friction (pocket) angle, sensitivity | 1.6 to 1.7 % per degree at 52 to 70 degrees, 2.7 % per degree at 30 degrees (F_L/F_D = 0.85) | Wiberg and Smith (1987) force balance as restated in Lamb et al. (2008) Eq. 9 | SEC for W and S; ARITH |
| Friction angle, grain to grain within one natural reach | standard deviation 11.7 to 14.5 degrees about means of 65 to 71 degrees; tenth percentile 44 to 58.5 degrees; coefficient of variation of tau*_c about 0.2 with lift | Prancevic and Lamb (2015), Table 2 | READ; coefficient of variation ARITH |
| Friction angle, field against laboratory | +16 degrees (68 against 52), about a factor of 1.3 | Prancevic and Lamb (2015), abstract | READ; factor ARITH |
| Grains locked in steps | "twice as stable" | Prancevic and Lamb (2015), abstract | READ |
| Relative size or protrusion D/k_s (friction term only) | D/k_s = 0.25 to 4 gives 1.36 to 0.65 times the D = k_s value; dimensional critical stress across sizes varies by less than a factor of three | Lamb et al. (2008) Eq. 24 and par. 58 | READ; first part ARITH; full W and S curve not read |
| Protrusion and Corey shape factor as predictors for single field grains | R^2 = 0.05 and 0.006 (no predictive value) | Prancevic and Lamb (2015), Sect. 4.1 | READ |
| Random exposure on a flat bed of uniform grains | Rayleigh-distributed grain critical stress, coefficient of variation 0.52 | Cheng, Law and Lim (theory) | abstract READ; coefficient of variation ARITH |
| Channel slope (through relative roughness and turbulence) | tau*_c = 0.15 S^0.25: 0.027 at S = 0.001, 0.047 at 0.01, 0.084 at 0.1; r^2 = 0.41 | Lamb et al. (2008) Eq. 3 | READ; values ARITH |
| Morphologic (form) drag | 0 to 60 % of total stress, factor 1 to 2.5 on apparent tau*_c | Lamb et al. (2008) par. 61 | READ; factor ARITH |
| Turbulence, near-bed velocity intensity | u_rms/u = 0.26 to 0.27 at the grain; sigma_u,max/u* = 2.2 to 2.8 in deep flow, lower in shallow flow | Celik et al. (2010) Table I; Lamb et al. (2008) Sect. 4.7 | READ |
| Turbulence, instantaneous force on a grain | coefficient of variation about 0.5 (2 x velocity intensity); impulse coefficient of variation 0.84 to 1.01, log-normal | Celik et al. (2010) Tables I and II | impulse READ; force ARITH |
| Turbulence, instantaneous bed shear stress and grain critical stress | coefficients of variation about 0.4 and 0.3 | attributed to Grass (1970) | RECALL, UNVERIFIED |
| Definition of threshold: initiation, cessation (rebound), impact entrainment | impact threshold about 1.5 to 2 times the cessation threshold; initiation "much below" | Paehtz et al. (2020), Sect. 4.2.2, 5.1 | READ |
| Method of measuring the threshold, one bed of spheres, laminar | 0.04 (rheology collapse, range 0.03 to 0.05) against 0.1 (flux extrapolation) | Houssais et al. (2016) and (2015) | READ |
| Whole Shields compilation, all causes | "up to tenfold" about the mean curve; usual gravel range 0.03 to 0.06 with much data outside | Cassel et al. (2021) Introduction; Lamb et al. (2008) par. 11 | READ (as their statements) |
| Sub-threshold persistence of transport | Q* > 0 down to Theta about 0.007 (0.14 of 0.05), Q* ~ Theta^16; single-grain entrainment ~ tau^13; laminar creep at 0.4 of tau*_c | Paintal (1971) via Paehtz et al. (2020); Celik et al. (2010); Houssais et al. (2015) | SEC; READ, ARITH; READ |

## Source log

Reached and read (full text or the parts named in each block):
- Houssais et al. (2015) Nat. Commun.: nature.com/articles/ncomms7527.pdf. Read.
- Houssais et al. (2016) PRE: arxiv.org/pdf/1509.08395. Read in part.
- Paehtz et al. (2020) Rev. Geophys.: arxiv.org/pdf/2002.07614v2. Read in part.
- Paehtz et al. (2026) JFM: arxiv.org/pdf/2404.07689v5. Read in part.
- Zhang, Deal et al. (2025) JGR: ETH Research Collection bitstream c656f0fa-... Read in part.
- Deal data release: dataverse.harvard.edu, dataverse `mit_grain_shape`, four DOIs listed in F4b. Seven
  small files read.
- Lamb et al. (2008) JGR: lamb.caltech.edu/documents/19599/Lamb_et_al_JGR_2008.pdf. Read in part.
- Prancevic and Lamb (2015) JGR: lamb.caltech.edu/documents/19651/Prancevic_Lamb_JGR_2015a.pdf. Read in part.
- Celik et al. (2010) Phys. Fluids: vtechworks.lib.vt.edu/bitstream/10919/24392/1/1.3385433.pdf. Read in part.
- Cassel et al. (2021) Sci. Rep.: nature.com/articles/s41598-020-79930-7.pdf. Read in part.
- Powell (1998) Prog. Phys. Geogr.: sites.warnercnr.colostate.edu/.../ChannelProcesses_Powell_1998.pdf.
  Pages 8 to 9 read.
- Cheng, Law and Lim: dr.ntu.edu.sg bitstream 28aef54d-... Abstract and introduction read.
- Seizilles et al. (2014) Phys. Fluids: ipgp.fr/~devauchelle/Download/DiffusionSub2-2.pdf. Sect. II read.
- Houssais thesis with Houssais and Lajeunesse (2012) bound in: ipgp.fr/~houssais/public/files/TheseHoussais.pdf.
  Passages on Lajeunesse et al. (2010) read.
- Deal's web page ericdealgeomorph.github.io (publication list, via fetch summary).
- EGU23-12076 abstract (Deal et al.) and MIT news story of 11 January 2023 (via fetch summary).

Dead ends and paywalls:
- Deal et al. (2023): nature.com article and PDF redirect to login; dspace.mit.edu/handle/1721.1/148153
  bitstream (grain_shape_eartharxiv.pdf) HTTP 429 on four tries; ResearchGate 403; Semantic Scholar 403;
  Warwick WRAP has no file; Europe PMC lists it as not open access. Nature correction s41586-023-06853-4:
  PDF not retrievable.
- PMC copy of Houssais et al. (2015), PMC4366508: browser-check page.
- Wiley (agupubs pdfdirect) returned login pages for Lamb 2008, Lajeunesse 2010, Wiberg and Smith 1987,
  Prancevic and Lamb 2015, Valyrakis 2010.
- Lajeunesse et al. (2010): HAL insu-03605280 blocked by a bot check; ipgp.fr/~lajeunes path guessed, not
  found; IPGP poster (narteau/DATA/POSTER) downloaded but its text extracts scrambled.
- Valyrakis et al. (2010): eprints.soton.ac.uk/426663 returned HTML, not the PDF.
- Benavides et al. (2022, 2023): MIT repository rate-limited; essopenarchive page had no abstract in the
  HTML returned.
- Grass (1970), Komar and Li (1986), Li and Komar (1986), Wiberg and Smith (1987), Diplas et al. (2008),
  Charru et al. (2004), Paintal (1971), Houssais and Jerolmack (2017), Kirchner et al. (1990): searched,
  no open copy found or not attempted beyond search; reported through the secondary sources named.
- Downloaded but not used: kiss.caltech.edu/papers/surface/papers/incipient.pdf (Prancevic, Lamb and
  Fuller, Geology, river to debris-flow transition); arxiv 1912.07208 (Paehtz and Duran, unified threshold
  model); arxiv 1901.10210 (theoretical impulse threshold).
- One request to the Unpaywall API was blocked by the session's permission system because I had put the
  user's email address in it; it was not sent and was not retried.
