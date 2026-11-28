STATUS: COMPLETE (reading stopped 2026-11-28; open leads are rows 13 and 22-24 of the source log)

# Bed-load relations for gravel that are continuous through the threshold of motion

Report for the brief in `BRIEF.md` (2026-11-28). Reading only.

What this file holds: the full forms of the continuous gravel relations (Parker 1990; Parker, Klingeman and
McLean 1982; Parker and Klingeman 1982; Wilcock 2001; Wilcock and Crowe 2003; Paintal 1971; Cheng 2002;
Einstein and Kalinske as Ancey gives them; the Cheng and Chiew pickup probability) and of Wong and Parker
(2006), each tagged by how it was read; a hand-computed table of each law at 0.5, 0.8, 1.0, 1.2 and 2.0 times
its reference stress; a table of transition-width numbers; and notes on field against flume. Read in the paper
itself: Wilcock and Crowe (2003), Wong and Parker (2006), Ancey (2020, pp. 1-9), Wilcock, Pitlick and Cui
(2009). Everything from the Parker papers is through the BAGS manual (secondary). Parker (1979), Wilcock and
Kenworthy (2002), Recking (2013) and the standard Einstein constants are UNVERIFIED (section F11). All
arithmetic is by hand and has not been run numerically.

Every formula below carries a tag:

- READ (source, location): I read the formula or number in the fetched text of that source in this session.
- SECONDARY (source): read in a secondary source that quotes the original.
- UNVERIFIED: from recall or from a search-engine summary, not read in a source text.

## Source log (every source checked, dead ends included)

| # | Source / URL | Result |
|---|---|---|
| 1 | Wilcock, Pitlick and Cui (2009), Sediment transport primer, USFS RMRS-GTR-226, https://fs.usda.gov/rm/pubs/rmrs_gtr226.pdf | Fetched; PDF pages read as images: front matter, pp. 1, 24-37, 45-49. Other pages not read. |
| 2 | Parker, Seminara and Solari (2003), WRR 39(7), 1183, https://flore.unifi.it/bitstream/2158/349630/1/2001WR001253.pdf | Fetched; title page and abstract read. Entrainment formulation above a threshold; not a below-threshold law. |
| 3 | Parker e-book index, https://hydrolab.illinois.edu/people/parkerg/powerpoint_lectures.htm | Fetched; chapters are .ppt files (Ch. 6 threshold, Ch. 7 bedload, Ch. 17 gravel mixtures). |
| 4 | Pitlick, Cui and Wilcock (2009), BAGS manual, RMRS-GTR-223, https://fs.usda.gov/rm/pubs/rmrs_gtr223.pdf | Fetched (PDF saved); see later rows for pages read. |
| 5 | Wilcock and Crowe (2003), J. Hydraul. Eng. 129(2), 120-128, https://sitesreservoirproject.riptideweb.com/references/REF21/_Ch07_FluvialGeomorphology/WilcockandCrowe_2003.pdf | Fetched, all 9 pages read. PRIMARY. |
| 6 | Parker (2008) ASCE Manual 110 chapter 3, https://planetarygeoscience.uchicago.edu/doc/Parker_2008.pdf | DEAD END: TLS certificate mismatch, fetch refused. |
| 7 | Dey and Papanicolaou review "entrainment threshold of loose boundary streams", typeset.io / scispace.com PDF | DEAD END: redirect to scispace returned an empty page. |
| 8 | Web search for Paintal (1971) coefficient | Search summary only: abstract says "a distinct condition for the beginning of movement does not exist". Coefficient not confirmed by this search. |
| 9 | Web search for Ancey (2020) author PDF | Records only (folia.unifr.ch/global/documents/120581; DOI 10.1080/00221686.2019.1702594). Text then found at row 12. |
| 10 | BAGS manual (row 4), pp. 1, 8-15 | READ. Full forms of Parker (1990), PKM, PK, Wilcock (2001), Wilcock and Crowe. SECONDARY for the Parker and Wilcock (2001) originals. |
| 11 | SEDHYD 2023 paper, https://www.sedhyd.org/2023Program/1/143.pdf (reported by search to quote Parker 1990 with 5474, 0.853, 14.2, 9.28, 0.0386) | DEAD END: HTTP 404. |
| 12 | Ancey (2020) Part 1, J. Hydraul. Res. 58(1), 1-17, open access, https://lhe.epfl.ch/articles/2020jhr1.pdf | Fetched; pp. 1-9 read. PRIMARY for Ancey; SECONDARY for Einstein, Kalinske. Pages 10-17 and Part 2 not read. |
| 13 | Earth-Science Reviews 246 (2023) 104571, https://lhe.epfl.ch/articles/2023esr.pdf (Ancey's laboratory; said by search to tabulate Paintal's data) | Fetched (4.1 MB PDF saved) but NOT READ: no page located for Paintal. Open lead. |
| 14 | van Rijn (2018) note, https://www.leovanrijn-sediment.com/papers/Bedprotections2017.pdf | Fetched; pp. 3-10 read. Paintal and Cheng formulas, stages of movement, field critical Shields numbers. |
| 15 | PMC8924766, "Bedload transport: beyond intractability" | DEAD END: browser-verification wall. |
| 16 | Li, Sun and Lin, arXiv:1608.00630 | Fetched; pp. 2-12 read. SECONDARY for Cheng and Chiew (1998), Wu and Lin (2002), Wu and Chou (2003), Bose and Dey (2013). |
| 17 | Cheng (2002) NTU repository copy, hdl.handle.net/10220/7651, redirecting to dr.ntu.edu.sg | DEAD END: HTTP 405. ASCE version paywalled. |
| 18 | Wong and Parker (2006), https://documents.epfl.ch/users/b/bl/blanckae/www/HydrauliqueFluviale/Papers/2006_JHE_Wong_Parker.pdf | Fetched; pp. 1159, 1165-1167 read. PRIMARY. |
| 19 | Recking HAL file hal-00456161 (a 2010 Recking paper, per search) | DEAD END: bot-protection wall (Anubis). |
| 20 | Southampton lecture notes (Maldonado), https://hydro.soton.ac.uk/wp-content/uploads/sites/297/2022/11/sediment_transport.pdf | Fetched; pp. 1-3, 8-10 read. No Parker (1979) or continuous law in them; dead end for this topic. |
| 21 | Rickenmann (2026), Earth Surf. Dynam. 14, 115-139, https://esurf.copernicus.org/articles/14/115/2026/ | Fetched as HTML through the fetch tool's summary (first 100,000 characters). Recking constants A = 14, alpha = 2.5, beta = 4 and D84 confirmed; the reference-stress expression came through garbled. |
| 22 | Searches for Parker (1979) formula, Wilcock and Kenworthy (2002) constants, Recking (2013) formula, Paintal coefficient | No source text with the constants surfaced. Parker (1979): ASCE paywall. Wilcock and Kenworthy: WRR, not fetched. |
| 23 | Parker e-book chapter 7 (.ppt), hydrolab.illinois.edu | NOT READ: binary PowerPoint; no text route under the reading-only rule. |
| 24 | No open copy found or attempted: Parker (1990) original; Parker and Klingeman (1982); Parker, Klingeman and McLean (1982); Milhous (1973) thesis; Paintal (1971), both papers; Einstein (1950); Grass (1970); Cheng and Chiew (1998); Wu and Yang (2004); Bose and Dey (2013); Kleinhans and van Rijn (2002); Recking et al. (2008); Wilcock (2001); Ancey (2020) Part 2 | Open. |

## Findings (appended as confirmed)

### F1. The reference transport rate W* = 0.002 and why it replaces a critical stress

READ (Wilcock, Pitlick and Cui 2009, pp. 26-30, Eqs. 2.20-2.26).

- Definitions (Eq. 2.18): q* = q_s / sqrt((s-1) g D^3); tau* = tau / ((s-1) rho g D).
- W* = q* / (tau*)^(3/2) = (s-1) g q_s / (tau/rho)^(3/2) (Eq. 2.23). W* does not contain D.
- "The reference transport used is W* = 0.002" (p. 27); attributed to Parker and others (1982) on p. 30.
- The primer's statement of why (p. 30): tau_c "is well defined as an abstract concept ... But because it is a
  boundary, it is impossible to measure directly"; how long and how much bed one watches changes the observed
  tau_c (Neill and Yalin 1969; Wilcock 1988 cited there). The reference stress tau_r is "the value of tau
  associated with a very small, predetermined transport rate".
- Meyer-Peter and Mueller recast in this form (Eqs. 2.24-2.26): W* = 8 (1 - tau*_c/tau*)^(3/2); setting
  W* = 0.002 gives 0.004 = 1 - tau*_c/tau*_r, so tau*_c = 0.996 tau*_r and W* = 8 (1 - 0.996 tau*_r/tau*)^(3/2).
  So for a threshold law of MPM type, the reference stress sits 0.4 percent above the critical stress; the two
  are practically the same number, and the difference between threshold and reference laws is all in the shape
  below phi = 1.
- The primer notes (p. 26) that Wong and Parker (2006) "suggests that the correct constant in M-PM should be 4
  rather than 8".
- Gravel reference Shields number against sand content (p. 36, Fig. 2.8, after Wilcock 1998 and Wilcock and
  Kenworthy 2002): tau*_rg "approaches a common uni-size value of 0.045 as the sand content goes to zero" and
  "a minimum of about 0.01" at large sand content, with most of the drop between about 10 and 30 percent sand.
  This is a four-fold shift of the reference stress from one cause (sand content) alone.
- Shields curve for uni-size sediment (Eq. 2.32, p. 32): tau*_c = 0.105 S*^(-0.3) + 0.045 exp(-35 S*^(-0.59)),
  with S* = sqrt((s-1) g D^3)/nu; "surface" variant (Eq. 2.33), one half of the Brownlie (1981) fit:
  tau*_c = 0.5 [0.22 S*^(-0.6) + 0.06 * 10^(-7.7 S*^(-0.6))], which tends to 0.03 at large S* (Neill 1968 cited).

### F2. What the gravel reference-stress relations rest on (one creek)

READ (Wilcock, Pitlick and Cui 2009, pp. 45-49, Fig. 4.1, Table 4.1, Eqs. 4.1-4.3).

- "Four of the formulas are based directly or indirectly on the transport measurements of Milhous (1973) on Oak
  Creek, a gravel-bed stream in the Coast Range of Oregon. Three of the formulas (Parker 1990a,b; Parker and
  others 1982; Parker and Klingeman 1982) were developed directly from these data" (p. 45). Wilcock (2001) used
  a mix of laboratory and field data including Oak Creek; Wilcock and Crowe (2003) used new flume data
  (Wilcock and others 2001), five sediments of varying sand content.
- Parker, Klingeman and McLean (1982): single size, substrate D50; W* a function of tau*_50/tau*_r with
  tau*_r = 0.0876 (p. 47).
- Parker and Klingeman (1982): fractional W*_i a function of (tau*_50/tau*_r) (D50/D_i)^0.018, same
  tau*_r = 0.0876, substrate D50 (Eq. 4.1, p. 47). Note: the exponent 0.018 is on the Shields-stress ratio, so
  the dimensional reference stress scales as D_i^0.018: near-perfect equal mobility.
- Parker (1990a,b): W*_i a function of omega (tau*_sg/tau*_rsg) (D_sg/D_i)^0.0951, tau*_rsg = 0.0386, D_sg the
  surface geometric mean with sand (< 2 mm) excluded, omega a straining function (Eq. 4.2, p. 48). The surface
  relation "was developed by inverting the PKM transport function" because surface size distributions existed
  only for low flows (pp. 47-48).
- Wilcock and Crowe (2003): W*_i a function of (tau/tau_rsg) (D_sg/D_i)^chi, chi varying with D_i/D_sg, and
  tau_rsg a function of surface sand fraction F_s (Eq. 4.3, p. 48).
- Fig. 4.1 (p. 46) plots all the functions as W* against tau/tau_r: PKM, PK and Wilcock (2001) gravel are
  "nearly identical"; P90 and WC are gentler at high stress; MPM "has a larger slope at small tau/tau_r and
  sharper inflexion than the newer relations". The primer does not print the full transport functions; it
  sends the reader to the BAGS manual (Pitlick and others 2009, RMRS-GTR-223).

### F3. Wilcock and Crowe (2003): the surface-based relation, read in the paper

READ (Wilcock and Crowe 2003, J. Hydraul. Eng. 129(2), pp. 123-125, Eqs. 1-7, Figs. 3-7).

Variables (Eq. 2, p. 123): W*_i = (s-1) g q_bi / (F_i u*^3), with q_bi the volumetric transport rate per unit
width of size i, F_i the proportion of size i on the bed surface, u* = sqrt(tau/rho). phi = tau/tau_ri.

Transport function (Eq. 7, p. 124):

    W*_i = 0.002 phi^7.5                      for phi < 1.35
    W*_i = 14 (1 - 0.894/phi^0.5)^4.5         for phi >= 1.35

"This function was selected to preserve some of the form of the earlier transport function of Parker (1990),
including the asymptotic approach of W*_i to a constant at large values of phi" (p. 124).

Reference stress: tau_ri is "the value of tau at which W*_i is equal to a small reference value W*_r = 0.002
(Parker et al. 1982a,b; Wilcock 1988)" (p. 123). Fitted by eye; of 64 size-fraction cases, 47 were bracketed by
data above and below W*_r, 11 needed extrapolation within one order of magnitude, 6 needed more.

Hiding function (Eqs. 3-4, p. 123): tau_ri/tau_rs50 = (D_i/D_s50)^b, with b = 0.67 / (1 + exp(1.5 - D_i/D_sm)).
Two-segment version: b = 0.12 for D_i/D_sm < 1 and b = 0.67 for D_i/D_sm > 1. (b is the exponent on the
dimensional reference stress; b = 0 is equal mobility, b = 1 is Shields-type size dependence.)

Reference Shields number of the surface mean size (Eqs. 5-6, p. 124):
tau*_rm = tau_rm / ((s-1) rho g D_sm) = 0.021 + 0.015 exp(-20 F_s), F_s the surface sand fraction; it "decreases
from 0.036 to 0.021 over the range in F_s".

Data (pp. 121-122): 48 runs, five sediments (J06, J14, J21, J27, BOMC; bulk sand 6.2 to 34.3 percent), gravel
2 to 64 mm, sand 0.5 to 2 mm, recirculating flume 0.6 m by 8 m, depth 0.09 to 0.12 m; total transport from
1.8e-5 to 1.2e-1 kg/(m s), "at least four orders of magnitude" per mixture. N = 450 fractional observations in
the collapse (Fig. 6).

Range of the low branch, read from Fig. 6 (p. 125): data points run down to W*_i of about 2e-5 to 1e-4 at
phi of about 0.5 to 0.7. So the 7.5 power is supported by flume data over roughly 0.5 < phi < 1.35, about two
orders of magnitude of W* below the reference. (Figure reading, approximate.)

Scatter (p. 124): median and mean residual (predicted/observed) 1.2; 56 percent within a factor of 2, 87 percent
within a factor of 5; "some underprediction at the smallest tau/tau_ri".

Join of the two branches at phi = 1.35 (my arithmetic): low branch 0.002 * 1.35^7.5: ln 1.35 = 0.3001,
7.5 * 0.3001 = 2.251, e^2.251 = 9.49, W* = 0.01899. High branch: 1.35^0.5 = 1.16190, 0.894/1.16190 = 0.76943,
1 - 0.76943 = 0.23057, ln = -1.4672, 4.5 * (-1.4672) = -6.602, e^-6.602 = 0.001357, times 14 = 0.01900.
The branches meet in value. Slopes d ln W*/d ln phi at 1.35: low branch 7.5; high branch
4.5 * 0.5 * 0.76943/0.23057 = 7.51. They also meet in slope, so the function is C1 at the join.

Paintal as the low branch of an earlier surface model (p. 126): the Proffitt and Sutherland (1983) "Canterbury"
model "is based on the transport function of Paintal (1971), which can be expressed as a relation between W*_i
and tau/tau_ri if tau*_r = 0.03". The reference list (p. 128) gives Paintal (1971) as "A stochastic model of
bed load transport", J. Hydraul. Res. 9(4), 527-554. Note there are two Paintal 1971 papers in that journal;
the other is "Concept of critical shear stress in loose boundary open channels", 9(1), 91-113.

### F4. Parker (1990), Parker, Klingeman and McLean (1982), Parker and Klingeman (1982), Wilcock (2001): full forms

SECONDARY for all four originals: READ in Pitlick, Cui and Wilcock (2009), BAGS manual RMRS-GTR-223, pp. 8-15,
Eqs. 6-31. The original papers (J. Hydraul. Res. 28(4); J. Hydraul. Div. ASCE 108(4); WRR 18(5); Gravel-Bed
Rivers V) were not read. The manual says it "tried to simplify the notation ... while retaining key elements of
each equation, as given in the original references" (p. 8).

Common definitions (Eqs. 6-9): phi = tau/tau_r = tau*/tau*_r; W* = (s-1) g q_b / (rho_s u*^3) with q_b a mass
rate per unit width (equivalently (s-1) g q_v/u*^3 with q_v volumetric); tau* = u*^2/((s-1) g D).

The manual's statement of why a reference stress is used (p. 8): "bed load begins moving over a range of flows,
and there is always some chance, even at low flows (phi < 1.0), that a small number of grains might be moving".

Parker (1990) surface-based (Eq. 10, p. 10), W*_i = (s-1) g q_bi/(u*^3 F_i), F_i the surface fraction with
sand (< 2 mm) excluded:

    W*_i = 11.9 (1 - 0.853/phi)^4.5                            phi > 1.59
    W*_i = 0.00218 exp[14.2 (phi - 1) - 9.28 (phi - 1)^2]      1.0 <= phi <= 1.59
    W*_i = 0.00218 phi^14.2                                    phi < 1.0

    phi = omega phi_sg (D_i/D_sg)^(-0.0951)                    (Eq. 12)
    omega = 1 + (sigma_phi/sigma_phi0) (omega_0 - 1)           (Eq. 13)
    phi_sg = tau*_sg/tau*_rsg, tau*_rsg = 0.0386, tau*_sg = u*^2/((s-1) g D_sg)   (Eqs. 14-15)

sigma_0 and omega_0 are functions of phi_sg given only as a figure (Fig. 5 of the manual; tabulated in Parker
1990b, not read). For 1.0 < phi_sg < 1.5, omega is "between 1.0 and about 0.8" (p. 11). From Fig. 5:
log10(omega_0) is about +0.01 and flat for phi_sg below about 1, so omega_0 is about 1.02 and omega is within a
few percent of 1 on the whole low branch (figure reading, approximate). Reference value: W*_r = 0.00218 at
phi = 1 (this is the form in which Parker 1990 is usually written, W* = 0.00218 G(phi), G = 5474 (1 -
0.853/phi)^4.5 on the top branch; 0.00218 * 5474 = 11.93, which matches the 11.9 printed here. The "5474" and
"G" notation are UNVERIFIED in the original; a search summary of a SEDHYD 2023 paper reports the same constants).

Parker, Klingeman and McLean (1982), substrate D50 (Eq. 17, p. 12), as implemented in BAGS:

    W* = 11.2 (1 - 0.822/phi_50)^4.5                           phi_50 > 1.65
    W* = 0.0025 exp[14.2 (phi_50 - 1) - 9.28 (phi_50 - 1)^2]   0.95 <= phi_50 <= 1.65
    W* = 0.0025 phi_50^14.2                                    phi_50 < 0.95

    phi_50 = tau*_50/tau*_r50, tau*_r50 = 0.0876, tau*_50 = u*^2/((s-1) g D_50sub)

IMPORTANT for the low branch (p. 12, quoted): "the function W* is modified slightly for phi_50 < 0.95 according
to the surface-based equation of Parker (1990). The original equation sets W* = 0 for phi_50 < 0.95. The
modification in (17) does not change the equation substantially but it has the advantage of giving positive bed
load transport rates for all flow conditions." So, on this reading, the 1982 Oak Creek relation was only
defined down to phi_50 = 0.95, and the phi^14.2 tail was added in Parker (1990). The value at the lower edge of
the 1982 fit is 0.0025 exp[14.2(-0.05) - 9.28(0.0025)] = 0.0025 exp(-0.7332) = 0.0025 * 0.4804 = 0.00120.
The reference value is W* = 0.0025 at phi_50 = 1 here, against the 0.002 by which the reference stress is
conventionally defined (the manual does not comment on the difference).

Parker and Klingeman (1982), by size fraction, substrate (Eqs. 21-22, p. 12-13):

    W*_i = 11.2 [1 - 0.853 (tau*_r50/tau*_50) (D_i/D_50)^beta]^4.5, beta = 0.018, tau*_r50 = 0.0876

(printed as a single high-stress branch; the manual gives no low branch for it.)

Wilcock (2001) two-fraction, calibrated (Eq. 24, p. 13):

    W*_g = 11.2 (1 - 0.846 tau_rg/tau)^4.5          tau > tau_rg
    W*_g = 0.0025 (tau/tau_rg)^14.2                 tau <= tau_rg
    W*_s = 11.2 (1 - 0.846 sqrt(tau_rs/tau))^4.5    (sand)

tau_rg and tau_rs come from a least-squares fit to transport samples at the site. Check at tau = tau_rg (my
arithmetic): 11.2 * (0.154)^4.5; ln 0.154 = -1.8708; times 4.5 = -8.4186; e^-8.4186 = 2.207e-4; times 11.2 =
0.00247, so the branches meet at 0.0025 in value. Slope of the upper branch at the join:
4.5 * 0.846/0.154 = 24.7, against 14.2 below, so the Wilcock (2001) gravel function has a kink in slope at
phi = 1 (value continuous, derivative not).

Continuity checks for Parker (1990) (my arithmetic). At phi = 1: middle branch 0.00218 e^0 = 0.00218, low
branch 0.00218; slopes d ln W/d ln phi: low 14.2, middle phi (14.2 - 18.56 (phi - 1)) = 14.2. C1 at phi = 1.
At phi = 1.59: middle exponent 14.2 * 0.59 - 9.28 * 0.3481 = 8.378 - 3.230 = 5.148, e^5.148 = 172.1,
W* = 0.3751. Top: 0.853/1.59 = 0.53648, 1 - 0.53648 = 0.46352, ln = -0.76891, times 4.5 = -3.4601,
e^-3.4601 = 0.03143, times 11.9 = 0.3740. Values agree to 0.3 percent. Slopes: middle 1.59 * (14.2 - 18.56 *
0.59) = 1.59 * 3.250 = 5.17; top 4.5 * 0.53648/0.46352 = 5.21. C1 to within rounding of the constants.

What fixes the low branch. All of PKM, PK and Parker (1990) come from the Oak Creek data of Milhous (1973)
(F2 above). By the manual's own statement the 1982 fit stopped at phi_50 = 0.95, so the exponent 14.2 below
that is the continuation of the local slope of the fitted exponential at phi = 1 (the middle branch has
d ln W/d ln phi = 14.2 exactly there), not an independent fit to transport data at phi well below 1. I could
not read Parker (1990) itself to see whether he shows Oak Creek points below phi = 0.95 against the power
tail; UNVERIFIED either way.

### F5. Ancey (2020, Part 1): Einstein's and Kalinske's probabilistic laws, read in the paper

READ (Ancey 2020, "Bedload transport: a walk between randomness and determinism. Part 1. The state of the art",
J. Hydraul. Res. 58(1), 1-17, open access; pp. 1-9 read; author copy https://lhe.epfl.ch/articles/2020jhr1.pdf).

- Abstract (p. 1): "scientists are unable to predict q_s to within better than one order of magnitude".
- MPM as Ancey writes it (Eq. 5, p. 2): Phi = 8 (Theta - Theta_c)^(3/2), Phi = q_s/(d sqrt(g R d)),
  Theta = tau_b/(rho R g d), R = rho_s/rho - 1, Theta_c = 0.047.
- Einstein (pp. 2-3, Eqs. 6-11): turbulence makes the lift force fluctuate; over an exchange time t_e a grain is
  dislodged with probability p; with entrainment E = alpha_v p n d/t_e and deposition D = q_s/l-bar, and mean
  travel distance l-bar = l/(1 - p), Einstein obtained Phi = alpha p/(1 - p) (Eq. 9). p is a function of the
  flow intensity Psi = (rho_s - rho) g d/(rho u*^2) = 1/Theta. The implicit relation (Eq. 11):

      p = 1 - (1/sqrt(pi)) * integral from (-a1 Psi - a2) to (a1 Psi - a2) of exp(-xi^2) d xi

  with p = Phi/(alpha + Phi) from Eq. 9 (the left side of Eq. 11 as printed reads "(1 + Phi)/(alpha + Phi)";
  I take Eq. 9 as the definition). Constants as Ancey gives them, fitted to the Meyer-Peter and Gilbert data:
  a1 = 0.156, a2 = 2.0, alpha = 1/27. The distribution is normal (the error-function integral); a2 = 2.0 means
  the lift fluctuation has a standard deviation of one half of its mean in Einstein's scaling (my reading of the
  structure, eta_0 = 1/a2 = 0.5; the widely quoted 1950 constants A* = 43.5, B* = 0.143, eta_0 = 0.5 are from
  recall, UNVERIFIED, and differ slightly from Ancey's 27 and 0.156, which may reflect the 1942 fit).
- Einstein's law has no threshold: p > 0 for every finite Psi. Low-transport approximation quoted in the caption
  of Fig. 1 (p. 3): "0.456 Phi = e^(-0.391 Psi) obtained by Einstein (1942) and valid for Phi < 0.4". In
  Shields terms: Phi = 2.19 exp(-0.391/Theta). The "good match covers five orders of magnitude of Phi" (p. 3).
- MPM in Einstein's variables (caption Fig. 1): Phi = (4/Psi - 0.188)^(3/2).
- Kalinske (1947) (p. 4, Eqs. 12-16): q_s = gamma u_p-bar, with particle velocity
  u_p-bar = integral from u_c to infinity of b (u - u_c) f(u) du, f(u) "the normal distribution with mean u-bar
  and variance sigma^2", u_c = u-bar sqrt(tau_c/tau_b), u_b-bar = c u* with c about 11, particle activity
  gamma = 0.35 constant. Then q_s = gamma b u-bar * integral from xi_c to infinity of (xi - xi_c) f~(xi) d xi
  (Eq. 14), xi_c = tau_c/tau_b as printed, f~ normal with unit mean and scaled standard deviation
  r = sigma/u-bar. This is exactly a threshold law convolved with a normal distribution of near-bed velocity.
  "for xi_c > 1 (that is, for tau_b < tau_c) there is no bedload transport" under laminar flow; "For turbulent
  flows, however, weak sediment transport occurs for xi_c > 1" (p. 4). Far above threshold it tends to
  Phi proportional to (sqrt(Theta) - sqrt(Theta_c)) (Eq. 16). Ancey does not print Kalinske's value of r on
  these pages (Kalinske's r = 0.25 is from recall, UNVERIFIED).
- Pages 10-17 not read (stochastic models and field issues); Part 2 (Ancey 2020b) not read.

### F6. Wong and Parker (2006): the law the model uses now, read in the paper

READ (Wong and Parker 2006, J. Hydraul. Eng. 132(11), 1159-1168; pp. 1159, 1165-1167 read; Eqs. 22-25, Fig. 8).

    q* = 4.93 (tau*_b - 0.0470)^1.60        (Eq. 22)
    q* = 3.97 (tau*_b - 0.0495)^1.50        (Eq. 24)

tau*_b = tau_b/(rho R g D_m), sidewall-corrected (Vanoni-Brooks), no form-drag correction; D_m the arithmetic
mean diameter. Eq. 22 keeps the MPM critical value 0.0470 and fits the exponent; Eq. 24 keeps the exponent 1.5,
and "the 'effective' critical Shields number of 0.0495 is obtained from a statistical fitting of the data"
(p. 1165). Both are 2.0 to 2.5 times below the original MPM (coefficient 8).

Data: the plane-bed subset of the MPM database, "ETH-up" and "GIL-up" (Gilbert 1914), uniform gravel-size
material, lower-regime plane bed; grain sizes in the legend of Fig. 8: D_m = 28.65 and 5.21 mm (ETH), 3.17, 4.94
and 7.01 mm (Gilbert). "most of the tests correspond to a dimensionless excess shear stress ... ranging between
0.02 and 0.10" (p. 1165). Read from Fig. 8: abscissa tau*_b - 0.047 runs from about 0.01 to 0.2, and q* from
about 0.002 to 0.3 (figure reading, approximate). The error comparison is quoted for "dimensionless transport
rates ranging between 10^-3 and 10^-1" (p. 1166).

Consequences for a continuous law joined to it:
- The threshold 0.0495 is a fitting parameter of a power law to data with tau*_b of roughly 0.057 to 0.25. No
  datum constrains the law at or below tau* = 0.0495. The smallest q* in the fit is about 2e-3. In W* terms,
  q* = 2e-3 at tau* about 0.057 is W* = 2e-3/0.057^1.5 = 2e-3/0.01361 = 0.15, which is 70 times the reference
  rate W*_r = 0.002. So the whole Wong and Parker data set lies far above the Parker/Wilcock reference rate,
  and the region the model stalls in (W* at and below 0.002) is outside the MPM data entirely.
- In W* form, Eq. 24 is W* = 3.97 (1 - 0.0495/tau*)^1.5, which tends to 3.97 at high stress, against 11.9
  (Parker 1990), 11.2 (PKM) and 14 (Wilcock and Crowe).

### F7. Threshold laws convolved with a distribution of instantaneous velocity (pickup-probability models)

SECONDARY: READ in Li, Sun and Lin (2016 preprint), "Bed-load transport rate based on the entrainment
probabilities of sediment grains by rolling and lifting", arXiv:1608.00630, pp. 2-10. The originals (Cheng and
Chiew 1998; Wu and Lin 2002; Wu and Chou 2003; Bose and Dey 2013; Grass 1970) were not read.

- Which distribution each uses for the instantaneous near-bed streamwise velocity (p. 9, quoted): "Cheng and
  Chiew (1998) used the normal or Gaussian pdf, Wu and Lin (2002) and Wu and Chou (2003) used the log-normal
  pdf, and Bose and Dey (2013) used the two-sided exponential pdf", and "it is not conclusive whether the
  non-Gaussian pdfs ... have improved the agreement between the predictions and the experimental results from
  Guy et al (1966) and Luque (1974)".
- Einstein (1950) is also Gaussian in the instantaneous velocity (p. 4-5).
- Cheng and Chiew (1998) "concluded that the pickup probability is about 0.6% when compared to the Shields
  criterion" (p. 4): at the Shields threshold, about 0.6 percent of grains are being lifted at an instant. The
  threshold is a small nonzero entrainment probability, not zero.
- Wu and Chou (2003) "considered both the fluctuations of turbulent flow and the randomness of the bed grain
  geometry" (p. 5), and separate rolling from lifting; the rolling threshold is lower than the lifting
  threshold (Eqs. 6-10).
- Structure of the convolution as Li et al. write it (Eqs. 1-16, pp. 7-10): lift F_L = C_L rho A u^2/2, drag
  F_D = C_D rho A u^2/2, submerged weight W; lifting when u > B_L = sqrt((4/3) d Delta g/C_L); rolling when
  u > B_R = sqrt((4/3) d Delta g/(C_D R_D/R_L + C_L)); P_L = P(u > B_L), P_R = P(u > B_R) - P(u > B_L);
  f(u) normal with mean u_b and standard deviation sigma_u (Eq. 13); u_b from the log law at y_b = 0.6 d with
  k_s = 2d and y_0 = 0.033 k_s, giving u_b = 5.52 u* (after Cheng and Chiew 1998).
- The parameter that sets the width, sigma_u/u*, is on p. 11, not yet read (see later entry if read). From
  recall, UNVERIFIED: Cheng and Chiew used sigma_u = 2 u* (after Kironoto and Graf), so sigma_u/u_b = 0.36; Wu
  and Lin's lognormal had a similar coefficient of variation; Grass (1970) described the overlap of two
  distributions, of instantaneous bed stress and of grain critical stress, and placed incipient motion where
  the means are about one standard deviation of each apart.

### F8. van Rijn's stages of movement below the Shields curve; spread of field critical Shields numbers

READ (van Rijn, L. C., note "Stability and movement of coarse materials", dated 4 February 2018,
https://www.leovanrijn-sediment.com/papers/Bedprotections2017.pdf, pp. 3-6). This is an author-hosted note,
not a journal article; it reports Deltares (1972) observations after van Rijn (1993).

- Stages of movement expressed as a fraction r of the Shields-curve critical value, theta_cr = r
  theta_cr,Shields (p. 3):
  r = 0.4: occasional particle movement at some locations, about 0.1 percent of the surface moving;
  r = 0.6: frequent movement at some locations, about 1 percent;
  r = 0.8: frequent movement at many locations, about 10 percent;
  r = 1.0: frequent movement at nearly all locations, about 50 percent (the Shields curve).
  Fitted by me to see the steepness: from r = 0.4 to 0.8 the moving fraction rises 100-fold, so the local
  exponent is ln(100)/ln(2) = 4.605/0.693 = 6.6; from 0.8 to 1.0 it rises 5-fold, exponent
  ln 5/ln 1.25 = 1.609/0.223 = 7.2. A fraction-moving exponent of about 7 on stress below the Shields value,
  close to the 7.5 of Wilcock and Crowe for transport rate.
- Field critical (reference) Shields numbers for cobbles and boulders, D50 = 0.025 to 0.21 m, Idaho mountain
  streams, Mueller et al. (2005), defined at reference transport W* = 0.002 (pp. 5-6): values "in the range of
  0.01 to 0.12", "mean value of all values is about 0.047", and falling to about 0.03 where D50/D90 is above
  about 0.45 (Figs. 2.3.1-2.3.2). That is a factor of about 12 from lowest to highest across sites. van Rijn
  attributes the spread to grading (D50/D90), relative submergence h/D50, and steep-channel structure.
  Mueller et al. (2005) itself was not read.

### F9. Paintal (1971) and Cheng (2002), as given by van Rijn

SECONDARY: READ in van Rijn (2018 note, same file as F8), p. 9, Eqs. 2.3.2a-b and Table 2.3.2. Paintal (1971)
and Cheng (2002) themselves were not read (Paintal: J. Hydraul. Res. 9, paywalled; Cheng: J. Hydraul. Eng.
128(10), 942-946, paywalled at ASCE; the NTU repository copy hdl.handle.net/10220/7651 refused the fetch).

    Paintal (1971):  Phi_b = 6.6e18 theta^16
    Cheng (2002):    Phi_b = 13 theta^1.5 exp(-0.05/theta^1.5)

Phi_b = q_b/(rho_s sqrt((s-1) g) D50^1.5) with q_b by mass; theta the Shields number. van Rijn: Paintal
"measured the dimensionless (bed load) transport of granular material at conditions with theta-values in the
range of 0.01 to 0.05". His Table 2.3.2, headed "measured by Paintal (1971)":

| theta | Phi |
|---|---|
| 0.02 | 4.3e-9 |
| 0.025 | 1.5e-7 |
| 0.03 | 3e-6 |
| 0.04 | 3e-4 |

Check (my arithmetic): 6.6e18 * 0.02^16 = 6.6e18 * 6.554e-28 = 4.3e-9; 0.025^16 = 2.328e-26, times 6.6e18 =
1.5e-7; 0.03^16 = 4.305e-25, gives 2.8e-6; 0.04^16 = 4.295e-23, gives 2.8e-4. The table equals the formula
evaluated at those theta, so it is the fit, not four independent measurements.

What the search summaries add, all UNVERIFIED (not read in a source text): the coefficient is often quoted as
6.56e18 (the brief's value) and the range as 0.007 < theta < 0.06, with a milder law (about theta^2.5) above;
Paintal's flume grains were 2.5, 7.95 and 22.5 mm; the 1971 abstract says "a distinct condition for the
beginning of movement does not exist" and that a limiting stress can be defined "below which the bed load
transport is of no practical importance"; an Earth-Science Reviews (2023) paper from Ancey's laboratory is
reported to write the same law as Phi = (10 tau*)^16 (which is 1e16 tau*^16, a coefficient 660 times smaller
than 6.6e18, so one of the two summaries is garbled; unresolved). Wilcock and Crowe (2003, p. 126, READ) confirm
that Paintal's function was used as the transport function of the Proffitt and Sutherland (1983) surface-based
model with tau*_r = 0.03.

Where Paintal's law crosses the reference rate (my arithmetic): W* = Phi/theta^1.5 = 6.6e18 theta^14.5 = 0.002
gives theta^14.5 = 3.03e-22, log10 = -21.519, divided by 14.5 = -1.4841, theta = 0.0328. So the Paintal
reference Shields number at W* = 0.002 is 0.033, consistent with the 0.03 that Wilcock and Crowe quote, and
the exponent on W* is 14.5, nearly the 14.2 of Parker (1990). Flume data on uniform gravel and the Oak Creek
fit agree on the steepness.

Cheng (2002) has no threshold and no reference stress. Its abstract (search summary, UNVERIFIED) says it "does
not involve the concept of the critical shear stress" and covers "weak transport to high shear conditions".
At large theta it tends to 13 theta^1.5. Its reference Shields number at W* = 0.002: W* = 13
exp(-0.05/theta^1.5) = 0.002 gives 0.05/theta^1.5 = ln(6500) = 8.780, theta^1.5 = 0.005695, theta = 0.0319.
Its local exponent is d ln Phi/d ln theta = 1.5 + 0.075/theta^1.5: at theta = 0.0319 this is 1.5 + 13.17 = 14.7;
at theta = 0.05, 1.5 + 6.71 = 8.2; at theta = 0.1, 1.5 + 2.37 = 3.9. So Cheng's single formula has the Paintal
and Parker steepness (about 14 to 16) near the reference rate and relaxes smoothly to 1.5.

### F10. Cheng and Chiew (1998) pickup probability: the normal-distribution width

SECONDARY: READ in Li, Sun and Lin (arXiv:1608.00630), pp. 11-12, Eqs. 17-21.

- "Based on the experimental results of Kironoto and Graf (1994) from rough boundary open channel flows, Cheng
  and Chiew (1998) assumed sigma_u = 2 u*." With u_b = 5.52 u*, the coefficient of variation of the near-bed
  instantaneous velocity is 2/5.52 = 0.36. (This confirms the recalled value in F7.)
- Lifting probability (Eq. 19, "similar to those given by Cheng and Chiew (1998)"):
  P_L = 0.5 {1 - sgn(0.21 - sqrt(theta C_L)) sqrt(1 - exp[-(0.46/sqrt(theta C_L) - 2.2)^2])}, theta the Shields
  number, C_L the lift coefficient. It is the normal exceedance probability Q(z) with
  z = (B_L - u_b)/sigma_u = 0.577/sqrt(theta C_L) - 2.76 (my reduction: B_L/u* = sqrt(4/(3 C_L theta)), divided
  by 2, less 5.52/2), written with Guo's (1990) approximation of the error function.
- Lift coefficients (p. 12): Cheng and Chiew used C_L = 0.25; Wu and Lin (2002) 0.21; "currently there is no
  consensus in the literature on the lift coefficient" (after Bose and Dey 2013). C_L/C_D between 0.5 and 1.5
  (Patnaik et al. 1994). Rolling uses an averaged arm ratio R_D/R_L of about 1.43 and C_D = C_L.
- Values (my arithmetic, C_L = 0.25, so z = 1.154/sqrt(theta) - 2.76; Q from the standard normal table, from
  memory, to be checked numerically):

| theta | theta/0.05 | z | P_L = Q(z) | ratio to theta = 0.05 |
|---|---|---|---|---|
| 0.025 | 0.5 | 7.299 - 2.76 = 4.54 | 2.8e-6 | 3.4e-4 |
| 0.040 | 0.8 | 5.770 - 2.76 = 3.01 | 1.3e-3 | 0.16 |
| 0.050 | 1.0 | 5.161 - 2.76 = 2.40 | 8.2e-3 | 1 |
| 0.060 | 1.2 | 4.711 - 2.76 = 1.95 | 2.6e-2 | 3.1 |
| 0.100 | 2.0 | 3.649 - 2.76 = 0.89 | 0.19 | 23 |

  At theta = 0.05 the lifting probability is 0.8 percent, in line with the "about 0.6%" at the Shields
  criterion quoted in F7. Local exponent between 0.8 and 1.0 of the threshold: ln(8.2e-3/1.3e-3)/ln(1.25) =
  1.84/0.223 = 8.2. A normal velocity distribution with a coefficient of variation of 0.36 therefore gives a
  sub-threshold steepness of about 8 in entrainment probability, the same order as the 7.5 of Wilcock and
  Crowe; it steepens further below (between 0.5 and 0.8: ln(1.3e-3/2.8e-6)/ln(1.6) = 6.14/0.470 = 13).

### F11. Relations I could not read in any source text (all UNVERIFIED; forms from recall or from the brief)

None of the constants in this section were read in a source this session. Where a self-consistency check was
possible I give it, because it raises or lowers confidence in the recalled constants.

- Parker (1979), fit to Einstein's relation, as given in the brief: q* = 11.2 (tau* - 0.03)^4.5 / tau*^3.
  UNVERIFIED in the original (J. Hydraul. Div. ASCE 105(9), 1185-1201, paywalled; Parker's e-book chapter 7 is
  a binary .ppt file that I could not read; the Southampton lecture notes checked do not contain it).
  Consistency check: in W* form it is W* = 11.2 (1 - 0.03/tau*)^4.5. Setting W* = 0.002:
  (1 - 0.03/tau*) = (0.002/11.2)^(1/4.5) = exp(ln(1.786e-4)/4.5) = exp(-8.630/4.5) = exp(-1.918) = 0.1469, so
  tau*_r = 0.03/0.8531 = 0.0352 and the law is W* = 11.2 (1 - 0.853/phi)^4.5. That is exactly the Parker and
  Klingeman (1982) function READ in F4 (Eq. 21 of the BAGS manual: 11.2 [1 - 0.853/phi]^4.5), so the constants
  11.2, 4.5 and 0.03 are mutually consistent with a verified source. Note what this means: Parker (1979) has a
  hard zero at tau* = 0.03 (phi = 0.853), but the contact with zero is of order 4.5, so the value and the first
  four derivatives vanish there. It is a threshold law that is already smooth (C4) at its threshold.
- Parker, Klingeman and McLean (1982) and Parker and Klingeman (1982): READ only through the BAGS manual (F4).
  Whether the originals define W*_r as 0.002 while the fitted function passes through 0.0025 at phi_50 = 1, and
  the Oak Creek phi range, were not checked in the originals.
- Wilcock and Kenworthy (2002), two-fraction, from recall: W*_i = 0.002 phi^7.5 for phi < phi';
  W*_i = A (1 - chi/phi^0.25)^4.5 for phi >= phi'; laboratory A = 70, chi = 0.908, phi' = 1.19; field A = 115,
  chi = 0.923, phi' = 1.27. UNVERIFIED (WRR 38(10), 1194; a search did not surface the constants). Consistency
  check at phi' = 1.19 (laboratory): low branch 0.002 * 1.19^7.5 = 0.002 * exp(7.5 * 0.17395) = 0.002 * 3.686 =
  0.00737; high branch 1.19^0.25 = 1.04445, 0.908/1.04445 = 0.86936, 1 - 0.86936 = 0.13064, ln = -2.0353, times
  4.5 = -9.159, e^-9.159 = 1.053e-4, times 70 = 0.00737. The recalled constants join exactly, which they would
  not do by accident. The primer (F1, READ) gives the gravel reference Shields number falling from 0.045 to
  about 0.01 with sand content, from this paper and Wilcock (1998).
- Recking (2013), from recall: Phi = 14 tau*^2.5 / [1 + (tau*_m/tau*)^4], with tau* on D84, and
  tau*_m = (5 S + 0.06) (D84/D50)^(4.4 sqrt(S) - 1.5). UNVERIFIED. What I did read (Rickenmann 2026, Earth Surf.
  Dynam. 14, 115-139, HTML page, through the fetch tool's summary): the Recking form has constants "A = 14,
  alpha = 2.5, beta = 4", uses D84, has a reference stress that depends on S and D84/D50, and "was developed in
  such a way that it can be linked to bedload measured in narrow flumes in the absence of any bed form". With
  those three constants the law is continuous with no threshold: Phi tends to 14 tau*^6.5/tau*_m^4 at low
  stress (exponent 6.5) and to 14 tau*^2.5 at high stress. Recking (2013) is in J. Hydraul. Eng. 139(1) per one
  search summary; another summary placed a 2013 Recking paper in JGR 118(3) (that is "An analysis of
  nonlinearity effects on bed load transport prediction"). Recking et al. (2008) was not found or read.
- Einstein (1950) in its usual form, from recall: 1 - (1/sqrt(pi)) * integral from (-B* Psi - 1/eta_0) to
  (B* Psi - 1/eta_0) of exp(-t^2) dt = A* Phi/(1 + A* Phi), with A* = 43.5, B* = 0.143, eta_0 = 0.5. UNVERIFIED.
  Ancey (2020), READ (F5), gives the same structure with a1 = 0.156, a2 = 2.0, alpha = 1/27.
- Wu and Yang (2004), Kleinhans and van Rijn (2002), Grass (1970), Bose and Dey (2013): not read. Only what Li
  et al. say of the family is recorded (F7, F10): Gaussian (Einstein; Cheng and Chiew), lognormal (Wu and Lin;
  Wu and Chou), two-sided exponential (Bose and Dey). Distribution parameters for the lognormal and
  exponential cases were not found. Kleinhans and van Rijn's and Grass's parameters: not found, not stated here.

## Comparison table: steepness of the low branch

Each law is evaluated at x = 0.5, 0.8, 1.0, 1.2 and 2.0 times its own reference stress and divided by its value
at x = 1. For the W*-type laws the reference is where the law is anchored (phi = 1); the q* ratio is the W*
ratio times x^1.5 (x^1.5 = 0.3536, 0.7155, 1, 1.3145, 2.8284). All arithmetic is by hand (natural logs:
ln 0.5 = -0.69315, ln 0.8 = -0.22314, ln 1.2 = 0.18232) and should be re-run numerically before use.

Arithmetic.

- Parker (1990), omega = 1. x = 0.5: 0.5^14.2 = exp(-9.8427) = 5.31e-5. x = 0.8: exp(14.2 * -0.22314) =
  exp(-3.1686) = 0.0421. x = 1.2 (middle branch): exp(14.2 * 0.2 - 9.28 * 0.04) = exp(2.4688) = 11.8.
  x = 2.0 (top): 11.9 * (1 - 0.4265)^4.5 = 11.9 * exp(4.5 * ln 0.5735) = 11.9 * exp(-2.502) = 11.9 * 0.0819 =
  0.975; divided by 0.00218 = 447.
- PKM (1982) as in BAGS: low and middle branches identical in shape to Parker (1990), so 5.31e-5, 0.0421, 11.8
  (the original 1982 law is zero at x = 0.5 and 0.8). x = 2.0: 11.2 * (1 - 0.411)^4.5 = 11.2 * exp(4.5 *
  ln 0.589) = 11.2 * exp(-2.382) = 11.2 * 0.0924 = 1.03; divided by 0.0025 = 414.
- Wilcock (2001) gravel: x = 0.5, 0.8 as Parker (1990). x = 1.2: 11.2 * (1 - 0.846/1.2)^4.5 = 11.2 * 0.295^4.5 =
  11.2 * exp(-5.4935) = 11.2 * 0.004113 = 0.0461; / 0.0025 = 18.4. x = 2.0: 11.2 * 0.577^4.5 = 11.2 *
  exp(-2.4746) = 11.2 * 0.0842 = 0.943; / 0.0025 = 377.
- Wilcock and Crowe (2003): x = 0.5: 0.5^7.5 = 1/181.0 = 0.00552. x = 0.8: exp(7.5 * -0.22314) = exp(-1.6736) =
  0.188. x = 1.2: exp(7.5 * 0.18232) = exp(1.3674) = 3.93. x = 2.0 (top): 14 * (1 - 0.894/1.41421)^4.5 = 14 *
  0.36785^4.5 = 14 * exp(-4.500) = 14 * 0.01111 = 0.1555; / 0.002 = 77.7.
- Paintal (1971), as W* = 6.6e18 theta^14.5 about theta_r = 0.0328: x = 0.5: 2^-14.5 = 4.32e-5. x = 0.8:
  exp(14.5 * -0.22314) = exp(-3.2356) = 0.0393. x = 1.2: exp(14.5 * 0.18232) = exp(2.6437) = 14.1. x = 2.0 is
  theta = 0.066, outside the range of the law as van Rijn states it (0.01 to 0.05); not evaluated. (In q*, the
  exponent is 16: 1.53e-5, 0.0281, 1, 18.5.)
- Cheng (2002), about theta_r = 0.0319 where W* = 0.002: W*/W*_r = exp(-8.780 (x^-1.5 - 1)). x = 0.5:
  exp(-8.780 * 1.8284) = exp(-16.05) = 1.07e-7. x = 0.8: exp(-8.780 * 0.3975) = exp(-3.490) = 0.0305. x = 1.2:
  exp(8.780 * 0.2393) = exp(2.101) = 8.17. x = 2.0: exp(8.780 * 0.6464) = exp(5.676) = 292.
- Wong and Parker (2006), Eq. 24, W* = 3.97 (1 - 0.0495/tau*)^1.5. Reference: W* = 0.002 gives
  (1 - 0.0495/tau*) = (5.038e-4)^(2/3) = exp(-7.593 * 2/3) = exp(-5.062) = 0.00633, tau*_r = 0.0495/0.99367 =
  0.04982 (0.6 percent above the threshold). x = 0.5 and 0.8: zero. x = 1.2: tau* = 0.05978, 1 - 0.8281 =
  0.1719, ^1.5 = 0.0713, * 3.97 = 0.283; / 0.002 = 142. x = 2.0: tau* = 0.09963, 1 - 0.4968 = 0.5032, ^1.5 =
  0.3569, * 3.97 = 1.417; / 0.002 = 708.
- Parker (1979) (formula UNVERIFIED, see F11), W* = 11.2 (1 - 0.853/x)^4.5: zero at x = 0.5 and 0.8 (threshold
  at x = 0.853). x = 1.2: 11.2 * 0.2892^4.5 = 11.2 * exp(-5.583) = 11.2 * 0.00376 = 0.0421; / 0.002 = 21.0.
  x = 2.0: 11.2 * 0.5735^4.5 = 11.2 * 0.0819 = 0.918; / 0.002 = 459.
- Recking (2013) (formula UNVERIFIED), about tau*_m: Phi/Phi(tau*_m) = 2 x^2.5/(1 + x^-4). x = 0.5: 2 * 0.1768/17
  = 0.0208. x = 0.8: 2 * 0.5724/3.441 = 0.333. x = 1.2: 2 * 1.5774/1.4823 = 2.13. x = 2.0: 2 * 5.657/1.0625 =
  10.6. Divided by x^1.5 for the W* ratio: 0.0588, 0.465, 1.62, 3.76.

W* (or the law's own transport variable) relative to its value at the reference stress:

| Relation | variable | x = 0.5 | 0.8 | 1.0 | 1.2 | 2.0 | low-branch exponent on stress | status |
|---|---|---|---|---|---|---|---|---|
| Parker (1990) surface | W* | 5.3e-5 | 0.042 | 1 | 11.8 | 447 | 14.2 | SECONDARY (BAGS manual) |
| PKM (1982), BAGS form | W* | 5.3e-5 (orig. 0) | 0.042 (orig. 0) | 1 | 11.8 | 414 | 14.2 (added) | SECONDARY |
| Wilcock (2001) gravel | W* | 5.3e-5 | 0.042 | 1 | 18.4 | 377 | 14.2 | SECONDARY |
| Wilcock and Crowe (2003) | W* | 5.5e-3 | 0.19 | 1 | 3.93 | 77.7 | 7.5 | READ in paper |
| Paintal (1971) | W* | 4.3e-5 | 0.039 | 1 | 14.1 | out of range | 14.5 (16 on q*) | SECONDARY (van Rijn) |
| Cheng (2002) | W* | 1.1e-7 | 0.031 | 1 | 8.2 | 292 | local, 13.2 at x = 1 | SECONDARY (van Rijn) |
| Wong and Parker (2006) Eq. 24 | W* | 0 | 0 | 1 | 142 | 708 | none (zero below 0.994) | READ in paper |
| Parker (1979) | W* | 0 | 0 | 1 | 21.0 | 459 | none (zero below 0.853) | UNVERIFIED formula |
| Recking (2013) | W* | 0.059 | 0.47 | 1 | 1.62 | 3.76 | 5 (6.5 on Phi) | UNVERIFIED formula |
| Cheng and Chiew (1998) lifting probability | P_L | 3.4e-4 | 0.16 | 1 | 3.1 | 23 | about 8 near x = 1 | SECONDARY (Li et al.) |
| van Rijn / Deltares fraction of bed moving | fraction | (0.002 at 0.4; 0.02 at 0.6) | 0.2 | 1 | none | none | about 7 | READ (van Rijn note) |

The same in q* (multiply by x^1.5), for the laws most likely to be used:

| Relation | x = 0.5 | 0.8 | 1.0 | 1.2 | 2.0 |
|---|---|---|---|---|---|
| Parker (1990) | 1.9e-5 | 0.030 | 1 | 15.5 | 1265 |
| Wilcock and Crowe (2003) | 2.0e-3 | 0.134 | 1 | 5.16 | 220 |
| Paintal (1971) | 1.5e-5 | 0.028 | 1 | 18.5 | out of range |
| Cheng (2002) | 3.8e-8 | 0.022 | 1 | 10.7 | 825 |
| Wong and Parker (2006) | 0 | 0 | 1 | 186 | 2003 |
| Recking (2013), about tau*_m (Phi) | 0.021 | 0.33 | 1 | 2.13 | 10.6 |

(Products: Parker 5.31e-5 * 0.3536 = 1.88e-5; 0.0421 * 0.7155 = 0.0301; 11.8 * 1.3145 = 15.5; 447 * 2.8284 =
1265. Wilcock and Crowe 0.00552 * 0.3536 = 1.95e-3; 0.188 * 0.7155 = 0.134; 3.93 * 1.3145 = 5.16; 77.7 * 2.8284
= 220. Cheng 1.07e-7 * 0.3536 = 3.8e-8; 0.0305 * 0.7155 = 0.0218; 8.17 * 1.3145 = 10.7; 292 * 2.8284 = 825.
Wong and Parker 142 * 1.3145 = 186; 708 * 2.8284 = 2003.)

Reading of the table (measurement, not interpretation): at half the reference stress, the laws that are
nonzero give between 5.5e-3 (Wilcock and Crowe) and 1e-7 (Cheng) of the reference W*, with the Parker and
Paintal group at about 5e-5. At 0.8 of the reference they give 0.03 to 0.19. The published low-branch
exponents on W* fall in two groups: about 14 to 14.5 (Parker 1990; Paintal) and 7.5 (Wilcock and Crowe;
Wilcock and Kenworthy). The Wong and Parker law rises from W* = 0.002 to 0.28 (a factor of 142) between its
reference stress and 1.2 times it, where the continuous laws rise by 4 to 18.

## Transition width: numbers gathered

| Quantity | Value | Source and status |
|---|---|---|
| Reference transport rate that defines tau_r | W* = 0.002 | READ: primer p. 27, 30; Wilcock and Crowe p. 123 |
| tau_r against tau_c for an MPM-type law | tau_c = 0.996 tau_r (coefficient 8); 0.994 (coefficient 3.97, my arithmetic) | READ: primer Eq. 2.25 |
| Lowest phi with flume transport data, mixed sand and gravel | about 0.5 to 0.7, at W* about 2e-5 to 1e-4 | READ off Fig. 6, Wilcock and Crowe (approximate) |
| Lower limit of the 1982 Oak Creek fit | phi_50 = 0.95 (W* = 0 below, original) | SECONDARY: BAGS manual p. 12 |
| Paintal's range of measurable transport, uniform gravel | theta = 0.01 to 0.05 (van Rijn); 0.007 to 0.06 (UNVERIFIED) | SECONDARY / UNVERIFIED |
| Fraction of bed surface moving at 0.4, 0.6, 0.8, 1.0 of Shields | 0.1, 1, 10, 50 percent | READ: van Rijn note p. 3 (Deltares 1972) |
| Instantaneous lifting probability at the Shields threshold | about 0.6 percent (0.8 percent by my arithmetic at theta = 0.05, C_L = 0.25) | SECONDARY: Li et al. p. 4, Eq. 19 |
| Near-bed velocity fluctuation, rough-bed open channel | sigma_u = 2 u*, u_b = 5.52 u*, CV = 0.36, normal | SECONDARY: Li et al. p. 10-11 (Cheng and Chiew; Kironoto and Graf) |
| Einstein's lift fluctuation | normal; a2 = 2.0, that is sigma of lift = half its mean (eta_0 = 0.5, recall) | READ: Ancey p. 3 (a2); UNVERIFIED (eta_0) |
| Reference Shields number of gravel against surface sand fraction, flume | 0.036 falling to 0.021: tau*_rm = 0.021 + 0.015 exp(-20 F_s) | READ: Wilcock and Crowe Eq. 6 |
| Reference Shields number of gravel against bed sand content, lab and field | 0.045 falling to about 0.01, mostly between 10 and 30 percent sand | READ: primer p. 36 |
| Field reference Shields numbers, cobble and boulder streams (W* = 0.002) | 0.01 to 0.12, mean about 0.047 | READ in van Rijn note pp. 5-6; SECONDARY for Mueller et al. (2005) |
| Reference Shields numbers of the Parker family | 0.0876 (substrate D50), 0.0386 (surface D_sg), Oak Creek | SECONDARY: BAGS manual |
| Hiding exponent b in tau_ri proportional to D_i^b (0 = equal mobility, 1 = Shields) | 0.018 (PK, substrate); 0.0951 (Parker 1990, surface); 0.12 below and 0.67 above the mean size (Wilcock and Crowe) | SECONDARY (BAGS manual) for the first two; READ (Wilcock and Crowe Eqs. 3-4); see note below |
| Scatter of fractional transport about the Wilcock and Crowe curve | 56 percent within a factor of 2; 87 percent within a factor of 5 | READ: p. 124 |
| Predictive skill of bed-load formulas in general | not better than one order of magnitude | READ: Ancey (2020) abstract |

Note on hiding exponents, to avoid a sign or convention error: the BAGS manual writes Parker (1990) as
phi_i = omega phi_sg (D_i/D_sg)^(-0.0951) (Eq. 12) and Parker and Klingeman as a function of
(tau*_50/tau*_r50) (D_50/D_i)^0.018 (primer Eq. 4.1) or [1 - 0.853 (tau*_r50/tau*_50) (D_i/D_50)^beta],
beta = 0.018 (BAGS Eq. 21). In both the dimensional stress tau is common to all sizes, so these exponents (0.0951
and 0.018) are the exponents of the dimensional reference stress on grain size: tau_ri proportional to
D_i^0.0951 (Parker 1990) and D_i^0.018 (Parker and Klingeman). The primer's Fig. 2.7 shows exactly this: PK and
P90 nearly flat, Wilcock and Crowe rising with exponent 0.67 above the mean size and 0.12 below. The
corresponding exponents on the reference Shields number are b - 1 (for example -0.905 for Parker 1990).

## Field scale against flume

- The Parker family (PKM, PK, Parker 1990) rests on one field site, Oak Creek, Oregon (Milhous 1973), a small
  armored gravel-bed stream; the primer says these are "best applied to small gravel-bed streams with a modest
  sediment supply in a humid environment, similar to Oak Creek" (p. 47). The surface relation was not fitted to
  surface data at high flow: it was obtained "by inverting the PKM transport function" with one low-flow
  surface size distribution (primer pp. 47-48; Wilcock and Crowe p. 121).
- Wilcock and Crowe (2003) rests on 48 flume runs with measured surface composition, depth 0.09 to 0.12 m,
  recirculating flume. It is the only relation here whose low branch (exponent 7.5) is fitted to many
  observations below the reference stress (down to phi about 0.5 to 0.7).
- Wong and Parker (2006) rests on flume, plane-bed, uniform gravel (3 to 29 mm), with all data above
  tau* about 0.057 and q* above about 2e-3; nothing constrains it near or below its fitted threshold.
- Paintal's 16th power is flume, uniform coarse material (sizes UNVERIFIED).
- At field scale the reference stress itself varies more than the transition is wide: 0.01 to 0.12 across
  mountain streams (factor 12), 0.045 to 0.01 with sand content (factor 4.5), against a low-branch e-folding
  width of 1/14.2 = 7 percent (Parker) to 1/7.5 = 13 percent (Wilcock and Crowe) of the reference stress.
- A reach-averaged law applied to a section with spatially varying stress or grain size averages a steep
  function; the Recking form, built for reach averages on D84, has the gentlest low branch here (exponent 6.5
  on Phi, formula UNVERIFIED). The lower exponent in Wilcock and Crowe than in Parker (1990) or Paintal goes
  with a mixture including sand as against gravel alone or uniform gravel, but I did not find a source that
  states the cause.
- The BAGS manual's own rationale for a positive low branch is numerical as well as physical: the phi^14.2
  tail "has the advantage of giving positive bed load transport rates for all flow conditions" (p. 12).

## Hypotheses for the model (interpretation, not measurement; for Andy to judge)

These are my reading of the above and are untested.

1. The cheapest published continuous form is the Parker (1990) or Wilcock and Crowe structure: a power law
   W* = W*_r phi^m below a join, with m between 7.5 and 14.2 and W*_r = 0.002, matched in value and slope to
   the upper branch. Both published joins are C1 (checked by hand in F3 and F4).
2. Wong and Parker's Eq. 24 cannot be the upper branch all the way down, because its slope
   d ln W*/d ln phi = 1.5 * (c/tau*)/(1 - c/tau*) grows without bound toward the threshold. A power-law tail
   of exponent m joins it in slope where 1.5 r/(1 - r) = m with r = 0.0495/tau*, that is r = m/(m + 1.5):
   for m = 7.5, r = 0.8333, tau* = 0.0594 (1.2 times the threshold), where W* = 3.97 * (0.1667)^1.5 = 3.97 *
   0.06804 = 0.270; for m = 14.2, r = 0.9045, tau* = 0.0547 (1.105 times the threshold), where W* = 3.97 *
   (0.0955)^1.5 = 3.97 * 0.02951 = 0.117. In both cases the join sits at a W* of 0.1 to 0.3, which is the
   bottom of the Wong and Parker data (W* about 0.15 at their smallest q*), so such a tail would replace the
   threshold law only where it has no data. The tail's value at the old threshold would be
   0.270 * (1/1.2)^7.5 = 0.270 * 0.2548 = 0.069 (m = 7.5) or 0.117 * (1/1.105)^14.2 = 0.117 * exp(-14.2 *
   0.0998) = 0.117 * 0.2424 = 0.028 (m = 14.2), and at half the threshold 0.270 * (0.5/1.2)^7.5 = 0.270 *
   exp(7.5 * -0.8755) = 0.270 * 1.41e-3 = 3.8e-4 (m = 7.5).
3. Those tail values at the threshold (W* of 0.03 to 0.07) are 14 to 35 times the conventional reference rate
   0.002. So a slope-matched tail on Wong and Parker implies a reference Shields number (at W* = 0.002) well
   below 0.0495: for m = 7.5, phi = (0.002/0.270)^(1/7.5) = exp(-4.905/7.5) = 0.520 of the join, tau*_r =
   0.0309; for m = 14.2, (0.002/0.117)^(1/14.2) = exp(-4.069/14.2) = 0.751, tau*_r = 0.0411. Both lie inside
   the published range of gravel reference Shields numbers (0.021 to 0.045), which is a consistency check on
   the construction, not a fit.
4. Alternatives with one formula and no join: Cheng (2002) type Phi = a theta^1.5 exp(-b/theta^1.5), which
   tends to an MPM-like 1.5 power at high stress (with a = 3.97 it would tend to Wong and Parker without the
   offset), or the convolution of the threshold law with a normal or lognormal distribution of stress
   (Kalinske's form, F5), with the coefficient of variation as the single width parameter (0.36 on velocity is
   the one sourced number here).
