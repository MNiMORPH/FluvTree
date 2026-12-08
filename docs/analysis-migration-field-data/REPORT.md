COMPLETE

# Field values of Xi (Wickert et al., 2013, Eq. 29): report

Second session, 2026-11-27. Numbers and provenance are in `rivers.csv`; every source checked, dead ends included,
is in `SOURCES.md`. Every number below is pasted from `xi_output.txt`, `report_numbers_output.txt`,
`real_lookup_output.txt` or `usgs_depth_output.txt`, or is a product of two such numbers that is written out in the
`notes` cell of its row. Sections marked *interpretation* are my reading and have not been tested.

## What the database holds

`rivers.csv` has 13 rows for 8 rivers; 11 rows give Xi from a bed-load or bed-material flux, 1 more (Minnesota) gives
Xi from suspended sand only, and 1 (Red Deer) is kept without Xi because its flux was inferred from its migration.

Xi = P (1 - lambda_p) b h / Q_s,solid, with lambda_p = 0.35 in every row. The laboratory range, as tabulated in the
2013 paper, is 0.06 to 1.02; `xi.py` reproduces that table before it reads the field rows.

| river, reach | planform | P (m/yr), what it is | b (m) x h (m), what it is | Q_s solid (m3/yr), what it is | Xi | bed share of load |
|---|---|---|---|---|---|---|
| Fraser, Cheam and Rosedale reaches at Agassiz | wandering gravel | 4.49, eroded island and floodplain area per reach length, 1943–1971 | 512 x 6.6, gauge section at the mean annual flood | 65,660, MEASURED bed load, 1967–1982 | 0.15 | 0.0100 |
| Tanana, E. Fairbanks | braided gravel and sand | 13, vegetated land lost per river-axis length, 1984–2017 (Fig. 5 of Brown et al., digitized) | 365 x 2.22, gauge section, Q > 700 m3/s | 112,453, MEASURED bed load, 1974–79 | 0.061 | 0.0142 |
| Tanana, E. Fairbanks, same reach | braided | 8.49, land turned to water per channel length, 2002–2019 (Langhorst and Pavelsky) | same | same | 0.0398 | 0.0142 |
| Tanana, W. Fairbanks | wandering | 7.9, as the first Tanana row | same section | 121,132, MEASURED bed load at Fairbanks, 1974–79 | 0.0344 | 0.0132 |
| Jamuna, Bangladesh | braided sand | 208, floodplain lost at the outer banks per river length, 1984–1992 | 11,000 x 5, braid BELT and a quoted flow depth | 75,698,113, sand load (34 % of 590 Mt/yr); all second-hand | 0.0982 | 0.3400 |
| Sacramento, RM 195–170, flux at Hamilton City / Butte City | meandering gravel and sand | 5.03, area between centerlines per channel length, Red Bluff to Colusa, 1952–2007 | 315 x 4.7, bankfull, reach mean | 40,000 / 141,887, MODELED bed-material flux | 0.121 / 0.0341 | – |
| Sacramento, RM 170–144, flux at Butte City / Colusa | meandering | 5.03, same | 210 x 6.3 | 141,887 / 7,170, MODELED | 0.0305 / 0.603 | – |
| Powder, Moorhead to Broadus | meandering sand and gravel | 1.88, eroded bank area per channel length, 1939–1978 | 59 x 1.89, gauge section near bankfull | 16,315, FORMULA share (1.7 %) of a rounded load | 0.00835 | 0.0170 |
| Chippewa at Durand | sand bed, island-braided | 1.30, land turned to water per channel length, 2001–2018 (Langhorst and Pavelsky) | 344 x 3.11, gauge section at 49,000 ft3/s | 224,072, MEASURED bedload and "unmeasured load", 1974–83 | 0.00404 | 0.6100 |
| Minnesota below Mankato | meandering sand | 0.38, centerline migration, 1938–2008 | 107 x 5 | none; suspended sand only | (0.000784) | – |

Rows with Xi: 11; minimum 0.00404, median 0.0398, maximum 0.603; 5 of the 11 lie inside the laboratory range.

## What changed in this session

1. **Fraser River is now a complete row, and it is the pairing the review asked for**: a measured bed load (Water
   Survey of Canada, 110 measurements in 1968–1976, annual loads 1967–1982) with a reach-mean erosion rate (eroded
   area per reach length) on the same reach, in adjoining periods that overlap by five years. Both come from one
   document, the 1990 field guide of Church, McLean and others, which the first session could not open; the server
   needs a cookie and a referer. Xi = 0.15. The same guide carries its own check of the idea behind Xi: eroded gravel
   volume per unit length times the 2.8 km spacing of deposition zones gives 0.8e5 m3/yr against 1.0e5 measured.
2. **Tanana: the site value replaces the six-site range.** Fig. 5 of Brown et al. (2020), digitized, puts E. Fairbanks
   at 0.128 km2/yr per 10 km, the highest of the six bars; the 8 m/yr end of the range belongs to Holy Cross and
   W. Fairbanks. Xi = 0.061 (0.042 to 0.078 over the confidence interval of the source). A W. Fairbanks row was added.
3. **Sacramento: fluxes re-confirmed** (106, 376, 19 kt/yr; working URL recorded) and the migration replaced by a
   true reach mean, 5.03 m/yr (Larsen, 2010), cross-checked by 4.2 ± 0.1 m/yr (Micheli et al., 2004). No measured
   annual bed load exists for this reach in what I opened; the flux stays a model result.
4. **Langhorst and Pavelsky (2023) is feasible and was used.** Its `ERate` is eroded area per unit channel length per
   year in m/yr: the identity ERate = EDiff / (length with data x years) holds with a median ratio of 1.006 over
   24,140 reaches. Reaches are SWORD v09 reaches, and the 128 MB attribute table carries their centroids, so the
   351 MB geometry is not needed. It covers the Tanana and the Chippewa among the database rivers; the Fraser has no
   value, and the Sacramento, Minnesota and Powder are absent (its lower limit of width is 150 m). `real_lookup.py`
   does the lookup.
5. **Chippewa completed** with that erosion rate and with width and depth from `usgs_depth.py`. Xi = 0.00404.
6. **Jamuna added**, every number second-hand from one review chapter. Xi = 0.0982, order of magnitude only.

## Comparison with the laboratory range (interpretation)

The rows that rest on a measured bed load and an area-per-length erosion rate are the Fraser (0.15) and the three
Tanana rows (0.034 to 0.061). They sit at the bottom of the laboratory range, 0.06 to 1.02, or just below it. The two
smallest values, Powder (0.008) and Chippewa (0.004), are the two rows with the weakest inputs, and the Sacramento
spans 0.03 to 0.6 only because its modeled flux changes 20-fold along the reach.

Three things push the field values low against the experiments, and they should be weighed before the offset is
read as physics. (1) Every field P counts floodplain or vegetated land lost; the experiments counted all planform
change, bars included. (2) Field P is a net change over years to decades, which misses erosion that was refilled
within the interval; the two E. Fairbanks rows differ by a factor of 1.5 (13 m/yr summed over eight or nine
intervals against 8.5 m/yr from one 17-yr interval), although their two methods also differ in what they count.
(3) The review found that Table 2 of the paper forms Xi without the (1 - lambda_p) factor of Eq. 29. If the
tabulated Q_s is a solid volume, the laboratory values under the formula used here are 0.61 times the printed ones
(0.037 to 0.62), and the Tanana rows then lie inside the range.

## What Xi appears to follow (interpretation)

With eight rivers and mixed methods, none of this is established.

- **Bank material and vegetation, weakly.** The gravel-bed rivers with noncohesive banks and measured loads
  (Fraser, Tanana) give 0.03 to 0.15. The sand-bed rivers with fine, vegetated floodplains (Powder, Chippewa,
  Minnesota) give values ten times smaller, but those are also the rows with the poorest flux or migration.
- **Share of bed load in the total load: no relation that I can see.** The bed share is 0.01 on the Fraser
  (Xi 0.15), 0.014 on the Tanana (0.04 to 0.06), 0.017 on the Powder (0.008), and 0.61 on the Chippewa (0.004).
  What matters more is which flux is entered: Xi with bed load plus suspended load is 0.0015 for the Fraser and
  0.0009 for the Tanana, far outside the laboratory range, so the bed-material load, and not the total load, is
  the flux that scales the migration. On sand-bed rivers the bed-material load travels mostly in suspension and a
  bed-load figure understates it; the Chippewa "unmeasured load" and the Jamuna sand load are the two rows that
  include some of it.
- **Planform: no clear ordering.** Braided (Tanana 0.04 to 0.06, Jamuna 0.10), wandering (Fraser 0.15, Tanana W
  0.03) and meandering with the flux at the head of the reach (Sacramento at Hamilton City, 0.12) overlap.
- **Geometry, after Neill (1971).** If the bed-material flux equals the volume eroded from the bank over half a
  meander wavelength, Xi = b / (lambda/2), a number set by planform alone. Where a source gives the length scale:
  Sacramento, b / L = 0.30 and 0.20 with L = 1,036 m (mean half wavelength), against Xi of 0.12 and 0.03 with the
  fluxes at the upstream ends of the two segments; Fraser, b / L = 0.18 with L = 2,800 m (spacing of deposition
  zones), against Xi = 0.15. The reading also says why Xi should not be far above 1: the step length of bed
  material cannot be much shorter than the channel is wide. The Fraser is the one place in the database where the
  geometric reading meets a measured flux, and there it holds to within 20 %. On the Sacramento the geometric
  number is 2.5 to 7 times the Xi from the modeled flux; either the model flux is high, or bank height times
  migration over half a wavelength does not supply the whole bed-material load there.

## Weaknesses

- Only the Fraser and the Tanana pair a measured bed load with an area-based erosion rate, and neither has both
  over the same years (Fraser: 1943–1971 against 1967–1982; Tanana: 1984–2017 against 1974–79).
- Width and depth are a single gauge section on four rivers (Fraser, Tanana, Powder, Chippewa). The product b h is
  then a flow area at one place and one chosen discharge. The discharge is my choice in each case (mean annual
  flood on the Fraser, Q > 700 m3/s on the Tanana, within 25 % of a published reference flow on the Powder and the
  Chippewa), and Xi scales with it: the Fraser gives 0.091 at the long-term mean flow in place of 0.15.
- Grain density 2,650 kg/m3 is assumed in every conversion from mass, and lambda_p = 0.35 in every row.
- The Chippewa erosion (22 m in 17 yr) is below one Landsat pixel; the paper behind that data set could not be
  opened, so what it does about stage differences between the two images is unchecked.
- The Jamuna row is second-hand throughout and uses the belt width with a quoted depth.
- The Sacramento flux is a model; the Powder flux is a formula share of a rounded number.
- No 1970s bank-recession rate for the Tanana was obtained: DTIC, which holds the CRREL reports, was under
  maintenance.

## Best remaining candidates

1. **Fraser, 1949–1999**: Ham (2005), Church, Ham and Weatherly (2001) and McLean and Church (1999) hold erosion
   areas and a bed-material budget from the same surveys, by sub-reach. UBC blocks automated access; a person with
   a browser can open them. This would give the first same-period, same-survey Xi, and several of them along one
   river.
2. **Tanana, 1970s to 1980s**: CRREL Special Report 84-37 (DTIC ADA167790) with the Gatto and Riley and the Collins
   appendices; Collins (1990, CRREL Report 90-4); Neill (1984), "Bank erosion versus bedload transport in a gravel
   bed river", whose title names this exact pairing (not opened).
3. **Duchesne River** (Gaeuman, Schmidt and Wilcock, 2003, 2005) and **Chilliwack River** (Ham and Church, 2000):
   gravel budgets and planform change from the same photographs. Paywalled here.
4. **The same-method route**: `real_lookup.py` with `usgs_depth.py` gives erosion, width and depth for any gauge
   wider than 150 m with a bed-load record (Chippewa near Pepin and Wisconsin at Muscoda from Rose, 1992; the
   Yukon). It needs one decision first: which reference flow defines b and h.
5. **Braided rivers with DEM differencing** (Waimakariri, Rees, Sunwapta), which would give an areal turnover that
   includes bars, the closest analog of the laboratory P. Not reached in either session.

## Two things to know about the files

- `rivers.csv` is ignored by git (`.gitignore` line 165, `*.csv`) and is in no commit, b824ff6 included. The
  database exists only in the working tree.
- `VERIFICATION.md` reviewed the 11 rows of the first session. Its Tanana range (0.0375 to 0.061), its "no row yet
  pairs a measured bed-material flux with a reach-mean migration rate" and its "at or below the bottom of the
  laboratory range" are superseded by the rows above; its two open checks (Singer and Dunne tables; a rerun of the
  Powder query) were done and both confirm the first session.

---

**Summary.** The database now gives Xi for eight natural rivers, and the two that rest on a measured bed load and an
area-based erosion rate, the Fraser gravel reach (0.15) and the Tanana near Fairbanks (0.034 to 0.061), fall at the
bottom of the laboratory range of 0.06 to 1.02 or just under it. The Fraser value agrees with the geometric reading
of Neill (1971), channel width over the step length of bed material (0.18), and the measured-load rows show that the
bed-material load, not the total load, is the flux that scales migration. Values below 0.01 (Powder, Chippewa) come
from the weakest inputs and should not be read as the low end of a range. The global Landsat erosion data set of
Langhorst and Pavelsky supplies erosion in m/yr for any river wider than 150 m, which opens a same-method route to
more rows. The decisive missing piece is a same-period, same-survey pair, and the Fraser theses hold it.
