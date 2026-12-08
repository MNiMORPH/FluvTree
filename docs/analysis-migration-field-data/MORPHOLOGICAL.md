STATUS: COMPLETE

# Morphological methods as a source of Xi (third search, 2026-11-27)

`rivers.csv` now holds the first Xi in which the bed-material flux and the lateral erosion come from the SAME
surveys over the SAME period: Fraser River, Agassiz to Mission, 1952–1984 (McLean and Church, 1999), Xi = 0.062
with the flux from the 32-yr sediment budget and 0.0545 with the sampled bed load at the head of the same reach.
Six rows were added (19 rows, 11 rivers: three Fraser rows, and incomplete rows for the Chetco, the Waimakariri and
the Ob'); the 13 earlier rows are byte-identical. New rows are written by
`morph_rows.py` (output in `morph_rows_output.txt`), Xi by `xi.py` (`xi_output.txt`); every number below is pasted
from one of those two outputs or is quoted from the source named beside it. Sources tried, dead ends included:
`SOURCES.md`, section "Third search: morphological methods".

## 1. Did any existing sediment discharge come from a morphological method?

**No row that yields a Xi did.** The reading in the task is confirmed against `rivers.csv` (field `bedload_method`
of each of the 13 rows) and `SOURCES.md`:

| rows (before this search) | flux as stated in the row | class |
|---|---|---|
| Sacramento, 4 rows | "MODEL estimate ... stochastic daily hydrology and calibrated transport formulae" (Singer and Dunne, 2006) | MODEL |
| Powder | "FORMULA estimate, not measured ... modified Meyer-Peter and Mueller", 1.7 % share of a rounded load | FORMULA |
| Chippewa | "MEASURED Helley-Smith bedload (1975-79) and modified-Einstein unmeasured load (1980-83)" | SAMPLED (part computed) |
| Tanana, 3 rows | "MEASURED bedload (Helley-Smith sampler)" with a rating over the flow-duration curve | SAMPLED |
| Fraser (1990 field guide) | "MEASURED bed load at the Agassiz gauge", 174,000 t/yr, 1967–1982 | SAMPLED |
| Jamuna | sand share (34 %) of the suspended-sediment yield, second-hand | share of suspended load |
| Minnesota | no bed-load number; suspended sand only | – |
| Red Deer (no Xi) | "NOT INDEPENDENT: Neill infers 750,000 ft3/yr ... from the migration rate itself" | MORPH-A, circular |

Two additions to that reading. (1) The one morphological number in the old database besides the Red Deer sat in
the `notes` of the Fraser row and in REPORT.md: the field guide's "morphologic" 0.8e5 m3/yr (eroded gravel per
unit length times a 2.8 km step), which is MORPH-A, and its "sediment budget" 1.2e5 m3/yr, which is MORPH-B; neither
entered a Xi. (2) The Chippewa "unmeasured load" for 1980–83 is a modified-Einstein computation, so that row is
sampled only in part. The existing rows were not edited; their method words (MEASURED, MODEL, FORMULA) stand, and
the new rows start `bedload_method` with SAMPLED, MORPH-A, MORPH-B or MORPH-C.

## 2. What was measured: morphological-method rows

Class A = planform only (eroded bank area x bank height x step length; circular for Xi). Class B = volumetric
budget integrated from a boundary. Class C = volume mobilized per unit length x a path length. READ = I read the
number in the source; AGENT = read by a reader agent in the source text or page image and not re-read by me;
SECONDARY = quoted by the source from another work.

| river, reach, period | class | flux and how obtained | bulk or solid; porosity | erosion or planform measure | b, h (flow) | provenance |
|---|---|---|---|---|---|---|
| Fraser, Agassiz to Mission, 45 km, wandering gravel; 1952–1984 | **B** | 4.012e6 m3 in 32 yr at the upstream end = 200,000 t/yr; DEM differencing of two complete bathymetric surveys in 28 cells + bank and island gravel (area x gravel thickness) + recorded mining; integrated upstream from Mission, where gravel flux is zero | bulk; source porosity 0.4 (1.6 t/m3) | 306 ha of floodplain and islands eroded (278 ha deposited) between the same two surveys | 512 m, 6.6 m (Agassiz gauge, mean annual flood) | READ, McLean and Church (1999), Table 1, Sect. 2–3 |
| same reach, upstream end; 1952–1984 | A | 170,000 t/yr (172,000 at reach 1): eroded island and floodplain area x gravel bank height upstream of each deposition zone | bulk, 1.6 t/m3 | the same erosion, by zone (Table 2 volumes) | – | READ, same, Tables 2–3 |
| Fraser, lower Herrling Island bend; 1967–1987 | A (Neill) | 150,000 t/yr; bank erosion volume of one bend taken as the bed load (180e3 m3/yr 1967–71, 20e3 1971–82, 180e3 1982–87) | bulk, 1.6 t/m3 | bank erosion areas from sequential photos x surveyed bank height | – | READ, same, Sect. 4, Table 3 |
| Fraser near Agassiz; 1943–1971 | A | 0.8e5 m3/yr: 28.4 m3 of gravel eroded per m of channel per yr x 2.8 km spacing of deposition zones | bulk, 1.6 t/m3 | eroded areas of the existing 1990-guide row (4.49 m/yr) | – | READ, Church et al. (1990), p. 49, Table 7 |
| Fraser at Agassiz; 1967–1986 | sampled | 227,000 t/yr gravel bed load (Water Survey of Canada sampling and rating) | mass | – | – | READ, McLean and Church (1999), Table 3 |
| Chetco, Oregon, 16 km of floodplain (18 km of channel), wandering gravel; 1995–2008 | **B, from planimetry** | 3,000–52,000 (1995–2000), 13,000–45,000 (2000–05), 113,000–197,000 (2005–08) m3/yr: net change of mapped bar area x reach-mean bar thickness, flow-adjusted, + mined volume, zero export to the ocean; "a minimum indication" | bulk; no porosity stated | "area of eroded bar" (bar or floodplain that became water) 152,000, 204,000, 102,000 m2 in the three intervals | not given (low-flow width 45–96 m; no reach depth) | READ (Table 7), Wallick et al. (2009); other fields AGENT |
| Chetco, head of reach; WY 1970–2008 | formula | 51,100 (Parker) and 73,900 (Wilcock–Crowe) m3/yr; 40,000–100,000 quoted | not stated | – | – | READ (text), same |
| Waimakariri at Crossbank, 3 km x 1 km, braided gravel; Feb–May 2000 and Feb 1999–Feb 2000 | **C** | 80,000 m3 in one flood and 109,000 m3 in the year: (265,000 m3 eroded, 340,000 m3 deposited)/3 km = 101 m3/m, x 790 m step between adjacent centers of erosion and deposition on the DEM of difference; "minimum" | bulk; none stated | volumes only; no eroded area in the source read | not given | READ, Hicks, Westaway and Lane (2003, NIWA article) |
| Waimakariri, same reach, long term | B | about 275,000 m3/yr from historical cross sections and gravel extraction (Carson and Griffiths, 1989) | not stated | – | – | SECONDARY (in the NIWA article) |
| Vedder, BC, 8 km; 9 yr | B | 36,600 ± 5,600 m3/yr into the reach, repeated cross sections, continuity | not stated in the abstract | none in the abstract | – | READ, abstract only, Martin and Church (1995) |
| Chilliwack, BC; 1952–1991, four periods | B, from planimetry | highest period 55,000 ± 10,000 m3/yr (1983–1991): mapped areal changes x bed-material depth, budget approach | not stated in the abstract | areal changes mapped at five dates (numbers in the paper) | – | READ, abstract only, Ham and Church (2000) |
| Duchesne, Utah, 16 km, meandering gravel; 1948–1997, five periods | B from planimetry, and C | change-polygon area x gravel thickness, summed upstream from zero flux at the gravel–sand transition; NEGATIVE at the head in two periods; routed alternative with fitted mean path lengths of 3.2, 3.8, 0.4, 4.0 (or 5.5), 1.0 half meander wavelengths per period | bulk; no porosity | eroded gravel VOLUMES per cell (no areas printed) | bankfull about 40–50 m, about 2 m | AGENT (Table 3 from a page image); path lengths, width, depth checked by me in the text; Gaeuman et al. (2003) |
| Feshie, Scotland, braided, about 0.7–1 km; four annual epochs 2003–2007 | storage change only (B without a boundary) | no flux: erosion 2269, 5681, 1856, 8806 m3; deposition 1156, 5138, 1288, 6774 m3 | bulk | areal turnover 15, 30, 17, 40 % of the reach per year; erosion areas 10,249, 14,690, 12,297, 22,085 m2 | not given | AGENT (Table 2 from a page image), Wheaton et al. (2013) |
| Sunwapta, Alberta, braided, about 100 m x 120 m; 2012–2013 | none in the field | no field flux; flume model: bedload (g/min) = 37.85 x planform-change area (m2) – 4.68, R2 0.82, ten runs | – | daily reworked area, largest 2,357.7 m2 | not given | AGENT, Middleton et al. (2018) and Middleton (2017) |
| Ob', Ogurtsevo to Novosibirsk, 36 km, sand bed with islands; 1901–04 chart against 1940–48 map | **B, from planimetry, closed with gauged suspended load** | bed ("channel facies") load at Novosibirsk 3.1 million m3/yr = mass-curve total 9.6 (suspended in 9.0 + tributaries 0.4 + bank and island erosion 0.6 – silting 0.4) – gauged suspended 6.5; "only some index of the probable trend" | deposit volume at a "volume-weight" of 2 t/m3; no porosity | mean bank washout 2.6 m/yr on a front of 36 km (100 % of the reach); islands 4.6 m/yr | 700–800 m ("about 1 km"); depth "1.4 to 5.3 m", stage not stated | Table 10 and prose READ (page image; OCR text); Table 9 entries AGENT; Popov (1962) |
| Ob', Novosibirsk to Kozhevnikovo, 170 km (180 and 186 km elsewhere in the source) | same | bed load in 3.1, out 2.9 million m3/yr | same | mean bank washout 4.5 m/yr on a front of 110 km | 0.5–2.0 km; no depth | Table 10 READ; flux AGENT; Popov (1962) |
| Tanana, one bend near Fairbanks | A (Neill) | no number reached me: "excellent agreement with the measured load nearby" | – | – | – | SECONDARY, Sutek and Kellerhals (1989, p. 4.19) and McLean and Church (1999, Sect. 4), both citing Neill (1983; 1987) |
| Rees, New Zealand, 300 m bar unit; 2011 | none | no volumes, areas, widths or fluxes printed | – | – | – | AGENT, Williams et al. (2015) |

## 3. Xi where it can be formed (pasted from `xi_output.txt`)

```
river              reach                               P m/yr     b m    h m     Qs_bed   Xi_bed  Xi_bed+susp Xi_susp_only
Fraser River       wandering gravel-bed reach near Ag    4.49     512    6.6   6.57e+04     0.15       0.0015            -
Fraser River       Agassiz to Mission, 45 km gravel-b    2.12     512    6.6   7.52e+04    0.062            -            -
Fraser River       Agassiz to Mission, 45 km gravel-b    2.12     512    6.6   8.57e+04   0.0545            -            -
Fraser River       Agassiz to Mission; MORPH-A step-l    2.12     512    6.6          -        -            -            -
Chetco River       lowermost 16 km of floodplain, abo    1.96       -      -          -        -            -            -
Waimakariri River  Crossbank, near Christchurch: 3 km       -       -      -          -        -            -            -
Ob' River          Ogurtsevo (below the Novosibirsk d     2.6     750      -   2.34e+06        -            -            -
```

The first line is the existing row of the second search (sampled gravel and sand bed load 1967–1982, erosion
1943–1971 on the 33 km next to the gauge), shown for comparison. Lines 2 and 3 are new:

- **MORPH-B, same surveys and period**: P = 306 ha / 45 km / 32 yr = 2.125 m/yr; Q_s = 4.012e6 m3 bulk / 32 yr
  x (1 – 0.40) = 75,225 m3 solid/yr; Xi = 2.125 x 0.65 x 512 x 6.6 / 75225 = **0.062** (0.0573 with the source's
  porosity of 0.40 in place of 0.35 in the Xi formula).
- **SAMPLED, 1967–1986, with the same erosion**: Q_s = 227,000 t/yr / 2650 kg/m3 = 85,660 m3 solid/yr;
  Xi = **0.0545** (0.0503 with 0.40).

No other morphological source gave all four of P, b, h and an independent Q_s. The Chetco has P (1.96 m/yr, a
different measure: all bar and floodplain turned to water, summed over three intervals) and a flux range from the
same photographs, but neither a reach depth nor a flood width; the Waimakariri has volumes and a step length but
no eroded area; the Ob' has P, a width and a flux but only a range of depths, stage unstated. For the Ob' alone
`morph_rows.py` prints a bracket with the two ends of that range, h = 1.4 m and 5.3 m: Xi = 0.00076 and 0.0029
(P 2.6 m/yr, banks only; b 750 m; Q_s 2.34e6 m3 solid/yr). That bracket is not a row value.

## 4. Sampled against morphological flux, where both exist

| river, section | sampled | morphological | ratio morphological / sampled | source |
|---|---|---|---|---|
| Fraser at Agassiz | 227,000 t/yr (1967–1986) | B, budget 1952–1984: 200,000 t/yr | 0.881 | McLean and Church (1999), Table 3 |
| | | A, step length 1952–1984: 170,000 t/yr | 0.749 | same |
| | | A, Neill's method 1967–1987: 150,000 t/yr | 0.661 | same |
| Fraser near Agassiz | 1.0e5 m3/yr bulk (1967–84) | B, budget 1952–84: 1.2e5; A, 1943–71: 0.8e5 m3/yr | 1.2; 0.8 (ratios of the two printed one-digit numbers) | Church et al. (1990), Table 7 |
| Tanana, one bend | – | A (Neill): "excellent agreement" / "agree reasonably closely" | no number | SECONDARY |

The two Fraser documents give different budget and sampled figures for the same surveys (1.2 against 1.0 in the
1990 guide; 200 against 227 in the 1999 paper, which says its recalculated figures "should be accepted as
definitive").

No river in what I opened has a sampled bed load beside a class-B budget other than the Fraser. Formula against
morphological (not sampled): Chetco, B / formula = 0.038–0.49 (1995–2000), 0.34–0.83 (2000–05), 1.7–2.2 (2005–08);
time-weighted 1995–2008: 32,200–82,800 against 60,100–82,300 m3/yr. Class C against class B on the Waimakariri:
109,000 / 275,000 = 0.396 (one year of small floods against a long-term mean, the latter SECONDARY).

## 5. Class-A and class-C estimates: the geometric number they imply

A step-length flux is Q = (eroded volume per unit channel length per year) x L. Entered in Xi it cancels the
erosion, leaving Xi = (b / L) x (h / h_bank), so such a flux says nothing about Xi beyond b / L. Recorded instead:

| river | step length L, and what it is | b | b / L | source of L |
|---|---|---|---|---|
| Fraser near Agassiz | 2,800 m, spacing of major active deposition zones | 512 m (gauge, mean annual flood) | 0.183 | READ, Church et al. (1990), p. 49 |
| Fraser, Agassiz to Mission | 4,800; 5,000; 4,500; 3,000 m: length of each erosion zone of Table 2, from its river-km limits (my reading of the table as the step) | 512 m | 0.107; 0.102; 0.114; 0.171 | READ km limits, McLean and Church (1999), Table 2 |
| Waimakariri at Crossbank | 790 m, mean distance between adjacent centers of erosion and deposition in one flood | 1,000 m (reach width; wetted width not given) | 1.27 | READ, Hicks et al. (2003) |
| Duchesne | fitted mean path length 0.4 to 5.5 half meander wavelengths per PERIOD of 7 to 13 yr; "0.4 and 6.9 channel widths per year" | – | not formed (a path length per year is not a step) | Gaeuman et al. (2003) |
| Red Deer (existing row) | 5,000 ft half meander length along the channel | not given | – | Neill (1971) |

## 6. Popov (1962): the original sediment-balance papers, read from AW's scanned copies

Both papers cited in Wickert et al. (2013) were on disk as scans without a text layer; they were read by OCR, with
the sideways tables read from page images. The balance paper is theory only. The Ob' paper holds a budget for six
reaches (36 to 280 km): bank and island washout and accretion as VOLUMES (mapped area x bank height; areas are not
printed), linear rates with the length of the eroding front (its Table 10, which I read on the page image), and
gauged suspended loads; the bed load is what closes the mass curve. Only vegetated bank and island lines are
compared; mobile bars are left out by design. Two reaches below the Novosibirsk dam site carry a bed-load figure
(3.1 and 2.9 million m3/yr); neither has a mean flow depth in the paper, so neither gives a Xi through `xi.py`.
The Ob' flux is not the bank erosion rewritten (net bank erosion is 0.2 of the 3.1 million m3/yr at
Novosibirsk), but nine tenths of it is the difference of two gauged suspended loads. The source contradicts
itself on some reach lengths and rates; these are listed in the reader agent's extract.

## 7. Choices made here – each is a proposal for AW

1. **Fraser reach and flux position.** P is the mean over the whole 45 km; the flux is the value at the head
   (Agassiz). The budget flux falls along the reach (the paper's text: 200e3 t/yr at the head, 100e3 below the
   Harrison confluence, 75e3 near Chilliwack Mountain, about 25e3 below; zero at Mission), so a reach-mean flux
   would be smaller and Xi larger. Fig. 4 of the paper holds the profile; I did not digitize it.
2. **Reference flow for b and h.** Agassiz gauge section at the mean annual flood (512 m, 6.6 m), as in the
   existing Fraser row: one single-thread section for a multi-channel reach.
3. **Bulk to solid.** Budget volume x (1 – 0.40), the porosity the source states for its own 1.6 t/m3. This gives
   75,225 m3/yr; the source's rounded 200,000 t/yr at an assumed 2650 kg/m3 gives 75,472.
4. **lambda_p in Xi kept at 0.35** in the new rows for comparability, although this source uses 0.40
   (Xi x 0.60/0.65: 0.0573 and 0.0503).
5. **Grain density 2650 kg/m3** for the sampled 227,000 t/yr.
6. **Sampled row uses gravel only** (227,000 t/yr, 1967–1986), the figure the 1999 paper compares with its budget;
   the existing row uses gravel plus sand (174,000 t/yr, 1967–1982, from the 1990 guide). The two sources differ
   in period and, by their totals, in how the gravel load was computed; I did not reconcile them.
7. **Class-A and class-C fluxes are not entered in the numeric bedload column** (Fraser step-length row, and the
   Waimakariri), following the Red Deer precedent, so that `xi.py` forms no circular Xi.
8. **Chetco entered without a flux number, width or depth.** Its morphological flux is a range that spans a
   factor of 2.57 over the 13 yr and of 17.3 within one interval; its eroded area counts unvegetated bar trimming;
   the report gives no flood width or reach depth. P is the SUM of three interval areas over 13 yr, not a net
   13-yr change. I did not pick a depth from the gauge, which sits in a bedrock-confined pool.
9. **Erosion-zone length taken as the step length** for the four reaches of McLean and Church's Table 2 (Sect. 5
   above). The paper does not print a step length; this is my reading.
10. **Existing rows left untouched**, with their method words (MEASURED = SAMPLED). If AW wants one vocabulary in
    all rows, that is a one-line edit per row, and it changes `xi_output.txt` only in the echoed text.
11. **Ob' row**: width 750 m as the midpoint of the printed 700–800 m; P from banks only (the islands have a
    rate and no front length); the mean washout taken as the mean over the eroding front; 2 t/m3 converted to
    solid volume with 2650 kg/m3; no depth entered.
12. **Reader agents.** Twelve texts were read by subagents working from the downloaded text, each number tagged
    with a line number and quote. Numbers marked AGENT above were not re-read by me; none of them enters a Xi.

## 8. AW could open these (in order of what they would add)

1. **Ham, D.G. (2005)**, Morphodynamics and sediment transport in a wandering gravel-bed channel: Fraser River,
   British Columbia, PhD thesis, UBC. https://open.library.ubc.ca/cIRcle/collections/ubctheses/831/items/1.0092264
   – 1952–1999 budget and erosion areas by sub-reach: several same-survey Xi along one river, and the flux at
   each sub-reach in place of the flux at the head. UBC shows a "Verify your browser" gate; a person clicks
   through in seconds. Same gate: **McLean, D.G. (1990)**, PhD thesis, UBC (cell-by-cell tables behind the 1999
   paper); **Ham, D.G. (1996)**, MSc thesis, UBC item 1.0087677 (Chilliwack).
2. **Church, M., Ham, D. and Weatherly, H. (2001)**, Gravel management in lower Fraser River, report to the City
   of Chilliwack. Formerly at ibis.geog.ubc.ca/fraserriver/reports/ (404 now).
3. **Ham, D.G. and Church, M. (2000)**, ESPL 25(10), 1123–1142,
   https://doi.org/10.1002/1096-9837(200009)25:10<1123::AID-ESP122>3.0.CO;2-9 – Chilliwack: areal erosion by
   reach and period with a budget flux from the same photographs. Paywalled from this machine.
4. **Neill, C.R. (1983)**, Bank erosion vs bedload transport in a gravel river, in Elliott, C.M. (ed.), River
   Meandering, Proc. Conf. Rivers '83, ASCE, p. 204–222 (the Tanana bend, with numbers), and **Neill, C.R. (1987)**,
   Sediment balance considerations linking long-term transport and channel processes, in Thorne, Bathurst and Hey
   (eds.), Sediment Transport in Gravel-Bed Rivers, Wiley (pages not looked up). Also **CRREL Special Report 84-37**, https://apps.dtic.mil/sti/pdfs/ADA167790.pdf (DTIC was down
   for maintenance all session).
5. **Lane, S.N., Westaway, R.M. and Hicks, D.M. (2003)**, ESPL 28, 249–271, https://doi.org/10.1002/esp.483, and
   **Carson, M.A. and Griffiths, G.A. (1989)**, J. Hydrol. 109, 201–220 – Waimakariri: areas of erosion (for an
   areal turnover that includes bars) and the long-term budget.
6. **Goff, J.R. and Ashmore, P. (1994)**, ESPL 19 (Sunwapta; pages not looked up), and
   **Brasington, J., Langham, J. and Rumsby, B. (2003)**, Geomorphology 53 (Feshie; pages not looked up): the fluxes that would
   pair with the areal turnover of Middleton et al. and of Wheaton et al.
7. **Martin, Y. and Church, M. (1995)**, ESPL 20, 347–361, https://doi.org/10.1002/esp.3290200405 (Vedder), and
   **Surian, N. and Cisotto, A. (2007)**, ESPL 32, 1641–1656, https://doi.org/10.1002/esp.1591 (Brenta: budget
   and bank erosion).
8. **Gaeuman et al. (2005)**, Geomorphology 64, https://doi.org/10.1016/j.geomorph.2004.06.007; **Aalto, Lauer and
   Dietrich (2008)**, JGR, https://doi.org/10.1029/2007JF000627 (Strickland); **Erwin, Schmidt and Nelson (2011)**
   (Snake River); **Church, Miles and Rood (1986)**, Sediment transfer along Mackenzie River (Environment Canada).

## 9. Two side effects to know about

- **Five PDFs are in `~/Downloads`.** The publisher refuses scripted downloads of its free-access papers, and a
  browser tab saves them to the browser's download folder, not where I asked. Copies are in the scratchpad
  (`morph/pdf/`). The files: McLean and Church (1999), Gaeuman et al. (2003), Wheaton et al. (2013), Williams et
  al. (2015, 34 MB), Lauer and Parker (2008). Nothing else outside this directory and the scratchpad was touched.
- **UBC theses were not opened**: the "Continue" button on UBC's browser-verification page is a bot check, and I
  do not click those. The browser tab I opened is closed.

## 10. Hypotheses (my reading; none of this is tested)

- **H1. Xi on the Fraser is about 0.06, and the 0.15 of the second search is high because of its P.** The
  same-survey row gives 0.062 and the sampled flux on that erosion gives 0.0545; the earlier row gave 0.15 with
  P = 4.49 m/yr (1943–1971, the 33 km nearest the gauge) against 2.125 m/yr here (1952–1984, 45 km). The two P
  differ in period, in reach, and in map source, and I cannot say which of the three carries the factor of 2.11.
  If it is the reach, Xi varies along the river with the flux, which the sub-reach tables of Ham (2005) would show.
- **H2. On the Fraser, a class-B budget and the samplers agree to about 12 %, and the planform-only estimates
  fall 25 to 34 % below the samplers.** This is the direction Neill's argument predicts (a step-length estimate
  is a lower bound: material can pass without taking part in bank exchange). It also means that bank-derived
  gravel, moved one step, accounts for most of the bed-material load of this reach.
- **H3. Xi is then mostly geometry.** If Q_s is roughly the eroded volume per unit length times a step length,
  Xi is roughly (b / L)(h / h_bank). For the Fraser b / L is 0.10 to 0.18 and Xi is 0.055 to 0.062: same order,
  Xi lower by a factor of 1.65 to 3.36, which a reach-mean P diluted by stable sub-reaches would produce. On a
  braided river the step is shorter than the belt is wide (Waimakariri: 1.27 with the 1 km reach width), which is
  the right direction for the laboratory values of 0.06 to 1.02.
- **H4. Net erosion over a long interval understates P.** The Fraser 32-yr net gives 2.1 m/yr; the Feshie annual
  erosion volumes sum to 1.44 times the direct four-year difference (18,612 against 12,946 m3, AGENT); the Rees
  shows a full scour-and-fill cycle in 32 days. Field P from decadal maps and laboratory P from frequent images
  are then not the same quantity, and the offset goes the way of the low field values.
- **H5. Planimetric budgets (Chetco, Duchesne, Chilliwack) are a weaker source of flux than of P.** On the
  Duchesne the budget flux is negative in two of five periods, and on the Chetco it spans 3,000 to 197,000 m3/yr;
  bed-level change that photographs cannot see controls both. Their eroded areas are sound; their fluxes need a
  topographic survey or a sampler.
- **H6. Sand-bed rivers sit one to two orders of magnitude below the gravel-bed ones.** The Ob' bracket (0.00076 to
  0.0029) falls beside the Chippewa (0.00404) and the Minnesota (0.000784, suspended sand), all sand-bed, against
  0.03 to 0.15 for the Fraser and the Tanana. With every sand-bed flux weak this may be an artifact; if it holds,
  it says the bed-material load of a sand-bed river is exchanged with the banks far less often per unit of
  travel, which is what a long suspended step length would give.

## Appendix: extraction log (numbers as READ in each source; no arithmetic here)

#### Fraser River, Agassiz to Mission – McLean and Church (1999), WRR 35(8), 2549–2559, doi:10.1029/1999WR900102

READ in full (publisher PDF, free access, text layer; tables checked in the text extraction).

- Reach: 45 km gravel-bed reach, Agassiz (Agassiz-Rosedale Bridge, Water Survey of Canada gauge) to Mission;
  "wandering" gravel-bed channel with frequent midchannel islands and low-order braiding (Sect. 2).
- Agassiz gauge section at mean annual flood stage: single thread, 512 m wide, 6.6 m mean depth, 2.6 m/s,
  gradient 4.8e-4. Mission: w = 540 m, d = 12.6 m, v = 1.5 m/s, s = 5.0e-5 (Sect. 2). Mean annual flow at Mission
  3,410 m3/s; mean annual flood 9,790 m3/s.
- Period: bathymetric surveys of 1952 and 1984 (32 yr); 28 computing cells of about 2 km and 100–200 ha (Sect. 3.1).
- Planform change from the SAME two surveys: "Areal changes from erosion and deposition on the floodplain and
  islands were almost equal (306 ha versus 278 ha)" (Sect. 3.3).
- Sediment budget (Table 1), 1952–1984, 1e6 m3 bulk: channel net change 6.516; banks -3.985; gravel mining 1.481;
  total inflow at Rosedale (Agassiz-Rosedale Bridge) 4.012. Annual, 1e3 t/yr: 326; -200; 74; 200. "Gravel bulk
  density assumed to be 1.6 t m-3" (Table 1 note); text: "a bulk volumetric gravel transport rate of roughly
  125 x 10^3 m3 yr-1 or a load of 200 x 10^3 t yr-1 (assuming a gravel unit weight of 1.6 t m-3 or a sediment
  gravel porosity of 0.4)".
- Boundary condition: gravel transport zero at Mission (river turns to sand bed near Sumas Mountain; direct
  measurements at Mission show negligible gravel); budget integrated upstream from there. Harrison River
  contributes no significant sediment (lake). Sand deposited as floodplain topset is NOT in the budget; the
  budget is gravel (bed material) only.
- Along-reach flux from the budget (text, Sect. 3.3, with Fig. 4): 200e3 t/yr at the upstream end, 100e3 t/yr
  below the Harrison confluence, 75e3 t/yr near Chilliwack Mountain, about 25e3 t/yr downstream of those zones.
- Sampled: "the Water Survey of Canada's bed load measurements provided a long-term gravel transport rate of
  227 x 10^3 t yr-1 for the period 1967-1986" (Sect. 3.3; Table 3).
- Neill-type estimate at lower Herrling Island bend (Sect. 4): bank erosion volumes about 180e3 m3/yr 1967–1971,
  about 20e3 m3/yr 1971–1982, 180e3 m3/yr 1982–1987; 290e3 t/yr when the river fully attacked the island
  (unit weight 1.6 t/m3); sampled 250e3 t/yr 1967–1971 and 205e3 t/yr 1982–1986. Table 3 gives "Neill's method,
  1967–1987: 150" (1e3 t/yr).
- Step-length ("morphological change") estimates (Table 2, 1952–1984): reach 1, km 128–123.2: erosion volume
  3.45e6 m3, 108e3 m3/yr, 172e3 t/yr; reach 2, km 122–117: 2.76e6, 86e3, 138e3; reach 3, km 111–115.5: 0.50e6,
  15e3, 25e3; reach 4, km 103.7–106.7: 1.34e6, 42e3, 67e3. Eroded island and floodplain area times bank (gravel)
  height upstream of each of five deposition zones; the step is erosion zone to next deposition zone.
- Table 3, gravel transport at Rosedale Bridge, 1e3 t/yr: sediment budget 1952–1984: 200 (80 below Carey Point);
  Neill's method 1967–1987: 150; morphological change 1952–1984: 170 (140 below Carey Point); bed load sampling
  and rating 1967–1986: 227; Ackers-White 160; Meyer-Peter and Mueller 110; Einstein 160 (formulae calibrated to
  the samples).
- On bias: the authors argue the 32-yr budget is not negatively biased here because all gravel that passes
  Agassiz is deposited above Mission (Sect. 7.2); mining volumes are the largest possible bias (a factor of 2
  error in mined volume changes the load at Agassiz by 25 percent); nominal precision 46,000 m3 per 2-km cell.
- Also READ: "Neill tested his approach on a bend in Tanana River, Alaska. The estimated average annual
  gravel-bed load was found to agree reasonably closely with conventional estimates based on bed load
  measurements [Neill, 1987]" – a lead for the Tanana (Neill, 1987, not opened).

#### Fraser River – Church et al. (1990) field guide, Sect. 3.3 and Table 7 (re-read from the second session's copy)

READ. Table 7, bed-material transport near Agassiz, 1e5 m3/yr (bulk, 1.6 t/m3): WSC measurements 1967–84: 1.0;
sediment budget 1952–84 ("complete surveys of the channel zone in 1952 and 1984"): 1.2; morphologic change
1943–71: 0.8. The "morphologic change" figure is the eroded gravel volume per unit channel length between
Rosedale Bridge and Carey Point (9 km; 255e3 m3/yr, 28.4 m3 per m of channel per yr) times the 2.8 km spacing
of "major, active sediment deposition zones", which "must approximate the annual transport distance" (p. 49).

#### Waimakariri River at Crossbank, New Zealand – Hicks, Westaway and Lane (2003), "A bird's eye assessment of gravel movement in large braided rivers", NIWA Water and Atmosphere 11(1)

READ (web article, https://niwa.co.nz/news-and-publications/publications/all/wa/11-1/gravel; popular summary of
Lane, Westaway and Hicks, 2003, ESPL 28, 249–271, which is paywalled and was NOT opened).

- Reach: braided gravel bed, "3-km-long by 1-km-wide experimental reach" near Christchurch.
- Surveys: DEM (1 m pixels) from digital photogrammetry in February 2000 and airborne laser scanning in May 2000,
  wetted channels by echo sounder or by water color; one bank-to-bank flood between them, peak 840 m3/s.
- DEM of difference, changes above the error margin: "265,000 m3 eroded and 340,000 m3 deposited, suggesting an
  average gravel volume mobilised of 101 m3 per metre along the 3-km reach". Bulk volumes (surface differencing;
  no porosity is stated).
- "The average step-length between adjacent centres of erosion and deposition was estimated as 790 m."
- Flux: "the average transfer of gravel past a cross-section between the two surveys was 101 x 790 ≈ 80,000 m3";
  with the February 1999 survey, "an annual bedload transport of 109,000 m3". Called "minimum transport volumes"
  (one step per interval assumed).
- Independent long-term figure, SECONDARY: "approximately 275,000 m3/yr at the study reach that was determined in
  1989 from analysis of historical cross-sections and gravel-extraction data" (Carson and Griffiths, 1989,
  J. Hydrol. 109 – not opened). Hicks et al. (2002, IAHS 276; read in the first session) give 210,000–250,000
  m3/yr for the same source.
- Not given: eroded AREA, active width, wetted width or depth at the flood. No Xi can be formed from this text.

#### Neill's Tanana bend – SECONDARY only

- McLean and Church (1999, Sect. 4): Neill "tested his approach on a bend in Tanana River, Alaska. The estimated
  average annual gravel-bed load was found to agree reasonably closely with conventional estimates based on bed
  load measurements [Neill, 1987]".
- Sutek Services and Kellerhals Engineering (1989), Assessing gravel supply and removal in fisheries streams
  (report for DFO and BC Ministry of Environment; https://waves-vagues.dfo-mpo.gc.ca/Library/142649.pdf), p. 4.19–
  4.20, READ: "Neill (1983) argues that rapid bank erosion rates are limited by bed transport capacity in alluvial
  streams. For rapidly eroding bends, a complete exchange occurs ... Neill applies this method to one bend of the
  Tanana River near Fairbanks, an unstable, anastomosing fine gravel bed channel, and finds excellent agreement
  with the measured load nearby." No numbers quoted. The same manual states the general rule (p. 4.19): the
  estimate G = l_t x h x V_m x density is a LOWER BOUND, l_t being half the meander length or "the average spacing
  between major bars in an anastomosed reach", and h "only the height of bed material-like gravels in the bank".
  It also says the approach "worked successfully on the MacKenzie River (Church, Miles and Rood, 1986)" (lead,
  not opened).
- The primary sources (Neill, 1983/1984, Rivers '83, ASCE, p. 204–222; Neill, 1987, in Thorne, Bathurst and Hey,
  Sediment Transport in Gravel-Bed Rivers; CRREL Special Report 84-37) were NOT opened: ASCE and Wiley book
  chapters are paywalled, DTIC is down for maintenance (checked in a browser tab as well as by curl).

Reader-agent extracts (line numbers and quotes for every AGENT number) are in the scratchpad, `morph/work/extract_*.md`;
they are not in the repository.

---

**Summary.** The database now carries a Xi whose flux and erosion come from one pair of surveys: on the Fraser
between Agassiz and Mission, 306 ha of floodplain and islands eroded in 1952–1984 against a sediment-budget gravel
inflow of 200,000 t/yr give Xi = 0.062, and the sampled bed load at the same section gives 0.0545, so the
morphological and the sampled flux agree to 12 % and both put the Fraser at about 0.06 in place of the 0.15 of the
earlier row. None of the 13 earlier rows used a morphological flux, apart from the circular Red Deer estimate.
Planform-only estimates of the Neill type are circular for Xi and reduce to channel width over step length, 0.10
to 0.18 on the Fraser and about 1.3 on the braided Waimakariri. The Ob' (Popov, 1962, read from AW's scans) adds the first sand-bed morphological estimate, without a usable
depth; it and the Chetco and Waimakariri rows are incomplete, and the sources that would complete this line of evidence (Ham's Fraser thesis first) need a person at a browser.
