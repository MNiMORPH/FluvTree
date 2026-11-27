#!/usr/bin/env python3
"""Rows from morphological-method sources (third search) for rivers.csv, and the
numbers derived from them.

Every number entered here was READ in the source named beside it unless it is
marked SECONDARY or ESTIMATED.  All arithmetic (unit conversions, eroded area
per unit channel length per year, bulk to solid volume, ratios of sampled to
morphological flux, the geometric number b / L implied by a step-length
estimate) is done here and printed with its inputs.  Xi itself is computed by
xi.py from the rows this script writes.

Flux method, stated at the start of bedload_method in every new row:
    SAMPLED   bed-load sampler measurements with a rating curve
    MORPH-A   planform only: eroded bank area x bank height x a step length
              (CIRCULAR for Xi; bedload column left empty, as for the Red Deer)
    MORPH-B   volumetric budget from repeated surveys, integrated from a boundary
    MORPH-C   volume mobilized per unit length x a path (step) length
    MODEL / FORMULA as in the earlier rows

Bulk to solid: Q_solid = Q_bulk * (1 - porosity_source), with the porosity the
SOURCE used for its deposits.  lambda_p in Xi stays 0.35 in every row (as in
the rows of the first two searches) so that rows remain comparable.

usage:  morph_rows.py            print inputs, derived numbers, comparisons
        morph_rows.py --write    also append the rows to rivers.csv (a row
                                 whose river and reach already exist is replaced)
"""
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
CSV = os.path.join(HERE, "rivers.csv")
RHO_S = 2650.0  # kg/m3, ASSUMED grain density (same as the earlier rows)
LAM = 0.35

out = []


def say(s=""):
    print(s)


def g(x, n=4):
    return ("%%.%dg" % n) % x


# --------------------------------------------------------------------------
# Fraser River, Agassiz to Mission (McLean and Church, 1999)
# --------------------------------------------------------------------------
MC = ("McLean, D.G. and Church, M. (1999), Sediment transport along lower Fraser River: 2. Estimates based on the "
      "long-term gravel budget, Water Resour. Res. 35(8), 2549-2559, doi:10.1029/1999WR900102")
F = dict(
    reach_km=45.0,            # Sect. 2, 'The 45-km study reach between Agassiz and Mission'
    years=1984 - 1952,        # surveys of 1952 and 1984
    eroded_ha=306.0,          # Sect. 3.3, eroded floodplain and island area
    deposited_ha=278.0,       # Sect. 3.3
    inflow_bulk_m3=4.012e6,   # Table 1, total inflow at Rosedale, 1952-1984
    channel_bulk_m3=6.516e6,  # Table 1
    banks_bulk_m3=-3.985e6,   # Table 1
    mining_bulk_m3=1.481e6,   # Table 1
    porosity=0.4,             # Sect. 3.3, 'unit weight of 1.6 t m-3 or a sediment gravel porosity of 0.4'
    bulk_density=1.6,         # t/m3, Table 1 note
    budget_t=200e3,           # t/yr, Table 1 and Table 3
    sampled_t=227e3,          # t/yr, 1967-1986, Sect. 3.3 and Table 3
    neill_t=150e3,            # t/yr, 1967-1987, Table 3
    step_t=170e3,             # t/yr, 1952-1984, Table 3 ('Morphological change')
    b=512.0, h=6.6,           # Sect. 2, Agassiz gauge at mean annual flood stage
)


def fraser():
    say("=" * 100)
    say("FRASER RIVER, Agassiz to Mission, 1952-1984")
    say("SOURCE: %s (READ in full)" % MC)
    P = F["eroded_ha"] * 1e4 / (F["reach_km"] * 1e3) / F["years"]
    Pdep = F["deposited_ha"] * 1e4 / (F["reach_km"] * 1e3) / F["years"]
    say("  P = eroded floodplain and island area / reach length / years = %g ha / %g km / %d yr = %s m/yr"
        % (F["eroded_ha"], F["reach_km"], F["years"], g(P)))
    say("  (deposited area the same way: %g ha -> %s m/yr)" % (F["deposited_ha"], g(Pdep)))
    q_bulk = F["inflow_bulk_m3"] / F["years"]
    q_solid = q_bulk * (1 - F["porosity"])
    say("  MORPH-B flux at the upstream end: %g m3 bulk / %d yr = %s m3 bulk/yr; x (1 - %.2f) = %s m3 solid/yr"
        % (F["inflow_bulk_m3"], F["years"], g(q_bulk, 6), F["porosity"], g(q_solid, 6)))
    say("    check against the paper's 200,000 t/yr: %s m3 bulk/yr x %.1f t/m3 = %s t/yr; 200,000 t / %g kg/m3 = %s m3 solid/yr"
        % (g(q_bulk, 6), F["bulk_density"], g(q_bulk * F["bulk_density"], 6), RHO_S, g(F["budget_t"] * 1e3 / RHO_S, 6)))
    say("    budget terms (bulk m3, 32 yr): channel %+g, banks %+g, mining %+g; sum = %g"
        % (F["channel_bulk_m3"], F["banks_bulk_m3"], F["mining_bulk_m3"],
           F["channel_bulk_m3"] + F["banks_bulk_m3"] + F["mining_bulk_m3"]))
    say("    share of the gross bank-gravel term in the inflow: %s (bank term / inflow, sign dropped)"
        % g(abs(F["banks_bulk_m3"]) / F["inflow_bulk_m3"], 3))
    q_samp = F["sampled_t"] * 1e3 / RHO_S
    say("  SAMPLED flux at Agassiz, 1967-1986: %g t/yr / %g kg/m3 = %s m3 solid/yr" % (F["sampled_t"], RHO_S, g(q_samp, 6)))
    say("  SAMPLED versus MORPHOLOGICAL at Agassiz (t/yr, Table 3 of the paper):")
    for name, v in (("MORPH-B sediment budget 1952-1984", F["budget_t"]),
                    ("MORPH-A Neill's method, Herrling Island bend, 1967-1987", F["neill_t"]),
                    ("MORPH-A step-length ('morphological change') 1952-1984", F["step_t"])):
        say("    %-58s %7.0f   ratio to sampled (227,000) = %s" % (name, v, g(v / F["sampled_t"], 3)))
    say("  b x h at the Agassiz gauge, mean annual flood: %g m x %g m = %s m2 (one single-thread section)"
        % (F["b"], F["h"], g(F["b"] * F["h"])))
    for name, q in (("MORPH-B", q_solid), ("SAMPLED", q_samp)):
        say("  Xi preview (%s; xi.py is the authority): %s x %.2f x %g x %g / %s = %s; with the source porosity 0.40 in place of 0.35: %s"
            % (name, g(P), 1 - LAM, F["b"], F["h"], g(q, 6), g(P * (1 - LAM) * F["b"] * F["h"] / q, 3),
               g(P * (1 - 0.40) * F["b"] * F["h"] / q, 3)))
    # step-length estimates, Table 2 (class A): geometric number b / L
    say("  MORPH-A, Table 2 (erosion volume upstream of each deposition zone; reach limits in river km):")
    for name, k1, k2, vol, ann, load in (("reach 1", 128.0, 123.2, 3.45e6, 108e3, 172e3), ("reach 2", 122.0, 117.0, 2.76e6, 86e3, 138e3),
                                         ("reach 3", 115.5, 111.0, 0.50e6, 15e3, 25e3), ("reach 4", 106.7, 103.7, 1.34e6, 42e3, 67e3)):
        L = abs(k1 - k2) * 1e3
        say("    %s km %g-%g: erosion %g m3 in %d yr = %s m3/yr (paper: %g), x 1.6 = %s t/yr (paper: %g); erosion-zone length %g m; b / L = %g / %g = %s"
            % (name, k1, k2, vol, F["years"], g(vol / F["years"], 4), ann, g(vol / F["years"] * 1.6, 4), load, L, F["b"], L, g(F["b"] / L, 3)))
    say("  MORPH-A, Church et al. (1990, p. 49): step length 2,800 m (spacing of deposition zones); b / L = %g / 2800 = %s"
        % (F["b"], g(F["b"] / 2800.0, 3)))

    common = dict(
        river="Fraser River", country="Canada", lat="", lon="",
        planform="wandering gravel-bed, frequent midchannel islands and low-order braiding (source, Sect. 2)",
        period_migration="1952-1984 (two complete channel surveys, 32 yr)",
        migration_rate_m_per_yr=g(P),
        migration_metric=("reach mean, eroded area per unit reach length: floodplain and island area eroded between the 1952 and 1984 "
                          "surveys, 306 ha / 45 km / 32 yr (deposited: 278 ha); bank lines of the two surveys compared in 28 cells; NET over "
                          "32 yr, vegetated land only, bars not counted. Arithmetic in morph_rows.py"),
        migration_source=MC + ", Sect. 3.1 and 3.3",
        width_m=g(F["b"]),
        width_definition=("water-surface width at the Agassiz gauge at mean annual flood stage; ONE single-thread section at the upstream "
                          "end, not the mean of the 45 km multi-channel reach"),
        width_source=MC + ", Sect. 2",
        depth_m=g(F["h"]),
        depth_definition="mean depth at the Agassiz gauge at mean annual flood stage (velocity 2.6 m/s)",
        depth_source=MC + ", Sect. 2",
        slope="0.00048", Q_mean_m3s="", Q_bankfull_m3s="",
        D50_mm="25-30 (gravel mode of subsurface channel deposits, source Sect. 2)",
        bank_material_vegetation="islands of channel gravel and sand overlain by 1-3 m of sand or silty sand floodplain deposits (source, Sect. 2)",
        lambda_p_used="0.35", Xi="",
        suspended_load_note="not given in this paper (Agassiz suspended load is in the 1990 field-guide row)",
    )
    rows = []
    r = dict(common)
    r.update(
        reach="Agassiz to Mission, 45 km gravel-bed reach; MORPH-B flux at the upstream end (Agassiz-Rosedale Bridge); same surveys, same period",
        period_sediment="1952-1984 (same two surveys as the erosion)",
        bedload_m3_per_yr_solid=g(q_solid, 6),
        bedload_method=("MORPH-B volumetric sediment budget: DEM differencing of the complete 1952 and 1984 bathymetric surveys in 28 cells, "
                        "plus bank and island gravel (area change x gravel thickness) and recorded gravel mining, integrated upstream from "
                        "Mission where gravel transport is zero (gravel-sand transition). Gravel (bed material) only; floodplain topset sand "
                        "excluded. Inflow at Agassiz 4.012e6 m3 BULK in 32 yr; source porosity 0.4 (1.6 t/m3), so 200,000 t/yr"),
        bedload_source=MC + ", Table 1, Sect. 3.1-3.3, Table 3",
        Xi_notes=("FIRST same-survey, same-period pair in the database. The flux is the value at the upstream end; it falls to about half "
                  "below the Harrison confluence and to zero at Mission, so a reach-mean flux is smaller and Xi with it larger. The budget is "
                  "not independent of the planform in one respect: the bank term (-3.985e6 m3 bulk) is eroded area x gravel thickness; the "
                  "channel term (+6.516e6) and mining (+1.481e6) are not. Source argues no negative bias (all gravel passing Agassiz is "
                  "deposited above Mission); mining volumes are the main uncertainty. Width and depth: one gauge section at the mean annual flood"),
        status=("READ (all inputs). Choices made here: whole 45 km reach with the flux at its head; mean annual flood section for b and h; "
                "source porosity 0.4 for bulk to solid; lambda_p 0.35 in Xi"),
        notes=("Bulk to solid: 4.012e6 m3 / 32 yr x (1 - 0.4). With lambda_p = 0.40 Xi is 0.60/0.65 of the value here. Third search (morphological methods)."),
    )
    rows.append(r)
    r = dict(common)
    r.update(
        reach="Agassiz to Mission, 45 km gravel-bed reach; SAMPLED flux at Agassiz (1967-1986) with the 1952-1984 erosion",
        period_sediment="1967-1986 (Water Survey of Canada bed load measurements and rating)",
        bedload_m3_per_yr_solid=g(q_samp, 6),
        bedload_method=("SAMPLED gravel bed load at the Agassiz gauge, 'bed load sampling and rating', 227,000 t/yr (long-term gravel "
                        "transport rate, 1967-1986); converted with an ASSUMED grain density of 2650 kg/m3"),
        bedload_source=MC + ", Sect. 3.3 and Table 3 (measurements described in McLean, Church and Tassone, 1999, same issue, not opened)",
        Xi_notes=("Same erosion as the MORPH-B row, sampled flux in place of the budget: the sampled-versus-morphological pair for one "
                  "reach. Periods overlap in 1967-1984. Gravel only (the 1990 field-guide row uses gravel plus sand bed load, 174,000 t/yr "
                  "for 1967-1982)"),
        status="READ (all inputs). Choices made here: as the MORPH-B row; grain density 2650 kg/m3",
        notes="Third search (morphological methods).",
    )
    rows.append(r)
    r = dict(common)
    r.update(
        reach="Agassiz to Mission; MORPH-A step-length and Neill-type estimates at the upstream end (CIRCULAR, no Xi)",
        period_sediment="1952-1984 (step length); 1967-1987 (Neill's method, Herrling Island bend)",
        bedload_m3_per_yr_solid="",
        bedload_method=("MORPH-A, NOT INDEPENDENT: (1) 'morphological change', eroded island and floodplain area x gravel bank height "
                        "upstream of each of five deposition zones, taken as the transfer to that zone: 172,000 t/yr at reach 1 (km 128-123.2), "
                        "170,000 in Table 3; (2) Neill's method at the lower Herrling Island bend, bank erosion volume = bed load, 150,000 t/yr "
                        "(1967-1987), 290,000 t/yr when the bend was fully attacked. Left empty so that no circular Xi is computed"),
        bedload_source=MC + ", Sect. 4 and 6, Tables 2 and 3",
        Xi_notes=("Circular for Xi: the flux is the bank erosion rewritten. The geometric number it implies is channel width over step "
                  "length: see morph_rows_output.txt (0.102 to 0.171 with the erosion-zone lengths of Table 2; 0.183 with the 2.8 km of the "
                  "1990 guide)"),
        status="READ; circular (transport inferred from bank erosion)",
        notes="Third search (morphological methods).",
    )
    rows.append(r)
    return rows


# --------------------------------------------------------------------------
# Chetco River, Oregon (Wallick et al., 2009, USGS OFR 2009-1163), Table 7
# --------------------------------------------------------------------------
WA = ("Wallick, J.R., Anderson, S.W., Cannon, C. and O'Connor, J.E. (2009), Channel change and bed-material transport in the "
      "lower Chetco River, Oregon, USGS Open-File Report 2009-1163, https://pubs.usgs.gov/of/2009/1163/ofr20091163.pdf")
CH_KM = 18.0  # 'approximately 18 km of channel were within the 16-km-long length of floodplain' (2008)
# period, years, eroded bar area m2, morphological influx range m3/yr (bulk), equation influx range m3/yr
CH = [("1995-2000", 5, 152000.0, (3000.0, 52000.0), (78000.0, 106000.0)),
      ("2000-2005", 5, 204000.0, (13000.0, 45000.0), (38000.0, 54000.0)),
      ("2005-2008", 3, 102000.0, (113000.0, 197000.0), (67000.0, 90000.0))]


def chetco():
    say("=" * 100)
    say("CHETCO RIVER, lowermost 16 km of floodplain (about 18 km of channel), 1995-2008")
    say("SOURCE: %s, Table 7 (numbers RE-READ in the text of the report)" % WA)
    ta = ty = 0.0
    lo = hi = elo = ehi = 0.0
    for per, yr, a, (m1, m2), (e1, e2) in CH:
        say("  %s: eroded bar area %g m2 / %g km / %d yr = %s m/yr; MORPH-B influx %g to %g m3/yr (bulk); equations %g to %g m3/yr; "
            "ratio morphological / equations, low/low and high/high: %s and %s"
            % (per, a, CH_KM, yr, g(a / (CH_KM * 1e3) / yr, 3), m1, m2, e1, e2, g(m1 / e1, 2), g(m2 / e2, 2)))
        ta += a
        ty += yr
        lo += m1 * yr
        hi += m2 * yr
        elo += e1 * yr
        ehi += e2 * yr
    P = ta / (CH_KM * 1e3) / ty
    say("  1995-2008: sum of eroded bar area %g m2 / %g km / %d yr = %s m/yr (sum of three intervals, not a net over 13 yr)" % (ta, CH_KM, ty, g(P, 3)))
    say("  1995-2008 time-weighted influx: MORPH-B %s to %s m3/yr (bulk); equations %s to %s m3/yr (bulk or solid not stated)"
        % (g(lo / ty, 3), g(hi / ty, 3), g(elo / ty, 3), g(ehi / ty, 3)))
    say("  no Xi: the report gives no reach-mean flow depth and no bankfull width; no porosity either")
    r = dict(
        river="Chetco River", country="USA", lat="", lon="",
        reach="lowermost 16 km of floodplain, about 18 km of channel (FPkm 0-16; lower 4.3 km tidal), Oregon; INCOMPLETE, no depth",
        planform="wandering gravel-bed, single channel with multichanneled reaches, alternate bars pinned by valley walls (source)",
        period_migration="1995-2008 (three photo intervals: 1995-2000, 2000-05, 2005-08)",
        migration_rate_m_per_yr=g(P, 3),
        migration_metric=("area of bar or floodplain mapped on the first photo set that was water on the second ('area of eroded bar', "
                          "152,000 + 204,000 + 102,000 m2), summed over three intervals, / 18 km of channel / 13 yr. Includes trimming of "
                          "unvegetated bars inside the active channel and is not stage-adjusted by reach, so it is NOT floodplain erosion "
                          "alone; closer to the laboratory P (all planform change) than the other field rows. Arithmetic in morph_rows.py"),
        migration_source=WA + ", Table 7",
        period_sediment="1995-2008 (same photo intervals); equations: water years 1970-2008",
        bedload_m3_per_yr_solid="",
        bedload_method=("MORPH-B (from planimetry), not entered as a number: net change of mapped bar area x reach-mean bar thickness above "
                        "the thalweg (three thickness scenarios), adjusted for flow stage, plus mined gravel, with zero export to the ocean; "
                        "gives the influx at the head of the reach only: 3,000-52,000 (1995-2000), 13,000-45,000 (2000-05), 113,000-197,000 "
                        "(2005-08) m3/yr BULK, called 'a minimum indication'; time-weighted 1995-2008 range in morph_rows_output.txt. "
                        "FORMULA (Parker; Wilcock-Crowe) at the same section: 51,100 and 73,900 m3/yr for 1970-2008, 40,000-100,000 quoted; "
                        "bulk or solid not stated. Three bed-load sampler transects only, no annual load"),
        bedload_source=WA + ", Table 6, Table 7 and text",
        suspended_load_note="not given",
        width_m="", width_definition=("not entered: the report gives low-flow channel widths of 45-96 m by reach (Table 1) and an active "
                                      "channel of about 300 m, no bankfull or flood width"),
        width_source=WA + ", Table 1",
        depth_m="", depth_definition=("not given as a reach mean (depths over 12 m at the bedrock-confined gauge pool in a 2- to 5-yr flood; "
                                      "mean bar height above thalweg 3 m)"),
        depth_source=WA,
        slope="0.0012", Q_mean_m3s="64", Q_bankfull_m3s="",
        D50_mm="17-57 (surface, bar apices)",
        bank_material_vegetation="gravel bars; lower reaches 41-47 percent revetted (reader agent's extraction, not re-read); gravel mined throughout the period",
        lambda_p_used="0.35", Xi="",
        Xi_notes=("No Xi: depth and a flood width are missing, and the morphological flux is a wide range. Erosion and flux come from the "
                  "SAME photographs and period. The morphological flux is not the erosion rewritten (it is the NET of deposition and "
                  "erosion plus mining) but it is built from planform areas, and the source calls it a minimum."),
        status=("READ (Table 7 re-read by me; other fields from a reader agent's extraction of the same report). INCOMPLETE: no depth, no flood width"),
        notes="Third search (morphological methods). Candidate to complete with a hydraulic-model depth (the report's HEC-RAS sections, its Fig. 30).",
    )
    return [r]


# --------------------------------------------------------------------------
# Waimakariri River at Crossbank (Hicks, Westaway and Lane, 2003, NIWA article)
# --------------------------------------------------------------------------
HW = ("Hicks, M., Westaway, R. and Lane, S. (2003), A bird's eye assessment of gravel movement in large braided rivers, "
      "Water and Atmosphere 11(1), NIWA, https://niwa.co.nz/news-and-publications/publications/all/wa/11-1/gravel")


def waimakariri():
    say("=" * 100)
    say("WAIMAKARIRI RIVER at Crossbank, 3 km by 1 km braided reach, February to May 2000 (one flood, peak 840 m3/s)")
    say("SOURCE: %s (READ; popular summary of Lane, Westaway and Hicks, 2003, ESPL 28, not opened)" % HW)
    ero, dep, L, step = 265000.0, 340000.0, 3000.0, 790.0
    say("  eroded %g m3, deposited %g m3 (bulk, DEM of difference); mean of the two / reach length = %s m3 per m (source: 101)"
        % (ero, dep, g((ero + dep) / 2 / L, 4)))
    say("  MORPH-C transfer = 101 m3/m x %g m step length = %s m3 (source: 'approximately 80,000 m3')" % (step, g(101 * step, 4)))
    say("  ratio of the February 1999 to February 2000 estimate (109,000 m3) to the long-term cross-section figure (275,000 m3/yr, "
        "SECONDARY, Carson and Griffiths 1989): %s" % g(109000.0 / 275000.0, 3))
    say("  geometric number implied by a step-length estimate: reach (braidplain) width / step length = 1000 / %g = %s "
        "(the wetted or active width is not given and is smaller)" % (step, g(1000.0 / step, 3)))
    r = dict(
        river="Waimakariri River", country="New Zealand", lat="", lon="",
        reach="Crossbank, near Christchurch: 3 km by 1 km braided gravel-bed reach; INCOMPLETE, no eroded area, width or depth",
        planform="braided gravel bed",
        period_migration="", migration_rate_m_per_yr="",
        migration_metric="not given in the source read (eroded and deposited VOLUMES only; areas are in Lane et al. 2003, not opened)",
        migration_source=HW,
        period_sediment="February 1999 to February 2000 (MORPH-C); long-term (MORPH-B, SECONDARY)",
        bedload_m3_per_yr_solid="",
        bedload_method=("MORPH-C, not entered as a number: DEM differencing (photogrammetry and airborne laser, 1 m) gives 265,000 m3 eroded "
                        "and 340,000 m3 deposited in one flood (February to May 2000), 101 m3 per m of reach; times a step length of 790 m "
                        "('average step-length between adjacent centres of erosion and deposition', read off the DEM of difference) = about "
                        "80,000 m3; February 1999 to February 2000: 109,000 m3. BULK, stated to be a minimum. MORPH-B, SECONDARY: about "
                        "275,000 m3/yr from historical cross sections and gravel extraction (Carson and Griffiths, 1989, not opened)"),
        bedload_source=HW,
        suspended_load_note="not given",
        width_m="", width_definition="not given (reach '1-km-wide')", width_source=HW,
        depth_m="", depth_definition="not given", depth_source=HW,
        slope="0.0048", Q_mean_m3s="120", Q_bankfull_m3s="",
        D50_mm="28",
        bank_material_vegetation="unvegetated gravel braidplain",
        lambda_p_used="0.35", Xi="",
        Xi_notes=("No Xi: no eroded area, no wetted width or depth in the source read. A step-length flux is planform change rewritten "
                  "(volume per unit length x step); the geometric number it implies is width over step length, see morph_rows_output.txt"),
        status=("READ (volumes, step length, fluxes from the NIWA article); slope, D50 and mean flow from Hicks et al. (2002, IAHS Publ. 276), "
                "read in the first session; long-term flux SECONDARY. INCOMPLETE"),
        notes="Third search (morphological methods).",
    )
    return [r]


# --------------------------------------------------------------------------
# Ob' River, Ogurtsevo to Novosibirsk (Popov, 1962)
# --------------------------------------------------------------------------
PO = ("Popov, I.V. (1962), Application of morphological analysis to the evaluation of the general channel deformations of the "
      "River Ob', Soviet Hydrology: Selected Papers, 1962, no. 1, 267-324 (translation of Trudy GGI 94); local scanned PDF, read "
      "by OCR with the tables read from the page images")


def ob():
    say("=" * 100)
    say("OB' RIVER, Ogurtsevo to Novosibirsk, 36 km, chart of 1901-1904 against map of 1940-1948 ('average for 40 years')")
    say("SOURCE: %s" % PO)
    wash, front, L = 2.6, 36.0, 36.0     # Table 10 (READ on the page image): mean bank washout m/yr; total washout front km; reach km
    P = wash * front / L
    say("  P (banks only) = mean bank washout x total length of washout front / reach length = %g m/yr x %g km / %g km = %s m/yr"
        % (wash, front, L, g(P, 3)))
    say("    assumes the tabulated mean is the mean over the eroding front; island washout (4.6 m/yr, no front length given) not included")
    sus_in, trib, ero, silt, sus_out = 9.0, 0.4, 0.6, 0.4, 6.5   # million m3/yr; Table 9 (AGENT, page image) and text (READ)
    tot = sus_in + trib + ero - silt
    say("  total load at Novosibirsk from the mass curve (text: 9.6) = suspended in %g + tributaries %g + bank and island erosion %g "
        "- silting %g = %s million m3/yr" % (sus_in, trib, ero, silt, g(tot, 3)))
    bed = 3.1e6   # text, READ: '9.6 - 6.5 = 3.1 million m3/yr'
    say("  bed ('channel facies') load at Novosibirsk = 9.6 - %g (gauged suspended) = 3.1 million m3/yr at the source's 'volume-weight' of 2 t/m3"
        % sus_out)
    say("    of which net bank and island erosion contributes %g - %g = %s million m3/yr; the rest is the difference of two gauged suspended loads"
        % (ero, silt, g(ero - silt, 2)))
    q_solid = bed * 2000.0 / RHO_S
    say("  solid volume: 3.1e6 m3 x 2000 kg/m3 / %g kg/m3 = %s m3 solid/yr (a 'volume-weight' of 2 t/m3 implies a porosity of %s at that grain density)"
        % (RHO_S, g(q_solid, 4), g(1 - 2000.0 / RHO_S, 3)))
    b = 750.0
    say("  b = %g m (midpoint of 'The width of the channel is 700-800 m'; the same source also says 'about 1 km')" % b)
    say("  h: the source gives only 'the depth ranges from 1.4 to 5.3 m', stage not stated; NO depth entered, so xi.py forms no Xi.")
    for h in (1.4, 5.3):
        say("    bracket only, h = %g m: Xi = %s x %.2f x %g x %g / %s = %s" % (h, g(P, 3), 1 - LAM, b, h, g(q_solid, 4), g(P * (1 - LAM) * b * h / q_solid, 2)))
    say("  Novosibirsk to Kozhevnikovo (170 km in Table 10; 180 and 186 km elsewhere in the source): mean bank washout 4.5 m/yr x 110 km front / 170 km = %s m/yr; "
        "bed load in 3.1, out 2.9 million m3/yr; width 0.5-2.0 km; no depth" % g(4.5 * 110 / 170.0, 3))
    r = dict(
        river="Ob' River", country="Russia (USSR at the time)", lat="", lon="",
        reach="Ogurtsevo (below the Novosibirsk dam site) to Novosibirsk, 36 km; INCOMPLETE, no mean depth",
        planform="'oseredok' type: mid-channel shoals with large stable islands, straight, along the right valley wall; sand bed with gravel and rock outcrops (source)",
        period_migration="1901-1904 navigation chart against 1940-1948 topographic map ('average for 40 years'); before the dam",
        migration_rate_m_per_yr=g(P, 3),
        migration_metric=("banks only: mean annual bank washout 2.6 m/yr x total length of the washout front 36 km (100 percent of the reach) / "
                          "reach length 36 km. Vegetated bank lines only (mobile bars excluded by the source); island washout 4.6 m/yr not "
                          "included (no front length given). Assumes the tabulated mean is the mean over the eroding front"),
        migration_source=PO + ", Table 10 (p. 295) and p. 311",
        period_sediment="long-term mean gauged suspended loads; bank volumes for the same 40 yr",
        bedload_m3_per_yr_solid=g(q_solid, 4),
        bedload_method=("MORPH-B (from planimetry, closed with gauged suspended load): bed ('channel facies') load at Novosibirsk = total load "
                        "from the mass curve (suspended at Ogurtsevo 9.0 + tributaries 0.4 + bank and island erosion 0.6 - silting 0.4 = 9.6 "
                        "million m3/yr) - gauged suspended load at Novosibirsk 6.5 = 3.1 million m3/yr, at a 'volume-weight' of 2 t/m3. "
                        "Nine tenths of it is the difference of two gauged suspended loads (each good to 20 percent by the author's own "
                        "figure), read as suspended load turning into bed load or as bed erosion; the author: 'only some index of the "
                        "probable trend'. Sampler bed load (g/s) is printed and rejected by the author"),
        bedload_source=PO + ", Table 9 (p. 293-294) and p. 312-313",
        suspended_load_note="SUSP_M3_SOLID_PER_YR=4905660; gauged suspended load at Novosibirsk 6.5 million m3/yr at 2 t/m3 (x 2000/2650 here); Ogurtsevo 9.0",
        width_m=g(b),
        width_definition="midpoint of 'The width of the channel is 700-800 m' (stage not stated); the source also uses 'a mean width of the channel of about 1 km'",
        width_source=PO + ", p. 310 and p. 313",
        depth_m="",
        depth_definition="not entered: 'the depth ranges from 1.4 to 5.3 m', stage not stated, no mean",
        depth_source=PO + ", p. 310",
        slope="0.00011 (printed 0.11, unit read as per mille by the reader agent)", Q_mean_m3s="1740", Q_bankfull_m3s="7240 (mean annual maximum at Novosibirsk, not bankfull)",
        D50_mm="not given for this reach",
        bank_material_vegetation="floodplain 4.5 m high above low water (source); channel-facies sand under a thinner floodplain facies",
        lambda_p_used="0.35", Xi="",
        Xi_notes=("No Xi from xi.py: no mean depth. Bracket in morph_rows_output.txt with the two ends of the printed depth range. The flux is "
                  "weak (difference of two suspended-load gauges) but it is NOT the bank erosion rewritten: net bank erosion supplies 0.2 of the "
                  "3.1 million m3/yr. First sand-bed river with a morphological bed-material estimate in the database"),
        status=("Table 10 READ by me on the page image; prose numbers READ by me in the OCR text (2.6 m/yr, 100 percent, 9.6 - 6.5 = 3.1, "
                "700-800 m, 1.4 to 5.3 m, 2 t/m3); Table 9 entries (0.4, 0.6, 0.4) read from the page image by a reader agent. INCOMPLETE. "
                "Choices made here: width midpoint; banks only; 2 t/m3 to solid with 2650 kg/m3"),
        notes="Third search (morphological methods). Mean flow and mean annual maximum from the source's Tables 2 and 5 as read by the reader agent.",
    )
    return [r]


def main():
    rows = []
    rows += fraser()
    rows += chetco()
    rows += waimakariri()
    rows += ob()
    say("=" * 100)
    say("NUMBERS QUOTED IN MORPHOLOGICAL.md THAT ARE RATIOS OF NUMBERS ABOVE OR OF NUMBERS READ IN A SOURCE")
    say("  Fraser P, existing row (4.49 m/yr, 1943-1971, 33.2 km) / new row (2.125 m/yr, 1952-1984, 45 km) = %s" % g(4.49 / 2.125, 3))
    say("  Fraser, 1 - (budget / sampled) = %s; 1 - (step length / sampled) = %s; 1 - (Neill / sampled) = %s"
        % (g(1 - 200.0 / 227.0, 3), g(1 - 170.0 / 227.0, 3), g(1 - 150.0 / 227.0, 3)))
    say("  Fraser, b / L over Xi: 0.102 / 0.062 = %s; 0.183 / 0.0545 = %s" % (g(0.102 / 0.062, 3), g(0.183 / 0.0545, 3)))
    say("  Chetco morphological influx: high / low of the 1995-2008 time-weighted range = %s; within 1995-2000, 52,000 / 3,000 = %s; "
        "lowest to highest over all intervals, 3,000 to 197,000 m3/yr" % (g(8.28e4 / 3.22e4, 3), g(52000.0 / 3000.0, 3)))
    say("  Feshie (Wheaton et al. 2013; AGENT-read): sum of four annual erosion volumes 2269 + 5681 + 1856 + 8806 = %g m3; "
        "/ direct 2003-2007 difference 12,946 m3 = %s" % (2269 + 5681 + 1856 + 8806, g((2269 + 5681 + 1856 + 8806) / 12946.0, 3)))
    if "--write" in sys.argv:
        with open(CSV, newline="") as f:
            rd = csv.DictReader(f)
            cols = rd.fieldnames
            old = list(rd)
        for r in rows:
            missing = [c for c in cols if c not in r]
            extra = [c for c in r if c not in cols]
            if missing or extra:
                raise SystemExit("row %s: missing %s extra %s" % (r["reach"], missing, extra))
        keys = {(r["river"], r["reach"]) for r in rows}
        kept = [r for r in old if (r["river"], r["reach"]) not in keys]
        with open(CSV, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=cols, quoting=csv.QUOTE_MINIMAL)
            w.writeheader()
            w.writerows(kept + rows)
        say()
        say("rivers.csv: %d rows kept, %d rows written by this script, %d total" % (len(kept), len(rows), len(kept) + len(rows)))


if __name__ == "__main__":
    main()
