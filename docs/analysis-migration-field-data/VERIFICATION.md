# Review of the partial field database (main session, 2026-11-27)

COMPLETE for the rows present at commit b824ff6. The agent that built `rivers.csv` stopped on a usage limit; this
is an independent check of what it left. Later rows need their own check.

## What was checked, and how

| row | inputs checked against the source itself | result |
|---|---|---|
| Sacramento (4 rows) | Constantine et al. (2009), local PDF: Table 1 (bankfull width 315 and 210 m, depth 4.7 and 6.3 m, slope 0.00035 and 0.0002) and Sect. 2 ("about 4 m/y", cited there to Constantine, 2006) | confirmed |
| Sacramento, flux | Singer and Dunne (2006), Tables 1–2 (106, 376 and 19 kt/yr) | **not checked: PDF not on disk, link not recorded** |
| Powder | Martinson (1984), downloaded again: Table 2 areas and channel lengths; "No bedload data were available"; bedload "about 1.7 percent of the total"; bankfull 5,600 ft³/s. Migration recomputed: 1.88 m/yr | confirmed |
| Powder, width and depth | `usgs_depth_output.txt` read (4 measurements, the ±25 % band is the agent's choice); the API query was not run again | read, not rerun |
| Tanana | Burrows et al. (1981), downloaded again: 298,000 t/yr bedload and 20.7 Mt/yr suspended near North Pole (297,000 in its summary table). Brown et al. (2020): "0.08–0.13 km²/year per 10-km reach" over six sites | confirmed; **width and depth (27 measurements of its Table 1) not rechecked** |
| Minnesota | Lauer et al. (2017), local PDF: 6.17 km², 4.53 km², 146.5 km, 0.38 m/yr; width 107.3 m; 1.6e6 Mg/yr with 28 % coarser than 62.5 μm | confirmed |

`xi.py` reproduces `xi_output.txt` (the saved file has two more closing lines), and leaves `rivers.csv` unchanged.
Every Xi was also recomputed apart from the script, from the inputs above, and agrees to the digits given.

## How Table 2 of Wickert et al. (2013) forms Xi

Recomputed from the table's printed columns: $q_s = Q_s/(b h)$ reproduces the printed $q_s$ in all nine runs, and
the printed $\Xi$ equals $P/q_s$ (for example BV-1: 1.5554/1.52 = 1.023, printed 1.02), **with no factor of
$(1-\lambda_p)$**, although Eq. 29 has one. With the paper's porosity of 0.39 the two differ by 0.61 (BV-1 would be
0.624). They agree only if the tabulated $Q_s$ is a bulk (deposit) volume. The field formula used here,
$\Xi = P\,(1-\lambda_p)\,b\,h/Q_{s,\mathrm{solid}}$, follows Eq. 29. **For AW to say which was meant**; it moves
every laboratory value by at most a factor of 0.61.

## What the rows are worth (interpretation)

| river | Xi | what limits it |
|---|---|---|
| Tanana (braided, gravel and sand) | 0.0375 to 0.061 | the best row: measured bedload, and an eroded area per reach length. But the migration is a range over six Alaskan sites, not this reach's value; it counts only vegetated land lost; one gauge section stands for a braided belt; 1984–2017 against 1974–79 |
| Powder (meandering, sand and gravel) | 0.00835 | a true reach-mean migration, but the bedload is a formula share (1.7 %) of a rounded suspended load |
| Sacramento (meandering, gravel and sand) | 0.024 to 0.48 | the flux is a model result that changes 20-fold along the reach (19 to 376 kt/yr), and so does Xi; the migration is a mean over bends, quoted second-hand |
| Minnesota (meandering, sand) | 0.00078, with suspended sand as the flux | no annual bedload; not comparable with the others |

No row yet pairs a measured bed-material flux with a reach-mean migration rate measured over the same years on the
same reach. Field values so far lie at or below the bottom of the laboratory range (0.06 to 1.02 as printed).

## Second pass (2026-11-27, later): rows added by the second agent

`rivers.csv` was **not in any commit** until now: the repository ignores `*.csv`, so commit b824ff6 held the
scripts and logs without the database. It is now added by force. The second agent's rows (13 rows, 8 rivers) were
recomputed here from their stated inputs and agree with the Xi in the file. **Their sources were not reopened by
the main session**: the Fraser field guide (Church et al., 1990) refuses a scripted download, so the Fraser row
(Xi = 0.15: measured bed load at Agassiz 1967–1982, eroded area per reach length 1943–1971, one gauge section at
the mean annual flood) rests on the agent's reading of the page images. The statements above that no row pairs a
measured flux with a reach-mean migration, and that the Tanana spans 0.0375 to 0.061 as a six-site range, are
superseded by `REPORT.md`.

## Third pass: the morphological-method rows (2026-11-27)

A third agent added 6 rows (19 rows, 11 rivers) and `MORPHOLOGICAL.md`. `REPORT.md` and the sections above still
say 13 rows and 8 rivers; they describe the state before this pass.

- The 13 earlier rows are byte-identical to commit faa128b (`cmp` of the first 14 lines of `rivers.csv`).
- Fraser, Agassiz to Mission, 1952–1984, both new rows with a Xi: I reopened McLean and Church (1999) and found
  every input in its text: 45 km reach, 512 m width and 6.6 m mean depth at the mean annual flood, 306 ha eroded
  against 278 ha deposited, budget inflow 4.012e6 m3 (1952–1984), gravel bulk density 1.6 t/m3 and porosity 0.4,
  200e3 t/yr from the budget, 227e3 t/yr from bed-load sampling and rating (1967–1986). Recomputed apart from the
  agent's script: P = 2.125 m/yr; Xi = 0.0620 (budget) and 0.0545 (sampled). Both agree with the rows.
- Not checked by me: the Chetco, Waimakariri and Ob' rows (none carries a Xi), and every number marked AGENT in
  `MORPHOLOGICAL.md`.
- The earlier Fraser row (0.15) and these differ in the erosion rate (4.49 m/yr over 33.2 km, 1943–1971, against
  2.125 m/yr over 45 km, 1952–1984) and in the bed load (65,660 against 75,225 and 85,660 m3 solid/yr); the section
  is the same.
