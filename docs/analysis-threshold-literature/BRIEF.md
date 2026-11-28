# Brief: the threshold of gravel motion as a continuous transition (2026-11-28)

Andy Wickert's request (dictated, 2026-11-28): "Let's take a data-driven rounding, which should help the numerics
as well as help some realism. The strict threshold of motion assumes fully known flow going around a sphere that
is inside a pocket at a particular angle on a uniform bed that has its own angle. Different grain sizes alter the
stress and the pocket geometries, which led to Gary Parker's equal mobility in gravel bed rivers ... There are
also irregularities on the beds in which we have patches that are higher and lower into the flow. We have gravels
that are not spherical ... I would like you to look through the literature and see what you can find in terms of
how the threshold of motion is affected by these variations, and to see if this can help you to come up with a
good functional form to test and study the threshold of motion and to create a more continuous gravel transport
formula." He names Gary Parker, Eric Deal's recent flume studies, and Claire Masteller's work.

## Why (the model's problem)

FluvTree (river long-profile model) moves gravel with a Meyer-Peter and Mueller type law,
`q* = 3.97 (tau* - 0.0495)**1.5` (Wong and Parker, 2006), zero below the threshold. When a channel fills and the
flow spreads over the valley as a sheet at about half the threshold stress, the load and all its derivatives are
exactly zero, and the implicit solver stalls. An arbitrary rounding of the corner (width 0.1 of the threshold)
let the run go 11 times further. Wanted: a rounding with a physical and empirical basis: a transport law that is
continuous and nonzero below the nominal threshold, matches the standard law well above it, and whose transition
width comes from data.

## What each report must give

1. Functional forms, written out in full with every constant, the range of the data behind them, and the source
   (paper, equation number, page). Dimensionless transport against Shields stress (or against stress over a
   reference stress).
2. Numbers for the width of the transition: how far below the nominal threshold measurable transport persists,
   how fast it falls off (exponents), and the spread (standard deviation, coefficient of variation, range) of the
   critical or reference stress from each cause of variation.
3. For each number and equation: whether you read it in the source itself (say which page, equation, or figure)
   or in a secondary source, or recall it. Mark anything not read in a primary source UNVERIFIED.
4. What bears on a river at field scale as against a flume.

## Rules

- Reading only: web search and fetching pages and papers. Do not install or run software, and do not edit any
  file outside your own report file.
- Create your report file at once, with `STATUS: IN PROGRESS` as its first line; append each confirmed finding
  the moment you have it; keep a log of every source checked, dead ends and paywalls included; set
  `STATUS: COMPLETE` when done. Nothing you find may live only in your context.
- Do not invent citations, equations, or constants. A paywalled paper is reported as paywalled, with what the
  abstract says.
- American English. No em-dashes. Plain prose and tables.
- Do not commit to git.
