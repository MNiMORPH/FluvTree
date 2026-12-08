# Why Newton solves fail (analysis/newton-failures)

STATUS: IN PROGRESS

Branch analysis/newton-failures, from feature/dynamic-width at 22fa6ab. Queue item 5.
Analysis only; src/ unchanged.

## Log

### 1. Instrument (newtonlog.py, summarize.py)
`newtonlog.py` replaces `_newton` with a line-for-line copy that records every solve
(part, iterations, each line-search trial: refused for a depth or a held bank height
<= 0 'neg', width without value 'none', 'worse' in max |res|, 'ok'), the residual
history, and where the largest residual sits; it deep-copies the solver at the entry
of each failed solve (first 40). Identity: end states of cases D and B bitwise equal
to an unpatched run (44 and 40 solves logged, so the patch was live).
Cases: A, B, C, D of docs/analysis-width-speed/bench.py; E = long-tier
`test_a_tributary_with_no_channel_at_the_junction_cuts_one_again[31-40]`, the first
12 of its 40 steps of 5 yr.

| case | solves | failed | residual evaluations | in failed solves | time in failed |
|---|---|---|---|---|---|
| A scaled-hydraulics, tributary off, 20 yr, both forms | 74 | 36 | 13,570 | 13,096 (97 %) | 49.8 of 52.6 s |
| B confluence 40 x 25 yr | 40 | 0 | | 0 | |
| C light Beaver Y, two flows, modal, 3 x 1 yr | 110 | 53 | 12,781 | 12,007 (94 %) | 84.0 of 93.5 s |
| D doubled discharge, then 2 x 0.5 yr | 44 | 19 | 2,653 | 1,772 (67 %) | 7.1 of 11.5 s |
| E tributary stripped, 12 x 5 yr | 26 | 7 | 2,764 | 1,858 (67 %) | 11.6 of 18.9 s |

(Wall times under load from three runs in parallel.)
