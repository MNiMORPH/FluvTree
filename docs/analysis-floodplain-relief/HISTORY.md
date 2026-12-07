# Why floodplain relief caused problems: the record

STATUS: COMPLETE (2026-12-07; see end)

Question (Andy, 2026-12-07): did relief start to cause problems when the channel
aggraded to a level comparable to the relief, and what is recorded about why?

## Sources checked

- Session transcript /home/awickert/.claude/projects/-home-awickert-models-FluvTree/3a19f76b-4432-4709-9390-40d67e5302d9.jsonl (2026-11-26 to 2026-12-07, this project's main session) and its subagents/
- Session transcript /home/awickert/.claude/projects/-home-awickert-models-FluvTree/4fd69dbf-d3b7-42b4-aeb8-7a9098b98b09.jsonl (ends 2026-11-04; predates relief)
- Session transcript /home/awickert/.claude/projects/-home-awickert-Dropbox-Papers-InProgress-MississippiTerraces/c6a8cad0-4cd3-4474-81d5-92b48f5f6ca0.jsonl

## Findings

### F1. 2026-11-29: the recorded mechanism (bank height falls below the relief)

Source: main session transcript 3a19f76b-...jsonl, lines 12701 to 12799 (timestamps 2026-11-29T18:04Z to 18:26Z);
the same events are logged in docs/CHECKLIST-gravel-river.md (entries of 2026-11-29 written at 18:04, 18:09, 18:22Z).

Case: gravel filling run (head cells filling), capacity sediment partition (`sediment_partition="capacity"`,
then new), banks 0.07 yr, width relaxed, no seed. Probe `docs/analysis-gravel-threshold/head_first_year_probe.py 0.1 14`,
output `head_capacity_s0.1.txt`.

- Record (assistant, 18:04Z): capacity rule, no relief: 2,000 yr in 171 s; 0.03 m: 2,000 yr in 242 s;
  0.1 m: 15 yr in 298 s, 148 parts beyond one a year. "Not diagnosed."
- Record (assistant, 18:09Z), one section Q 100, slope 0.005, channel 93 m: the floodplain's share of the load
  at bank 0.10 m is 0.1134 (no relief), 0.1384 (0.03 m), 0.3994 (0.1 m), 0.8599 (0.2 m); at bank 0.63 m it is 0.
- Record (assistant, 18:11Z): in the taper range q_s ~ d^9, so relief multiplies floodplain load by
  [(1+e)^10 - (1-e)^10]/(20e), e = s/x (stage above bank top): 1.28 at e 0.15, 5.8 at 0.5, 51 at 1.0.
- Record (assistant, 18:22Z, checklist entry same text): "Slow: no solve was accepted unconverged." Failed solves
  by year: 4 in year 0, none in years 1 to 7, then 23, 23, 20, 21 in years 8, 10, 11, 12. "The head channel
  does not fill: bank 0.043 to 0.049 m through year 8, with 0.78 to 0.93 of the water over the floodplain, while
  its width falls from 85.65 m (1 yr) to 24.55 m (8 yr) and 8.93 m (8.69 yr); the failures begin there." Then the
  width swings (47.69, 22.00, 28.31, 25.06 m) and the banks of the head and cell 1 swing within weeks.
  Hypothesis stated, untested: relief gives the floodplain a large share of deposition when the channel is
  shallow, so the floodplain rises as fast as the channel bed and the bank stops falling.
- Andy (user message, 2026-11-29T18:26:21Z), verbatim: "This is an extremely sensible failure. The failure
  occurs when the channel depth becomes lower than the floodplain relief. In fact, it becomes lower than half
  the floodplain relief, which is the point at which I believe half of the floodplain is actually deeper than
  the channel. At this point, it should actually be acting just like floodplain. ... I believe that this
  requires some kind of rule, possibly with a taper or possibly with some other numerically stable transition,
  in which when the channel becomes simply floodplain-like, then it ceases to be a channel, and we can have a
  consistent rule that works whether or not we have any floodplain topography. ... With very little floodplain
  topography, it seems that we perhaps got lucky, and the rule still worked. But with significant floodplain
  topography, it's different, and that's what we're seeing here."

Note: relief s = 0.1 m here means bands from bank top - 0.1 to + 0.1 m; the stalled bank 0.043 to 0.049 m is
below s and about s/2, matching Andy's "lower than half the floodplain relief".

### F2. 2026-11-29: what was tried after Andy's diagnosis (switch, then blend, then removal)

Source: main session transcript, lines 12830 to 13063 (2026-11-29T18:38Z to 20:37Z). All runs: gravel filling,
capacity partition, 270 s budget, six runs together.

1. Binary erase (assistant, 18:38Z): channel erased when bank height <= relief s (bed no lower than the
   floodplain's lowest band); none forms that shallow. "At the stalled bank height of 4.5 cm, 27.5 % of the
   floodplain was lower than the channel bed." Reached: none 2,000 yr; 0.03 m 1,348 yr; 0.05 m 47 yr;
   0.1 m 1,959 yr (was 15); 0.2 m 53 yr; 0.3 m 55 yr. "The starting channel's banks are 0.63 m, so a relief of
   0.3 m spans almost the whole bank height, and most channels fall under the new rule."
   Andy (19:00:50Z): "it also can create oscillations between steps and very slow solves. And it becomes very
   arbitrary. I believe that what we need is a rule that allows the channel to gradually blend into the floodplain."
2. Blend (a taper on the bank laws by depth relative to relief; 19:36Z): bank laws see
   H_b = [max(H+s,0)^2 - max(H-s,0)^2]/(4s) (= H for H >= s), and widening and narrowing are multiplied by
   chi = clip(1 - q_f/q_c, 0, 1). Andy chose (19:15:38Z) "the depth at which the channel and corrugated floodplain
   carry the same load per unit width as the point to which the channel vanishes". Result: none 2,000 yr;
   0.03 m 34 yr; 0.05 m 17; 0.1 m 28; 0.2 m 24; 0.3 m 53. "the head ends with banks of 0.4 to 2.9 m".
   Explanation given (19:54Z): the blend only froze the width; channel and floodplain stay two surfaces and
   "Leaving the channel in place is what lets its banks drift afterwards, which is the likely cause of the slow
   runs" (20:02Z, stated as likely, not tested).
3. Removal at equal load (20:11Z), tolerance 1 % (assistant's choice): flat floodplain 64 yr in 284 s, 10 erased
   / 9 formed (was 2,000 yr). Assistant: the smallest channel that holds is 0.25 to 0.45 m deep and relief
   settings were 0.03 to 0.3 m; "Where the two are comparable, a newly formed channel is barely distinguishable
   from the corrugations, so it would form and be removed again in turn." Relief set aside ("off by default and
   stays in the code as a held trial").
4. Andy (20:17Z) reversed the blend, kept as option `channel_blend` (off). Flat floodplain, blend off: 2,000 yr,
   2 erased / 0 formed; blend on: 68 to 75 yr, 11/10 and 56/55 (20:24Z).
   Andy (20:37:35Z): "let's put the channel blend and the floodplain topography all in this pile of things to
   manage later. ... This edge and this discrete definition of channel versus floodplain is something that we
   need to find a way to actually truly blend, rather than simply finding better and better patches for."

### F0. 2026-11-28: relief introduced, and the first problems recorded

Source: main session transcript, lines ~10313 to ~11400 (2026-11-28T23:08Z onward; assistant reports).
- Relief entered as a numerical aid for the stalling gravel run (realistic banks, 0.07 yr), justified by the
  Minnesota (Jordan) rating-curve rollover: "A floodplain relief of up to about 0.2 of the bank height is
  consistent with this record and is not required by it." Andy (23:09:30Z): "A rectangular channel below and a
  floodplain with variable relief seems a good possibility".
- First scan: works from 0.05 to about 0.15 m ("0.09 to 0.26 of the starting bank height", bank 0.63 m); "fails on
  both sides for reasons I have not found". 0.2 m worse than no relief; instant banks worse with relief.
- Relief changes the result: head channel 114 m wide at 0.05 m, 65 m at 0.15 m.
- With forecast-and-switch: "Relief of 0.3 m: fails within 11 years; the banks there grow to almost 5 m, which is
  a different regime that I have not looked at." Open list item: "At 0.03 m the run stalls near year 100. At
  0.3 m the banks grow to about 5 m and it fails within 20 years; I have not looked at why." Also: the starting
  channel is found as if the floodplain were flat, so with relief the run begins out of balance.
- Interpretation (mine): at 0.3 m the relief is about half the 0.63 m starting bank, the regime Andy names; but
  the recorded symptom there is banks growing, not a channel filling to the relief. No cause was recorded.

### F3. 2026-12-01 to 2026-12-04: relief held; Andy's "This caused errors" refers back

Source: main session transcript. Compaction summaries of 2026-12-01T20:50Z (line 14157) to 2026-12-04T04:15Z
(line 20462) list relief only as a held item ("Floodplain relief `_floodplain_relief` (off; set aside)"; "Held
for AW / later: true blend of channel into floodplain; floodplain relief"). The 2026-12-02 law face "Raises
NotImplementedError with floodplain relief" (summary at line 16234). No relief run is recorded in that span.
On 2026-12-04 the assistant listed relief as one of three "roughness variants" (07:10Z) and noted, read but
not run, "With relief on, the floodplain is wet below bank height ... The floor's search for its depth threshold
starts from the in-bank critical depth, so this is a place it could look in the wrong range" (07:11Z).
Andy (2026-12-04T07:16:15Z): "Currently, do not use floodplain relief. This caused errors. Just use the
different roughness and channel in floodplain and use dboard. We can bring back relief later."
No new relief error occurred between 11-29 and this message, so "caused errors" refers to the 11-28/11-29 runs
(F0 to F2). This agrees with NOTES.md.

### F4. docs/CHECKLIST-gravel-river.md (2026-11-29): the run-by-run record, in one place

Items 3 to 5 and 9 (lines 20 to 39) hold relief as open: "3. The two floodplain reliefs that fail. 0.03 m (stalls
near 100 yr); 0.3 m (banks grow to about 5 m; fails within 20 yr; not examined)"; "4. The starting channel with
relief ... starts out of balance (bank stress 0.99 of its threshold; narrowing and no widening)".
The log shows the effect of relief changed sign with each change to the solver (all gravel filling, 0.07-yr banks):
- width relaxation (line 105): 0.3 m 2,000 yr; 0.2 m 2,000 yr; 0.03 m 100 yr; none 105 yr.
- reforming trial (line 142): 0.03 m 1,873; 0.05 m 2,000; 0.2 m 1,846; 0.1 m 133; none 113 yr.
- seed removed (line 171): 0.2 m 2,000; 0.1 m 105; 0.03 m 56; none 58 yr. "Every erased channel was formed again.
  Not diagnosed."
- capacity partition (line 236): none 2,000; 0.03 m 2,000; 0.1 m 15 yr. Then F1, F2.
- line 134: relief lowers the channel Froude number at fixed depth (0.96, 0.94, 0.91, 0.77 at 0, 0.05, 0.1, 0.2 m)
  and turns dE/dh from -0.22 to +0.26.
- line 191: with 0.1 m the head stalls with "a bank of 0.14 m" in the first year (no relief: 0.04 to 0.07 m).
Interpretation (mine): only the capacity-rule case (F1) was diagnosed to a mechanism. The other failures with
relief (0.03 m stall, 0.3 m banks growing to 5 m, 0.05 m reforming) were recorded and never diagnosed.

### F5. 2026-12-07 (today's NOTES.md): where the mechanism shows now, and F_jump

- NOTES.md section 3 table (line 84) lists the capacity-partition stall at 0.1 m as "slow, not failed: the head
  channel narrows to 8.9 m, then its width swings" but does not carry Andy's diagnosis of 2026-11-29T18:26Z (F1)
  or the switch/blend/removal that followed it (F2). That is the record it missed.
- NOTES.md 6.2 (gravel run, present defaults, 300 yr): no run fails at 0 to 0.3 m; 0.1 m head erased in year 1.
  So the F1 stall does not recur at 0.1 m under today's defaults (face rule "law" and others since 11-29).
- NOTES.md 6.5 (instant banks, 0.2 m): slow, "the head keeps a channel with a bank of 0.145 to 0.155 m, under
  the relief" for 155 yr; 49 failed solves. This is the F1 state (bank stalled below s) recurring today; it was
  not examined further.
- NOTES.md section 7 item 2: "Ground below the bed where the bank is lower than the relief (H < s) ... happens
  in every channel that fills ... and in every cell without a channel". Section 8 item 2 proposes s = r H (not
  built). "Scaled form" in NOTES means `hydraulics_form="scaled"` (h / h_ref), not a relief scaled by depth.
- F_jump (tests/mixed_regime_cases.py line 217): synthetic. "banks 0.3 m; slope of in-bank Froude 1.5 then
  0.45": a 20 km reach (module docstring), GravelClosure(D=0.03), fixed bed, slope break at mid-reach. Not the
  Beaver Creek (Whitewater) junction, which NOTES treats separately (6.1, 6.4). Fixed bed, so no aggradation.
  NOTES 6.3: Newton converges in every pass; the floor's anchor iteration (`_flow_only`) does not settle in 50
  passes at relief 0.25 and 0.3 m (0.83 and 1 of the bank), and given 200 settles on the subcritical branch.
  Interpretation (mine): this shares the geometric condition (s comparable to H) with Andy's mechanism but not
  the process; it belongs to the floor's anchor iteration, which relief exposes.

## What was tried that reduces relief with channel depth

- 2026-11-29 binary erase at H <= s (commit bb060a5): cured 0.1 m, others slow; Andy rejected switches.
- 2026-11-29 blend (commit 46fcc4e): bank laws see H_b = [max(H+s,0)^2 - max(H-s,0)^2]/(4s), i.e. the relief
  seen by the banks falls as the channel shallows; bank laws faded by chi = clip(1 - q_f/q_c, 0, 1). Every
  relief case slower (17 to 53 yr), head banks grew to 0.44 to 2.9 m. Not diagnosed.
- 2026-11-29 removal at chi < 0.01 (commit af57be0): flat floodplain slowed to 64 yr (channels reformed 9 times).
- Andy reversed the blend (now `channel_blend`, off) and set relief aside (20:17Z, 20:37Z).
- s = r H: proposed 2026-12-07 (NOTES section 8), never built or run.
No record of relief itself (the flow or load bands) being tapered by depth; the blend tapered only the bank laws.

## Summary of the record

Recorded mechanism (Andy, 2026-11-29T18:26Z, from the assistant's probe of 18:22Z): under the capacity
partition with s = 0.1 m, the filling head channel stalled at a bank of 0.043 to 0.049 m (about s/2), because
relief raises the floodplain's share of transport steeply when the channel is shallow (q_s ~ d^9 in the taper
range; share 0.40 at bank 0.1 m, s 0.1 m), so the floodplain took deposition as fast as the bed and the bank
stopped falling (assistant's hypothesis, untested). The leftover channel narrowed (86 to 9 m in 8.7 yr) and
then the solves failed and widths swung. Andy's reading: once the channel is shallower than about half the
relief it is floodplain-like and must stop being a channel, by a smooth rule. Every rule tried for that
(switch, blend, removal) made the runs slower or was rejected, and relief was set aside. The other relief
failures of 11-28/11-29 (0.03 m stalls; 0.3 m banks to 5 m; 0.05 m reforming) were never diagnosed.

STATUS: COMPLETE (2026-12-07)
