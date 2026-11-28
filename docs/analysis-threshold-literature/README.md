# The threshold of gravel motion as a continuous transition: reading and candidate laws (2026-11-28)

AW, 2026-11-28: "Let's take a data-driven rounding, which should help the numerics as well as help some realism
... see if this can help you to come up with a good functional form to test and study the threshold of motion and
to create a more continuous gravel transport formula." Then: "We could continue to use the Wong and Parker
approach with a tapering or a rollover. That seems appropriate. And we could include the possibility to include,
for example, the Parker 1990 or Wilcock and Crowe 2003 formulas." And: "several options inside of FluvTree's
dynamic river component. One is the basic Wong and Parker, which can be used for tests for equivalence with GRLP.
The next is a Wong and Parker with the fit ... Third and fourth possibilities include Wilcock and Crowe and Parker
1990."

**What exists.** Four transport laws in the gravel closure (`GravelClosure(transport_law=...)`, 147460a,
`tests/test_gravel_transport_laws.py`): `wong_parker` (default, GRLP's), `wong_parker_tapered`, `parker_1990`,
`wilcock_crowe`. On the gravel run that stalled at 9 yr, the tapered law reaches 910 yr and Wilcock and Crowe the
end at 2,000 yr (`../analysis-gravel-threshold/README.md`).

| File | What |
|---|---|
| `BRIEF.md` | the three agents' brief |
| `continuous-transport-laws.md` | agent: laws that are continuous through the threshold (Parker, Wilcock and Crowe, Paintal, Einstein, pickup probability) |
| `grain-shape-and-onset-physics.md` | agent: Deal et al. on grain shape, Houssais and Jerolmack on creep, Wiberg and Smith and Lamb et al. force balance, turbulence |
| `bed-structure-and-variability.md` | agent: Masteller, friction-angle distributions, patches, stress distributions across a reach (Lisle, Monsalve), history |
| `laws.py`, `forms.py`, `forms_output.txt` | the candidate laws and their values side by side, computed |

The three reports are the agents' reading; each marks what it read in the paper and what it did not. Read by me
in AW's own copies (`~/Dropbox/references`): Parker (1990), eq. 5, 6, 9 and 19 and p. 420; Wilcock and Crowe
(2003), eq. 6 and 7.

## The taper on Wong and Parker

With `W* = q* / tau***1.5`, Wong and Parker (2006) is `W* = phi (1 - tau*_c / tau*)**1.5`. Below a join
`tau*_j` the taper is a power law, `W* = W*_j (tau* / tau*_j)**m`. Its logarithmic slope is `m`; Wong and
Parker's is `1.5 (tau*_c / tau*) / (1 - tau*_c / tau*)`, which rises without bound towards the threshold. They
are equal at

    tau*_j = tau*_c (m + 1.5) / m ,       W*_j = phi (1.5 / (m + 1.5))**1.5 ,

so that value and slope are continuous with no free constant but `m`:

    q* = phi (tau* - tau*_c)**1.5                               tau* >= tau*_j
    q* = phi (tau*_j - tau*_c)**1.5 (tau* / tau*_j)**(m + 1.5)    tau* <  tau*_j

`m = 7.5`, the exponent that Wilcock and Crowe fitted to flume data below their reference stress (down to about
0.5 to 0.7 of it; agent's reading of their Fig. 6), gives `tau*_j = 1.2 tau*_c` exactly: the stress of the
self-formed channel with `epsilon = 0.2`. The law, the channel and its load are then GRLP's at and above the
channel's own stress. `m = 14.2` (Parker, 1990, who writes that the low branch "was motivated by the work of
Proffitt and Sutherland and Paintal", with the exponent chosen for a smooth match) gives 1.1056.

From `forms_output.txt`: at the stress of the sheet over the filled valley of the test river, 0.467 of the
threshold, `q*` is 0 (sharp), 8.007e-07 (m = 7.5), 1.995e-09 (m = 14.2), 5.278e-09 (Parker 1990), 2.535e-07
(Wilcock and Crowe); at the join of m = 7.5 it is 3.911e-03. The reference Shields stress (where `W*` = 0.002) of
the tapered law is 0.0309 (m = 7.5) or 0.0411 (m = 14.2), inside the published range for gravel (0.021 to 0.045,
agent's table).

Why a taper is admissible: Wong and Parker's data lie at Shields stresses above about 0.057 and `W*` of about
0.15 and more (agent's reading of their Fig. 8); their 0.0495 is a fitted constant, and nothing measured
constrains the law at or below it.

## Set aside for now: the reach-averaged law

Wong and Parker applied locally and averaged over a gamma distribution of local stress about the section mean
(Monsalve et al., 2020, Oak Creek: shape 7.49 at low flow to 3.69 at bankfull; agent's reading) has a closed form
(`laws.gamma`) and runs best of all (2,000 yr with 0 or 1 failed solves). It is not an option of the closure:
it raises the load at the channel's own stress 2.57 to 3.76 times (`forms_output.txt`), so it is a different
equilibrium river and not a taper, and the one measured distribution is for a small channel with bars, not for a
sheet over a valley floor. It is the candidate if the question becomes the spread of stress within a section.

## Not used yet

Deal et al. (2023): grain shape moves the threshold by about 10 % among natural gravels (agent's arithmetic) and
their law has a sharp threshold. Masteller et al. (2019, 2025) and Johnson (2016): the threshold drifts with flow
history (onset Shields stress 0.03 to 0.26 at the Erlenbach); an evolving threshold is a state the model does not
carry. Lamb et al. (2008): threshold rising with slope, `0.15 S**0.25`. Each is in the reports.
