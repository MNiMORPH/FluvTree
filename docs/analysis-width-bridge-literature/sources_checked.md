# Sources checked

## Repository context (read only)
- docs/PLAN-simple-models-and-width-bridge.md: read in full. B1 = exponential relaxation experiment; B2 coupling; probe numbers (well conditioned at frozen width; singular 0.1 to 1 yr with 0.07 yr banks).
- docs/note-width-relaxation/width-relaxation.tex: read in full. Already derives b = b_eq + (b0 - b_eq) exp(-dt/tau), tau = (b_eq - b0)/G(b0), the exact separable form T(b) = int db/G, and shows backward Euler has 3 roots (250 m, 10 yr). The literature report must build on this, not repeat it.
- src/fluvtree/solvers/evolving_channel.py: read _width_root (L1778-1840), _reduced, _newton (L1842-1890). Width is eliminated per cell at every trial state (Schur-type reduction); Newton runs on (z_t, z_f, h) only; implicit-function derivative of b enters the Jacobian.
- docs/analysis-solver-literature/morphodynamic-codes.md Sects. E, F and its sources file: read. Already covers Zijlema 2019 (odd-even with two-cell mean face value; upwind cure), FLUVIAL-12, Siviglia et al. 2022. Not repeated here.
- docs/analysis-ottar-reading/FINAL.md, REPORT.md (head): read. OTTAR preprint egusphere-2026-1018 already read there; no e-folding expression in it.
- ~/models/OTTAR/ottar/ottar.py L223-226, L662-731: read. OTTAR integrates width by explicit forward Euler (update__simple_time_step); an unused `update` holds a commented-out sub-stepping cap at a fraction (0.1) of the distance to equilibrium; dynamic_time_step is a stub.

## ~/Dropbox/references (file-name search, 4559 entries)
- Searched names for: Wickert, Parker, Davy, Lague, Croissant, Yanites, Turowski, Lauer, Eke, Asahi, Stecca, Langendoen, Motta, Darby, Nagata, Mosselman, Pfeiffer, Phillips, Dunne, Jerolmack, Wilkerson, Limaye, Langston; and title words numer, implicit, newton, stiff, relax, multirate, splitting, schwarz, picard, quasi-steady, singular pert, asymptotic.
- PRESENT and relevant: Parker 1978 Parts 1 and 2; Parker et al. 2011 (meander migration framework); Wilkerson and Parker 2011; Eke, Parker, Shimizu 2014; Eke et al. 2014 (coevolution width/sinuosity); Davy and Lague 2009; Wickert and Schildgen 2019; Wickert et al. 2013; Wong et al. 2004 (erosional narrowing after dam removal); Cantelli, Paola, Parker 2004; Turowski 2018; Braun and Willett 2013 (O(n) implicit parallel); Langston and Tucker 2018; Phillips et al. 2022; Pfeiffer et al. 2017; Ferrer-Boix et al. 2016; Lauer et al. 2017 (air photos, not a model).
- ABSENT: Croissant et al. 2017, Yanites 2018, Stecca, Lague 2014 / Davy-Lague 2017, Lauer and Parker 2008, Asahi et al. 2013, RVR Meander, BSTEM manual, any numerical-analysis text (Jin, Pareschi-Russo, Hochbruck-Ostermann, Hairer-Wanner, Kelley, Cai-Keyes, Walker-Ni). Those go to the web.
- Wickert and Schildgen 2019 ESurf (local PDF, pdftotext): Sect. 2.1, Eq. 7, 18-20, Sect. 4 read. Width as algebraic closure; semi-implicit tridiagonal + Picard.
- Wickert et al. 2013 JGR (local PDF): abstract read, grep for exponential; unreworked fraction decays exponentially (abstract L18). Equations 14/23/25 not re-read (the relaxation note already cites them).
- Eke, Parker, Shimizu 2014 JFM 760 (local PDF): Sect. 4 p. 138-139 and Eq. 4.37-4.40 p. 145-146 read. Banks slow, bed quasi-steady; explicit dt cap.
- Eke, Parker, Shimizu 2014 JGR (local PDF): abstract, slump-block budget passage read.
- Parker et al. 2011 ESPL (local PDF): p. 72-73 (HIPS problems, time scale passage) read.
- Wong, Cantelli, Paola, Parker 2004 (local PDF): Sects. on governing eqs (Eqs. 8-16), numerical implementation read. Non-local width equation, upstream BC.
- Braun and Willett 2013 Geomorphology (local PDF): abstract, Sect. 2 (ordering), Sect. 3 (implicit, Newton for n != 1) read.
- Davy and Lague 2009 JGR (local PDF): grep for width: the xi-q model treats width only as a parameter; no width dynamics (lines 76, 101). Dead end for width numerics.
- Turowski 2018 ESurf (local PDF): grep: width and sinuosity rates as functions of bed cover; steady-state width; no numerical treatment of a stiff width. Dead end for numerics.
- Langston and Tucker 2018 ESurf (local PDF): grep: lateral bedrock erosion in a LEM; width evolves over kyr; no stiff-width treatment found. Dead end for numerics.
- Cantelli, Paola, Parker 2004 WRR (local PDF): grep only (Fig. 7 width vs time, experiments). Not used.
- Hochbruck and Ostermann 2010 Acta Numerica: KIT repository PDF https://publikationen.bibliothek.kit.edu/1000024914/1910360 (6 pp. only: pp. 209-213). Sect. 1 read in full.
- Croissant, Lague, Steer, Davy 2017 Nat. Geosci. 10, 680-684, doi:10.1038/ngeo3005: WebSearch (abstract-level summaries only); HAL page https://hal.archives-ouvertes.fr/insu-01575667 returned HTTP 503 (dead end for now).
- Yanites 2018 JGR 123, 1504-1527, doi:10.1029/2017JF004405: WebSearch abstract only. iu.tind.io PDF returned HTML (dead end).
- Iserles, Peplow, Stuart 1991 SIAM J. Numer. Anal. 28, 1723-1751, doi:10.1137/0728086: WebSearch abstract only (spurious steady states and period-2 solutions as bifurcations with step size h as parameter). Stuart and Peplow 1991 "The dynamics of the theta method" (SIAM J. Sci. Stat. Comput.): abstract summary only (theta != 1/2 generates spurious period-2 solutions).
- Humphries 1993 IMA JNA 13, 263-290: https://www.math.mcgill.ca/humphries/research/papers/13-2-263.pdf (scan with text layer; pdftotext). Abstract, Sect. 1, Sect. 2 through Theorem 2.3 and Example 2.8 commentary read.
- Pareschi and Russo 2005 J. Sci. Comput.: arXiv:1009.2757 PDF (20 pp.), pdftotext. Abstract, Sect. 1, Sect. 3 (Def. 3.1, Thm 3.1, remarks), Sect. 5 first test read.
- Jin 2022 Acta Numerica: arXiv:2112.05920 PDF, pdftotext. Abstract, Sect. 1 (AP definition, Fig. 1.2), Sect. 5.3 Eqs. 5.27-5.29, Sect. 6.1 read. (ins.sjtu.edu.cn copy not used.)
- Kelley and Keyes 1998 SIAM J. Numer. Anal. 35(2), 508-523, doi:10.1137/S0036142996304796: NCSU repository link returned HTML not PDF (dead end); trying other copies.
- PETSc TSPSEUDO manual page: read (WebFetch).
- Walker and Ni 2011 SIAM J. Numer. Anal. 49(4), 1715-1735, doi:10.1137/10078356X: core.ac.uk PDF blocked (403 via WebFetch; HTML via curl). NOT read.
- Cai and Keyes 2002 SIAM J. Sci. Comput. 24(1), 183-200: um.edu.mo copy returned HTML (dead end). Search-summary only.
- Hwang and Cai two-level ASPIN preprint: colorado.edu PDF, pdftotext; abstract, Sects. 1, 2 (start), 2.3 read.
- Kelley and Keyes 1998: NCSU bitstream link gave HTML (dead end); only cited through PETSc page.
- Speth et al. 2013 balanced splitting: MIT DSpace PDF returned HTML (dead end); search summary only.
- WebSearch "operator splitting stiff source term steady state well-balanced LeVeque 1998": LeVeque 1998 not found; summaries of Speth 2013 and a theorem that splitting is not well-balanced for any dt (source not identified; not used as a citation).
- WebSearch Schwarz waveform relaxation advection-diffusion: Dong and Tang 2022 (arXiv 2205.01708) etc.; none addresses transport direction; not read.
- Pollul and Reusken 2007 IJNMF: igpm.rwth-aachen.de PDF; abstract, Sects. 4.3-4.4 read.
- Bey and Wittum 1997; Hackbusch and Probst 1997: search records only.
- docs/analysis-existing-codes/README.md L61, morphodynamics-codes.md L480-500, hec-ras.md (grep width), other-packages.md (grep): read for F13.
- Stecca, Measures, Hicks 2017 WRR: search summary; TU Delft repository file returned non-PDF text; core.ac.uk 403. Dead ends.
- HEC-RAS BSTEM coupling interval: WebSearch; DTIC ADA604359 returned HTML; hydroecology.net (Koohafkan 2019 SEDHYD) not fetched after redirect. Not found.
- Croissant et al. 2017: hal.science/insu-01575667/document: access denied (Anubis). WebSearch for Eros width law: only a statement that Eros lateral erosion = vertical rate x lateral slope x coefficient (secondary, from esurf-2017-28 manuscript summary). Not used as a finding.
- Sandu 2019 MRI-GARK: search summary of the arXiv abstract only.
- Hek 2010 J. Math. Biol.: Springer PDF and article page returned HTML/redirect; not read.
