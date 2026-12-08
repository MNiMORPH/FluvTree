STATUS: IN PROGRESS

# Scaled-depth unknown: literature check (2026-12-04)

Marking: VERIFIED = text read in this session (PDF downloaded and run through pdftotext). UNVERIFIED = seen only as a search-result summary or recalled.

## Library
/home/awickert/Dropbox/references (grep by filename for Chow, Henderson, Chaudhry, Bakhmeteff, Jain, Julien, Subramanya, open-channel): none of the textbooks are present. Only Keulegan 1938, Einstein 1950 and a Julien coauthored paper, none relevant. So no primary textbook page was read.

## Q1. Classical form (VERIFIED, secondary source)
Jan and Chen (2013), Hydrol. Earth Syst. Sci. 17, 973-987, doi 10.5194/hess-17-973-2013, Sect. 2.1, read in full text:
- Eq. (1), attributed to Chow (1959): dy/dx = S0 [1 - (yn/y)^N] / [1 - (yc/y)^M]. N and M are "the hydraulic exponents for uniform-flow computation and critical-flow computation".
- Eq. (2): "we can introduce the dimensionless variables u (= y/yn) and x* (= x S0/yn), as done by Chow (1959), Jan and Chen (2012) among others": dx*/du = (-u^N + lambda^M u^(N-M)) / (1 - u^N), lambda = yc/yn.
- Intro: "In most cases, the GVF equation is normalized by the normal depth yn (Chow, 1959; Subramanya, 2009; Jan and Chen, 2012; Venutelli, 2004; Vatankhah, 2012), while in some cases ... by the critical depth yc (Chen and Wang, 1969)." The varied-flow function is "conventionally used by Bakhmeteff (1932), Chow (1955, 1957, 1959)". Bakhmeteff 1932, Hydraulics of Open Channels, McGraw-Hill; Chow 1959, Open-Channel Hydraulics, McGraw-Hill (p. 223 and Sect. 10.2 cited there).
- Discharge enters only through yn and yc: follows from Eq. (1) (Q appears nowhere else; yc "can be uniquely determined for a given discharge"), but the paper does not state it in those words.
- Bresse (1860): NOT confirmed. The paper does not mention Bresse. A search summary of Ponce's Chapter 7 (Bakhmeteff as refinement of Bresse) could not be reproduced: the fetched Ponce page did not mention either name.
- Directly relevant remark in the same paper: yn is infinite for S0 = 0 and undefined for S0 < 0, so the yn-based form "collapses" as S0 -> 0, which is why Chen and Wang (1969), J. Hydraul. Div. ASCE 95, 1671-1686, normalized by yc. This is the S0 -> 0 analog of your Q -> 0 problem, but for a different reason: they were making a closed-form integration uniform, not a solver regular.
URL: https://hess.copernicus.org/articles/17/973/2013/hess-17-973-2013.pdf

Note the difference from your idea: classical yn is the normal depth at the actual bed slope S0 (so it carries both Q and S0), and u = y/yn is a normalizer for direct integration or classification of profiles. Your h_ref uses a chosen S_ref, and eta is the numerical unknown of a network solve.

## Q2. Scaled depth as the unknown for regularity at Q -> 0
Found nothing that does this. What was found:
- Guermond, Quezada de Luna, Popov, Kees, Farthing (2018), SIAM J. Sci. Comput., 2D shallow water with singular Manning friction (VERIFIED, read Sect. 3.1 and Remark 3.1). Velocity regularized as V = 2H Q / (H^2 + max(H, H_eps)^2) with H_eps = eps * H0max (eps = 1e-13 in their runs), friction modified with a max(H^gamma, 2 tau g n^2 |V|) denominator so it can be treated explicitly. The authors write "whether this type of regularization can be physically justified is not clear". This is the threshold-type cure. URL: https://people.tamu.edu/~guermond/PUBLICATIONS/guermond_quezada_kees_popov_farthing_SISC_2018.pdf
- Kurganov and Petrova (2007) and Chertock et al. (2015): the velocity-desingularization formulas Guermond et al. say theirs resembles (VERIFIED only as cited there; originals not read).
- Burguete, Garcia-Navarro, Murillo (2008), Int. J. Numer. Methods Fluids 1D friction discretization with a limiter at wet/dry fronts: UNVERIFIED (search summary only; doi 10.1002/fld.1727 not confirmed).
- Wet/dry papers surfaced by search, abstract-level only, UNVERIFIED: arXiv 1412.3580 (well-balanced reconstruction, implicit friction at small depth); Pylypenko et al. 2020 Pure Appl. Geophys. doi 10.1007/s00024-020-02416-0 (central-upwind 1D network with dry initial state).
- Preissmann slot, thin film: not searched to a source I read. UNVERIFIED (from memory these are the other common devices).
- Kinematic/diffusion-wave in normal-depth variables, h/hn as network-solver variable, dry-bed GVF regularization by change of variable: searches returned only background (Ponce kinematic-wave pages, Apsley lecture notes, Springer chapter 10.1007/978-3-642-35242-3_4); none showed the transformation. Not opened in full, so absence is "not seen in search", not proof.
- Hydraulic geometry: Leopold and Maddock (1953), USGS Prof. Paper 252, depth as power of Q (exponent f). Only the abstract-level statement was seen. The Manning wide-channel Q^(3/5) vs empirical f is UNVERIFIED here.

Common practice (VERIFIED for Guermond et al. only, rest UNVERIFIED): a small-depth threshold or regularized velocity/friction, positivity-preserving reconstruction, implicit friction.

## Q3. Nearest two and verdict
1. Chow (1959) / Bakhmeteff (1932), as relayed by Jan and Chen (2013): the u = y/yn normalization of the GVF equation, the same algebra with discharge absorbed in a normal-depth scale.
2. Guermond et al. (2018) Sect. 3.1: a different cure for the same 0/0 (regularized velocity, depth threshold H_eps) for Manning friction at dry states.
Verdict: (b) with the caveat that the search was shallow. A standard normal-depth nondimensionalization (Chow/Bakhmeteff) applied to a purpose I did not find in what I searched: keeping a numerical solve regular as Q -> 0 by making eta the unknown with h_ref from a reference slope. Not (a); not a clean (c) because the scaling itself is classical.

## Not reached
Chow, Henderson, Chaudhry, Jain, Subramanya, Bresse (not in library, not freely fetched); Burguete et al. full text; Preissmann slot sources; Leopold-Maddock Manning derivation.

## Searches and URLs tried
Searches: (1) Bakhmeteff varied flow function u=y/y_n ... ; (2) 1D shallow water wetting drying dry bed regularization "relative depth" OR "scaled depth"; (3) steady backwater solver Newton normal depth scaled unknown zero discharge; (4) Saint-Venant dry bed Manning singular regularization thin film minimum depth; (5) kinematic/diffusion wave normal depth h/hn ephemeral dry bed; (6) Burguete Garcia-Navarro Murillo friction wet/dry; (7) Leopold Maddock 1953 depth exponent Manning; (8) normalized depth h/h_n dependent variable ODE solver.
Fetched and read: https://hess.copernicus.org/articles/17/973/2013/hess-17-973-2013.pdf ; https://people.tamu.edu/~guermond/PUBLICATIONS/guermond_quezada_kees_popov_farthing_SISC_2018.pdf
Fetched, nothing relevant: https://ponce.sdsu.edu/open_channel_hydraulics_07.php (no Bakhmeteff/Bresse/N/M)
Failed: curl https://uon.sdsu.edu/pgn_friction.pdf (sandbox, not retried).
Surfaced, not opened: scribd ven-te-chow; xon.sdsu.edu/open_channel_hydraulics_07.php; web.eng.fiu.edu GVF lecture pdf; Apsley OCFGVF.pdf; link.springer.com/article/10.1007/s00024-020-02416-0; arxiv.org/pdf/1412.3580; math.sciences.univ-nantes.fr/~berthon/articles/ap_manning.pdf and friction.pdf; arxiv 2611.16303; arxiv 2604.23780; pubs.usgs.gov/publication/pp252; static.iahr.org/34/226.pdf; arxiv 1205.1105 (SWASHES).

STATUS: COMPLETE
