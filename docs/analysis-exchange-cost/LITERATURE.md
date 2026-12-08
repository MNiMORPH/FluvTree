STATUS: COMPLETE

# Literature notes: compound-channel lateral exchange (EDM, ISM, lateral inflow, transverse friction)

Access labels: FULL TEXT READ / ABSTRACT ONLY / SEARCH SUMMARY ONLY

## Dead ends log

- curl https://core.ac.uk/download/299003599.pdf and 299003602.pdf -> Cloudflare "Just a moment" challenge (refused)
- curl https://hal.science/hal-00842409/document and https://hal.inrae.fr/hal-02588146/document -> Anubis "Making sure you're not a bot" page (refused)
- curl https://dial.uclouvain.be/pr/boreal/object/boreal%3A4996/datastream/PDF_01/view (Bousmar 2002 PhD thesis) -> no response / no file
- WebFetch https://hal.science/hal-00842409/document -> Anubis access denied
- WebFetch https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2009WR008202 -> HTTP 403 (DOI confirmed via Crossref: 10.1029/2009wr008202)
- WebFetch https://repositorio.lnec.pt/bitstream/123456789/1005369/1/JHR_2013_Proust_et_al_i_first_JF.pdf -> HTTP 500
- WebFetch https://hal.archives-ouvertes.fr/hal-01122551/file/ly2013-pub00038665.pdf -> Anubis access denied
- Bash curl with a browser user-agent string was denied by the permission classifier; not retried.
- Bousmar & Zech (1999) JHE 125(7):696-706, DOI 10.1061/(ASCE)0733-9429(1999)125:7(696): no open full text found (ASCE paywall; Crossref has no abstract). Used Bousmar (2002) thesis Ch. 4 instead, which presents the EDM "(Bousmar and Zech 1999a)".

---

## 1. Exchange Discharge Model (EDM)

### 1a. Bousmar, D. (2002), *Flow modelling in compound channels: Momentum transfer between main channel and prismatic or non-prismatic floodplains*, PhD thesis, Universite catholique de Louvain, 12 Feb 2002 (supervisor Y. Zech).
URL: https://research.dial.uclouvain.be/bitstreams/5049c927-be11-4a15-8dc3-7daf430baaba/download
ACCESS: FULL TEXT READ (PDF downloaded via WebFetch, pdftotext; Ch. 4 pp. 47-64 and Sec. 12.6 read). Local text: scratchpad/dl/thesisB/t.txt
(The 1999 JHE paper itself: NOT READ; its abstract known only from SEARCH SUMMARY: "momentum transfer proportional to the product of the velocity gradient at the interface by the mass discharge exchanged through this interface due to turbulence ... Geometric changes also produce a similar transfer ... as an additional head loss.")

Verbatim (pdftotext; equations re-typed from garbled layout, symbols as in thesis):
- p.48: "The momentum transfer is assumed to be proportional to these exchange discharges and to the velocity difference between the main channel and the floodplain."
- p.49: "Bertrand (1994) proposed to model the momentum transfer between subsections by the product of the mass of water flowing through the interface by the velocity gradient at this interface."
- Continuity (4.2): dA/dt + dQ/dx = q_L = q_in - q_out
  "Inflow and outflow are locally mutually exclusive for geometrical transfer (in the same way as for tributary inflow). For turbulent transfer, however, both incoming and exiting flow components are simultaneously considered, yielding a resultant mass transfer equal to zero, but a momentum transfer which is not"
- Momentum (4.3): d(rho A U)/dt = -d(rho A U^2)/dx + rho q_in u_L - rho q_out U + rho g A (S0 - Sf) - rho g A dH/dx
  "uL is the velocity of the lateral inflow in the direction of the main flow" ... "It is noticeable that inflow and outflow convey different momentum since their initial velocities are not the same."
  -> outflow leaves with the receiving... no: outflow leaves with the SOURCE subsection's own U; inflow arrives with u_L (the velocity of the subsection it comes from).
- (4.6): A dU/dt + g A d/dx( z + U^2/2g ) = q_in (u_L - U) - g A Sf
  "showing that only the lateral inflow influences the momentum, whereas the outflow effect is implicitly included in the kinetic head variation. Such a result is given by Chaudhry (1979, page 443), but without demonstration. The equation (4.6) is also in agreement with the developments by Yen (1973) and by Lai (1986), at least if only inflow occurs. An important consequence of this asymmetry between in- and outflow effect is therefore that momentum transfer due to turbulence exists even if the average mass transfer is equal to zero."
- (4.7) steady: Se = -d/dx( z + U^2/2g ) = Sf + [ q_in,r (U - u_L,r) + q_in,l (U - u_L,l) ] / (g A) = Sf + Sa
  "The slope Sa is defined as the additional head loss due to the exchange discharges at the interface, to be added to the friction slope, in the given subsection."
- (4.8) Se = Sf (1 + chi);  (4.9) chi = [ q_in,r (U - u_L,r) + q_in,l (U - u_L,l) ] / (g A Sf)
- p.51: "the total energy slope Se is the same in all subsections, as we suppose a one-dimensional modelling. This assumption means that the river adjusts its energy budget in such a way that no more difference in head subsists between adjacent subsections."
- Turbulent exchange (4.10): q_t^{c->f} = q_t^{f->c} = v' (H - h_f) = psi_t |U_c - U_f| (H - h_f)
  "where H and hf are the water and the bank levels above the main-channel bottom" ... "The transverse velocity v' is assumed to be proportional to the absolute value of the longitudinal velocity difference between subsections |Uc - Uf| (Bertrand 1994)" ... "The turbulent exchange q_t^cf being an oscillating discharge, it is assumed to be equal to the dual exchange q_t^fc through the same interface."
  "can be shown equivalent to the one developed using the apparent shear stress concept with a mixing length model (Ervine and Baird 1982; Smart 1992)."
- Geometric transfer (4.11a) increasing floodplain conveyance: q_g^{fc} = 0 and q_g^{cf} = dQ_f/dx = (dK_f/dx) S_ff^{1/2};  (4.11b) decreasing: q_g^{fc} = -dQ_f/dx = -(dK_f/dx) S_ff^{1/2}, q_g^{cf} = 0
  (4.12) q_g^{fc} = psi_g kappa_fc (dK_f/dx) S_ff^{1/2}, q_g^{cf} = psi_g kappa_cf (dK_f/dx) S_ff^{1/2}; "kappa_fc and kappa_cf take the appropriate values, respectively (0, 1) for dKf/dx > 0 and (-1, 0) for dKf/dx < 0."
  -> geometric transfer is one-directional; it enters the RECEIVING subsection's momentum as q_in (U_receiver - u_L) with u_L = source subsection velocity, i.e. YES it carries the source subsection's momentum. (Interpretation of (4.3)/(4.7) with the u_L definition; the thesis states u_L generically as "velocity of the lateral inflow".)
- Head-loss sign: Sa = q_in (U - u_L)/(gA): positive (a loss) for the slower receiver? No: for the main channel receiving slow floodplain water, U > u_L -> Sa > 0 (loss); for the floodplain receiving fast main-channel water, U < u_L -> Sa < 0 (a gain/driving term). The total is dissipative overall (my algebra, not a thesis statement: sum over a turbulent pair of q(U_c-U_f) + q(U_f-U_c) weighted by 1/(gA_i) is not itself zero; the thesis does not state a dissipation inequality in the pages read).
- psi_t calibration, p.56: Table 4.1 FCF optimal psi_t: 0.179, 0.113, 0.122, 0.266, 0.093, 0.267, 0.118, 0.162, 0.093. "the optimised values of psi_t are in the range 0.09 to 0.27. As the optimal psi_t variation does not seem to be correlated with geometrical parameters, the mean value of psi_t through the 9 series is finally adopted, giving psi_t = 0.16." ... "a low sensitivity of the EDM discharge prediction to psi_t is observed around the optimal value"
- psi_g, p.63-64: "the standard EDM for prismatic flows (psi_t = 0.16, psi_g = 0) overestimates the discharge, whereas taking the geometrical transfer discharge into account without correction factor (psi_t = 0.16, psi_g = 1) increases the head losses and leads to a discharge underestimation. After some adjustments, the best agreement was obtained by taking into account half the geometrical transfer discharge (psi_t = 0.16, psi_g = 0.5)." ... "the calibration of the geometrical correction factor psi_g = 0.5 was only done for geometries with a maximum skew angle of 9 deg". Also: "For larger geometrical transfer, all the turbulent exchange is certainly cancelled out."
- Sec 12.6 (converging floodplain experiments) p.221-222: "It is clearly observed that the total head loss is greater than the friction loss. This difference demonstrates the significance of the additional loss Sa due to the mass and momentum transfer induced by the geometrical changes." ... "the additional loss ratio chi = Sa/Sf is mainly driven by geometrical parameters and thus by convection phenomena, as it is independent of the discharge."
- p.~?? (Ch.2 LDM, line 2084 of text): "according to Rodi 1980; lambda ~ 0.16 for laboratory flumes, lambda = 0.6 .. 2.0 in natural rivers" -- this is the non-dimensional eddy viscosity of the LDM, NOT psi_t (coincidental 0.16).

(Correction to the notes above, written while reading: the inflow term is q_in (U - u_L) in Sa, so for the main channel receiving slow floodplain water Sa > 0, and for a floodplain receiving fast main-channel water Sa < 0. The thesis pages read contain no stated dissipation inequality for the total; any statement that the exchange is net dissipative is my inference, not a quote.)

### 1b. Same thesis, for target 4 (transverse friction / 2D and LDM). ACCESS: FULL TEXT READ
- 2D depth-averaged y-momentum (2.33c): dV/dt + U dV/dx + V dV/dy = -g dz_w/dy - g S_fy + (1/H) d/dx(H tau_yx/rho) + (1/H) d/dy(H tau_yy/rho) - [dispersion terms]
- Manning 2D friction (2.35): S_fx = n^2 U sqrt(U^2+V^2) / H^{4/3} and S_fy = n^2 V sqrt(U^2+V^2) / H^{4/3}; Darcy-Weisbach (2.37): S_fy = f V sqrt(U^2+V^2) / (8 g H)
  -> i.e. transverse flow V across a floodplain is resisted by bed friction S_fy, driven by transverse surface slope -g dz_w/dy (balance of these two terms is my reading of the equation, not a thesis sentence).
- LDM (Ch.3, p.39): "the water level is assumed to be horizontal in the transverse direction (dz_w/dy = 0), as a consequence of a one-dimensional flow hypothesis." LDM (3.7): rho g H S0x + d/dy(H tau_xy) - tau_b sqrt(1+S0y^2) = d/dy( integral rho u v dz ) [secondary current term]. So the LDM does NOT carry a transverse surface slope.
- Proust 2009 open copy per OpenAlex/SemanticScholar: https://hal.archives-ouvertes.fr/hal-00842409/file/LY2009-PUB00027495.pdf -> WebFetch: Anubis access denied
- https://irsteadoc.irstea.fr/cemoa/PUB00027495 -> "certificate has expired" (not retried insecurely)
- UCLouvain DIAL record https://research.dial.uclouvain.be/handle/2078.5/75961 -> record only, "No attached file found"
- E3S Riverflow 2018 paper 05068 PDF via curl -> captcha-delivery (DataDome) block; landing page via WebFetch -> 403

---

## 2. Independent Subsections Method (ISM)

### 2a. Proust, S., Bousmar, D., Riviere, N., Paquier, A., and Zech, Y. (2009), Nonuniform flow in compound channel: A 1-D method for assessing water level and discharge distribution, Water Resources Research, 45, W12411. DOI 10.1029/2009WR008202 (DOI verified via Crossref and Semantic Scholar API).
ACCESS: ABSTRACT ONLY (verbatim abstract from AGRIS record https://agris.fao.org/search/en/records/65dff7de0f3e94b9e5de2512, raw HTML via curl). Full text NOT obtained (HAL Anubis block; Wiley 403).
Abstract verbatim: "This paper investigates 1-D modeling of nonuniform flows in compound channels. The issue is how to accurately predict both flow depth and mean velocity in the floodplain. A new model, called "Independent Subsections Method" (ISM), is presented here. Unlike classical 1-D models that solve a dynamic equation on the total cross section, the ISM estimates the water surface profile within each subsection. This enables the water level and the subsection mean velocities to be simultaneously calculated, without priority to any variable. In opposition to the Divided Channel Method (DCM), corrected DCM or the Exchange Discharge Model, the ISM assumes independent evolution of the discharge in each subsection of the compound channel. Indeed, this method does not assume equal head loss gradients in all subsections, and it does not impose the downstream discharge distribution. The ISM consists in a set of three coupled 1-D momentum equations (written within main channel, left-hand, and right-hand floodplains) and a mass conservation equation on the total cross section. Mass and momentum exchanges at the interfaces between subsections are explicitly accounted for. This method is validated against experimental data for developing flows in straight compound channel, flows in skewed compound channel, flows in a symmetric converging or diverging compound channel, and flows in an asymmetrical compound channel with an abrupt floodplain contraction. For the 46 runs, the ISM predicts flow depth and mean velocity in the floodplain with a maximum relative error of 8% and 19%, respectively. The ISM also appears to be a useful theoretical tool to improve our understanding of physical processes governing compound channel flows."

### 2b. Kaddi, Y., Proust, S., Faure, J.-B., and Cierco, F.-X. (2024), Experimental and numerical study of unsteady flows in a compound open channel, Environmental Fluid Mechanics 24:335-365. DOI 10.1007/s10652-024-09988-8 (open access, CC BY).
URL: https://link.springer.com/content/pdf/10.1007/s10652-024-09988-8.pdf
ACCESS: FULL TEXT READ (Sect. 4.1-4.2, 5 excerpt, 7.1-7.2). Local text: scratchpad/dl/kaddi/k.txt
This is the ISM as restated by Proust's group (two subsections: MC and one FP), citing Proust et al. 2009 as [1] and Proust et al. 2010 "Energy losses in compound open channels" (Adv. Water Resour.) as [40].
Verbatim:
- (7)  dA/dt + d(Qm + Qf)/dx = 0
- (8)  dQm/dt + d/dx(Qm^2/Am) + g Am dZ/dx = -g Am Sm_f - tau_xy^d hf / rho + Uxd q
- (9)  dQf/dt + d/dx(Qf^2/Af) + g Af dZ/dx = -g Af Sf_f + tau_xy^d hf / rho - Uxd q
  "Z is water level ... Sm and Sf are the bed-friction slopes in MC and FP ... tau_xy^d is the interfacial depth-averaged Reynolds stress, q is the interfacial lateral discharge (q being positive when a net mass transfer occurs from MC to FP), and Uxd is the interfacial depth-averaged streamwise velocity."
  NOTE: one water level Z shared by both subsections (same dZ/dx in (8) and (9)); separate momentum equations, no equal-energy-slope assumption.
- (10) q = dAf/dt + dQf/dx = -dAm/dt - dQm/dx
- (11) tau_xy^d = rho psi_t (Um - Uf)^2   "derived from a mixing length model proposed by Bousmar and Zech [39]"
  "The interfacial turbulent exchange coefficient psi_t equals 0.02, the default value proposed by Proust et al. [1] that was estimated from steady uniform flow data in various CC flumes with smooth FPs." ... "the psi_t-value calibrated along the Rhone river reach on field measurements (Table 1). The latter (0.03-0.08) is higher than the former (0.02), as it accounts for all the head losses not related to bed friction."
  (My note, not theirs: EDM momentum flux per unit length is rho * psi_t^EDM |dU| (H-h) * dU = rho psi_t^EDM dU^2 (H-h); ISM is rho psi_t^ISM dU^2 hf. Same functional form, but EDM psi_t = 0.16 vs ISM psi_t = 0.02 -- not reconciled in the sources read.)
- (12) Uxd = phi Um + (1 - phi) Uf. "As a first approximation, we can consider than phi ~ 1 when water leaves the MC (i.e., q > 0), or phi ~ 0 when water leaves the FP (i.e., q < 0) [1]."  -> mass exchange carries the SOURCE subsection velocity (upwind). Run value used: "Uxd is computed in the ISM using a weighting coefficient of phi = 0.3".
- (13) S_f^i = Qi^2 ni^2 / (Ri^{4/3} Ai^2)
- "in the ISM, the lateral momentum exchange by the secondary currents and the associated head losses are considered to be nil at the MC/FP interface"
- BOUNDARY CONDITIONS (Sect. 4.2): "At the downstream boundary condition, the situation is simple as the water level across the channel is always unique when considering either a stage hydrograph or a rating curve. It is only when the downstream flow is taken into account (rating curve) that the choice was made to consider only rating curves based on the total flow rate (sum of the flow rates in the three sub-sections). At the upstream boundary condition, the situation is more complex as it is necessary to inject an inflow hydrograph in each of the sub-sections. In the case of a laboratory experiment such as the present one, these inflow hydrographs were measured, while in the case of a river, the hydrological models give us the total flow rate only. It is thus required to desegregate this total flow rate into three sub-section inflow discharges."
  Sect. 5: "For the 1D+ ISM, the measured inflow partition is imposed at x = 0 m, whereas the 1D classical model considers at this position a uniform inflow partition calculated using the DEBORD Method"
  Intro: the ISM enables one "to take into account the actual flow partition between MC and FP at the upstream boundary of a river reach."
  -> Upstream: discharge in EACH subsection imposed; downstream: single water level (or total-Q rating curve); downstream discharge distribution NOT imposed (consistent with 2009 abstract).
- Also: "as ISM does not allow to model the local absence of overflow in one of the FPs, it was necessary to implement an automatic switchover mechanism between ISM and DEBORD method".
- HEAD LOSSES (Sect. 7.1): "These lateral exchanges result in head losses in each sub-section [40]."
  (21) S_i^t = tau_xy^d h_i / (rho g A_i)   [turbulence]
  (22) S_i^m = q (Uxd - U_i) / (g A_i)      [lateral momentum exchange by the mean flow]
  "Proust et al. [1, 40] showed that: (1) when approaching equilibrium, the head losses due to shear layer turbulence Sit was predominant with respect to Sim, and of the same order of magnitude than the friction slope ... and (2) far from flow uniformity, Sim >> Sit in narrowing FPs or in the presence of mass transfers from FPs to MC in straight CCs, and Sim ~ Sit in enlarging FPs or in the presence of mass transfers from MC to FPs in straight CCs."
  Dissipation: the sources read label both terms "head losses"; no explicit proof of net dissipation. Sign of (22) as written: for the receiving subsection with Uxd = source velocity; for the source subsection Uxd = U_i so S^m = 0 there (with phi=1/0). (My algebra.)
- Sensitivity: "we could wonder if the value calibrated along the Rhone river ... psi_t = 0.08 (Table 1), would not artificially include some effects of the flow non-uniformity (head loss caused by lateral discharge q between MC and FP, Sim)."

---

## 3. Lateral inflow / spatially varied flow with increasing discharge

### 3a. Bousmar (2002) thesis, Sec. 4.2.1 (see 1a). ACCESS: FULL TEXT READ. This is the cleanest statement found:
- (4.6) A dU/dt + g A d/dx( z + U^2/2g ) = q_in (u_L - U) - g A S_f
- (4.7) steady: S_e = -d/dx( z + U^2/2g ) = S_f + q_in (U - u_L)/(g A)
- "only the lateral inflow influences the momentum, whereas the outflow effect is implicitly included in the kinetic head variation. Such a result is given by Chaudhry (1979, page 443), but without demonstration. The equation (4.6) is also in agreement with the developments by Yen (1973) and by Lai (1986), at least if only inflow occurs."
  -> the energy-slope statement: lateral inflow arriving with streamwise velocity u_L < U adds head loss q_in (U - u_L)/(gA), i.e. the inflow must be accelerated to U. (The thesis states the equation; the "must be accelerated" phrasing is not a quote.)

### 3b. Zerihun, Y. T. (2019), On steady two-dimensional free-surface flows with spatially-varied discharges, Slovak Journal of Civil Engineering 27(3):1-11, DOI 10.2478/sjce-2019-0016.
URL: https://reference-global.com/download/article/10.2478/sjce-2019-0016.pdf
ACCESS: FULL TEXT READ (text only; equations are images and did not extract, so no equations quoted).
- Literature history verbatim: "Yen and Wenzel (1970) also developed the energy and momentum forms of [the equations for flow in a] channel with a lateral inflow or outflow. Their equations included un[specified velocity and pressure cor]rection coefficients" (two-column layout interleaved; bracketed text reconstructed from the search summary, not the PDF).
- Eq. (1) term definition verbatim: "beta_L q_L U_L is the contribution of an inflow or outflow of the q_L volume rate per unit length with a streamwise velocity component U_L (=V cos theta); V is the local lateral inflow or outflow velocity; theta is the lateral inflow or outflow angle ... q_L is positive for a lateral inflow and is negative for a lateral outflow."
- "where the lateral inflow enters in the direction normal to the longitudinal axis of the side channel, the contribution of the inflow momentum flux is nil."
- "In the case of hydrostatic free-surface flows with spatially-varied discharges ... Eq. (11) reduces to a shallow-flow equation (Chow, 1959)" [eq. (12), image, not extracted].
- Dead ends: IDEALS (Illinois) Yen "Spatially varied open-channel flow equations" https://www.ideals.illinois.edu/items/92447 -> WebFetch HTTP 403. Chow (1959) ch. 12: no open copy found.
- EPFL Hager & Pfister (2011) side-channel spillway history PDF -> curl returned HTML; WebFetch HTTP 405
- open.uct.ac.za thesis bitstream -> ECONNREFUSED
- eprints.soton.ac.uk/462238/1/392138.pdf -> HTML, not PDF

---

## 4. Transverse exchange / transverse friction

### 4a. Bousmar (2002) thesis Ch. 2-3 -- see 1b above (2D y-momentum with -g dz_w/dy and -g S_fy; Manning S_fy = n^2 V sqrt(U^2+V^2)/H^{4/3}; LDM assumes dz_w/dy = 0). ACCESS: FULL TEXT READ.

### 4b. Proust, S. and Nikora, V. I. (2020), Compound open-channel flows: effects of transverse currents on the flow structure, J. Fluid Mech. 885, A24. DOI 10.1017/jfm.2019.973.
URL: https://www.cambridge.org/core/services/aop-cambridge-core/content/view/149CD8E4F0E601F2BD076C569537F14B/S002211201900973Xa.pdf/...
ACCESS: FULL TEXT READ (searched/read sections: intro p.2-3, Sect. 7 eq. 7.1). Local text: scratchpad/dl/pn/p.txt
- "These transverse currents represent a transverse mass exchange quantified by the time- and depth-averaged transverse velocity, Uyd ... Note that, under uniform flow conditions, depth-averaged transverse flow in compound channels does not (theoretically) exist (i.e. Uyd = 0)."
- "The transverse currents in the experiments are generated by imposing an unbalanced upstream discharge distribution between MC and FPs."
- (7.1) tau_tot = (1/D) int_0^D -rho u_x u_y dz = -rho(u'_x u'_y)_d - rho Uxd Uyd - rho [Ux (Uy - Uyd)]_d
  "the total transverse exchange of momentum between MC and FP is driven by three key mechanisms: (i) transverse Reynolds stresses ...; (ii) transverse currents (-rho Uxd Uyd); and (iii) SCs" ... "For all flow cases, shear layer (planform) turbulence and transverse currents have similar magnitudes in the depth-averaged momentum exchange, while the effect of SCs is negligible".
- Not found in this paper: any statement that the transverse current is driven by a transverse water-surface slope against bed friction. No source read in this session states that balance in words; it is only implicit in the 2D y-momentum equation (4a).
- Knight & Shiono SKM original papers: not sought further (time budget); the LDM/SKM equation as restated by Bousmar (3.7) is in 1b.

---

## Summary of psi_t values found (read sources only)
- EDM (Bousmar 2002 thesis, Table 4.1): FCF optimal 0.09-0.27, adopted mean psi_t = 0.16; psi_g = 0.5 (skew <= 9 deg). Defined via q_t = psi_t |Uc - Uf| (H - h_f).
- ISM (Kaddi et al. 2024, quoting Proust et al. 2009 default): psi_t = 0.02 (lab, smooth FPs); Rhone field calibration 0.03-0.08. Defined via tau_xy^d = rho psi_t (Um - Uf)^2, acting over hf.
- LDM eddy-viscosity lambda ~ 0.16 (Wark et al. 1990, via Bousmar) is a DIFFERENT parameter.
