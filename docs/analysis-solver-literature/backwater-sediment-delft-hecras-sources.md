# Source log for backwater-sediment-delft-hecras.md

Every source checked, dead ends included. Format: tag | source | where | result. Started 2026-12-02.

## Already-obtained local copies (from the 2026-11-28 survey, scratchpad of session 3a19f76b)

Scratchpad root S = /tmp/claude-1000/-home-awickert-models-FluvTree/3a19f76b-4432-4709-9390-40d67e5302d9/scratchpad

- D3D4-UM | Delft3D-FLOW User Manual 4.07.03 rev 81439 | S/deltares/manuals/delft3d4__Delft3D-FLOW_User_Manual.{pdf,txt} | local
- DMOR-UM | D-Morphology User Manual 2027.01 rev 81402 | S/deltares/manuals/delft3dfm2d3d__D-Morphology_User_Manual.{pdf,txt} | local
- FM-TRM | D-Flow FM Technical Reference Manual 2027.01 | S/deltares/manuals/delft3dfm2d3d__D-Flow_FM_Technical_Reference_Manual.{pdf,txt} | local
- FM-UM-1D2D | D-Flow FM User Manual 1D2D 2027.01 | S/deltares/manuals/delft3dfm1d2d__... | local
- F1D-TRM, F1D-UM | D-Flow 1D (SOBEK 3) manuals | S/deltares/manuals/sobek3__... | local
- SOBEK2-UM | SOBEK 2 User Manual | S/deltares/manuals/sobek2__SOBEK_User_Manual.{pdf,txt} | local
- HEC6-UM | HEC-6 User's Manual, Aug 1993 (CPD-6) | S/hec/dl_HEC_6_UsersManual__CPD_6_.pdf, S/hec/hec6.txt | local
- HEC-HRM | HEC-RAS Hydraulic Reference Manual | S/hec/hrm.{pdf,txt} | local
- HEC TR / UM | HEC-RAS 1D Sediment Technical Reference and User's Manual, Confluence pages, 2026-11-28 crawl | S/hec/clean/*.txt (185 pages), S/hec/sed/ (html+txt) | local
- SRC | Deltares Delft3D git clone | /home/awickert/models/Delft3D | local

## Log of this study

- 2026-12-02 | D3D4-UM Sects. 11.3.5, 11.4.6, 11.4.7, 11.5.4, 11.7, 11.8.1-11.8.3 (txt lines 21422-25095) | read | findings A1-A6
- 2026-12-02 | DMOR-UM Ch. 2 (p. 3), Sect. 8.1 assumptions, 8.3.5, 8.4.1-8.4.2, 8.5.4, Table 8.1 | read | findings A2, A3
- 2026-12-02 | D3D4-UM Ch. 12 (txt lines 26744-28300), grep sediment/morpho/bed level; Sect. 12.6, 12.6.1.2 | read | A8; no morphology numerics in Ch. 12
- 2026-12-02 | DMOR-UM Sect. 8.1.2 Assumptions (pp. 27-28) | read | A7
- 2026-12-02 | F1D-TRM Sect. 1.2.3 (txt lines 6500-6640) | read | A9 (Frijlink capacity on energy slope, diagnostic)
- 2026-12-02 | SOBEK2-UM grep "sediment transport width", "upwind", "sedredge", "Lax" | read | A9 (sw width); Lax-Wendroff hit is the water-quality module, not sediment
- 2026-12-02 | SRC /home/awickert/models/Delft3D/src/utils_gpl/flow1d_implicit/morpho/src: file list, grep adapt/relax/lag, SETFEH.f90 header | read | A9; no adaptation-length transport found
- 2026-12-02 | docs/analysis-existing-codes/delft3d-sobek.md F2-F8 (reread, not redone) | read | cited as EC
- 2026-12-02 | HEC TR pages (cached S/hec/clean): continuity-limiters, temporal-deposition-limiter (+ effective-transporting-depth, fall-velocity), temporal-erosion-limiter, sorting-and-armoring (+ thomas-mixing-method-exner-5, active-layer-mixing-method), hydrodynamics-in-a-sediment-model, quasi-unsteady-flow, computing-transport-capacity, engelund-hansen, bed-change, volume-change-and-area-change-conversions (+ single-cv, end-area, simpsons-rule, combining), sediment-continuity | read | B1-B6
- 2026-12-02 | HEC UM pages: sediment-computational-options, sediment-computation-run-time-multiplier, modeling-headcuts-with-hec-ras-1d-sediment | read | B4, B6
- 2026-12-02 | HEC TR appendix A engelund-hansen-sample-calculation | dead end: content is images, no text
- 2026-12-02 | HEC6-UM (S/hec/hec6.txt): Sects. 1.1, 1.2, 2.2.4 (Table 2-1), 2.3.1.3, 2.3.1.4, 2.3.4.2-2.3.4.4, 6.5; grep "delta", "reservoir", "spacing", "time step" | read | B7
- 2026-12-02 | grep of all cached HEC TR/UM pages (S/hec/clean, S/hec/sed) for "adaptation", "non-equilibrium", "nonequilibrium" | no hits | B2
- 2026-12-02 | ~/Dropbox/references name search (edmonds, geleynse, caldwell, vegt, lesser, galappatti, van rijn, gibson, wu, hec, delft, slingerland, delta, backwater, ...) | found: Geleynse 2011, "Caldwell, Edmonds 2014 (2).pdf", van Rijn 1984 II/III and 2007 I, Parker and Muto 2003, Liang et al. 2015 | -
- 2026-12-02 | ~/Dropbox/references/"Caldwell, Edmonds - 2014 - ...(2).pdf" | DEAD END: the file is a different paper (JGR-ES 10.1002/2013JF002919, "Vegetation-precipitation controls on Central Andean topography"), misfiled | -
- 2026-12-02 | Geleynse et al. 2011 EPSL (local PDF, pdftotext) Sects. 2.1-2.5 | read | C1
- Not in Dropbox: Edmonds and Slingerland 2007, 2010; Geleynse 2010; van der Vegt; Lesser et al. 2004; Galappatti 1983; Wu (any sediment paper); HEC reservoir guidance.
- 2026-12-02 | HEC-RAS 2D Sediment TR (d2sd/ras2dsedtr/latest), curl: index; model-description/{adaptation-parameters, sediment-transport, sediment-transport/total-load, deposition, erosion (cohesive part only in the extract), bed-change-equation, avalanching}; numerical-methods/{adaptation-coefficient-limiter, transport-equation, bed-slope-term, source-and-sink-term, face-hydraulic-properties} | read | B8. Dead URLs: confluence/rasdocs/rassed2d and /d2sd (404)
- 2026-12-02 | WebSearch 'HEC-RAS 2D sediment non-equilibrium total load adaptation length Wu technical reference' | led only to Scribd copy and papers; official manual found by URL probing instead
- 2026-12-02 | WebSearch 'HEC-RAS sediment reservoir delta deposition guidance cross section spacing Gibson ...' | no HEC spacing rule found; led to Gibson and Boyd 2016 | -
- 2026-12-02 | Gibson and Boyd 2016 RiverFlow PDF, https://webarchive.library.unt.edu/web/20161028053815id_/http://rsm.usace.army.mil/pubs/pdfs/RiverFlow2016-Gibson-Boyd.pdf (the non-id_ URL returns the archive frame HTML) | read (whole, 409 lines) | C2
- 2026-12-02 | WebSearch Caldwell Edmonds 2014 | metadata only (JGR-ES 119, 961-982, doi 10.1002/2013JF002965); Caldwell 2013 BC thesis URL boots.bc.edu/islandora/object/bc-ir:104266/datastream/PDF/view returns 404 (dead end); search snippet says thesis grid cells "25 x 25 meters" (SECONDARY, not read)
- 2026-12-02 | Wiley pdfdirect / Unpaywall for 10.1002/2013JF002965 | BLOCKED (tool permission denied); not retried
- 2026-12-02 | WebSearch Edmonds Slingerland 2010 Nature Geoscience | PSU copies ftp.ems.psu.edu/.../Edmondsetal2010a.pdf and Burpeeetal2015.pdf: TLS certificate mismatch; the cert host ems-ftpweb.ems.psu.edu returns 404. NOT read. Search summary: Delft3D v. 3.28, standing water, no waves/tides (SECONDARY)
- 2026-12-02 | Braat et al. 2017 ESurf 5, 617 (estuary, EH + Partheniades-Krone): downloaded esurf-5-617-2017.pdf; not read beyond abstract (estuary, off topic)
- 2026-12-02 | Baar et al. 2019 Nat. Commun. 10:4903, https://www.nature.com/articles/s41467-019-12753-x.pdf | read (intro, discussion, methods excerpts) | C3
- 2026-12-02 | WebSearch 'Delft3D delta foreset clinoform progradation grid resolution Bagnold AlfaBs delta front numerical' | leads: Burpee thesis 2012, Cederberg thesis 2014 (PSU host, TLS mismatch, not read), Burpee et al. 2015 (same), EGUsphere 2026-4366 (not Delft3D, not read)
- 2026-12-02 | TU Delft repository File_11320cbc...: Dalman thesis "Multi-scale simulation of fluvio-deltaic and shallow marine stratigraphy" (grep foreset/grid/Bagnold): sub-grid basin-scale model, not Delft3D numerics; dead end for this question
- 2026-12-02 | TU Delft repository File_dea63972...: van der Vegt 2018 thesis "From fluvial supply to delta deposits" cover record only (2 pages); full thesis NOT obtained
- Not attempted (paywalled, no open copy found): Edmonds and Slingerland 2007 (JGR), Geleynse et al. 2010, Lesser et al. 2004 (Coastal Eng. 51), Galappatti 1983 (TU Delft report), van Rijn 2007 parts II-III (only part I in Dropbox, not needed), Wu 2007 book, Wu et al. 2007
