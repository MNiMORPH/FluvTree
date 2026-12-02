# Source log for grid-arrangement.md

One line per source checked: what, where, result (read / abstract only / paywalled / not found / dead end).

| Source | Result |
|---|---|

| ~/Dropbox/references (file-name search: Patankar, Harlow, Arakawa, Rhie, Jameson, Keller, Stelling, Casulli, Kramer, SOBEK, Delft, Lesser, Lyn, Sieben, Cao, Sweby, Castro, Cordier, Vreugdenhil, LeVeque, Wesseling, Ferziger, Zijlema, mimetic, staggered, checkerboard, backwater, Preissmann, numerical, finite volume, shallow water, Newton) | none of the named numerical sources is in the library; only hits of use: Niswonger, Panday, Motomu 2011 (MODFLOW-NWT) and Hunt, Feinstein 2012, for (e) |
| docs/analysis-existing-codes/delft3d-sobek.md (this repository, a previous session's reading of the Deltares manuals and source, with pages and verbatim quotations) | read; used for (b) as a secondary account of the manuals (quotations there carry manual sections and printed pages) |
| docs/analysis-existing-codes/hec-ras.md | read lines 140-160: HEC-RAS "leap-frog errors" of the cell-centered energy slope |
| docs/analysis-face-sections/README.md, docs/analysis-centered-slope/README.md, docs/CHECKLIST-gravel-river.md (entries 2026-12-01, 12-02) | read for our own facts (theta table, sawtooth numbers, trial row) |
| sympy check (scratch, not kept) | confirms F0.1 to F0.3 |
| web search "Zijlema lecture notes ... staggered grid wiggles" | leads: Stelling and Booij lecture notes CT wa4340 (repository.tudelft.nl), SWASH technical doc |
| SWASH technical documentation, swash.sourceforge.io/online_doc/swashtech/swashtech.html | read via fetch extraction (three passes, 0-300k of 338k characters); F1 |
| web search "Rhie Chow 1983 ..." | secondary only (arXiv papers summarizing); original AIAA J. 21:1525-1532 not fetched yet |
| web search "Stelling Duinmeijer 2003 ..." | bibliographic: IJNMF 43, DOI 10.1002/fld.537, abstract via search snippet only |
| CiNii record cir.nii.ac.jp/crid/1362262945010575872 | fetch returned empty page; dead end |
| Stelling and Booij 1999, lecture notes CT wa4340, repository.tudelft.nl/file/File_ec5d23ab-388f-462e-ab62-2908855cb49a | full PDF read with pdftotext (text kept only in scratch); F2 |
| Kramer and Stelling 2008, IJNMF, DOI 10.1002/fld.1722 | bibliographic only (search); abstract and full text not read; no evidence found that it treats 1-D networks; UNVERIFIED |
| Cordier, Le, Morales de Luna 2011, Adv. Water Resour. 34(8):980-989; HAL hal-00536267 | HAL blocked by bot protection (hal.archives-ouvertes.fr and hal.science, both); content only through Siviglia et al. 2022 (secondary) |
| core.ac.uk/download/161910239.pdf (Mitchell, Morton, Spence 2006) | HTTP 403; dead end |
| Mitchell, Morton, Spence 2006, SIAM J. Sci. Comput. 27(4):1202-1225, DOI 10.1137/030601910; Bath research portal page | abstract only (fetch tool paraphrase plus one short quotation); F4 |
| Siviglia, Vanzo, Toro 2022, Adv. Water Resour. 159:104062 (iris.unitn.it open PDF) | read p. 1-2 with pdftotext; F3 |
| Hopman et al. 2025, J. Comput. Phys. 521:113537, arXiv 2408.06821 (abs and html v3) | abstract and Sects. 2-3 through fetch extraction; reference list truncated; F4.2 |
| web searches on Rhie-Chow and fourth-order pressure dissipation | snippets only; Rhie and Chow 1983 itself not opened (AIAA, paywalled) |
| Swanson and Turkel 1990, ICASE Report 90-44 (NTRS 19900017279) | read, pdftotext of scanned PDF; F4.1 |
| JST 1981, AIAA Paper 81-1259 | not opened (not freely available); only via Swanson and Turkel |
| Morton and Mayers 2005 PDF at sgo.fi | not used: appears to be an unauthorized copy |
| Zijlema 2019 preprint, swash.sourceforge.io/online_doc/rh.pdf | read with pdftotext (key sections and conclusions); F5 |
| repository.tudelft.nl/file/File_d9e006d0-... | 404; dead end |
| Deltares manuals (F1D-TRM, D3D4-UM, DMOR-UM) | not reopened; quoted through ../analysis-existing-codes/delft3d-sobek.md; F6 |
| Lesser et al. 2004, Coastal Eng. 51:883-915 | not opened (Elsevier); bibliographic from Zijlema 2019 reference list |
| Keller and Pereyra 1979, SIAM J. Numer. Anal. 16:241-259 (Caltech authors.library.caltech.edu/32736, PDF KELsiamjna79.pdf) | read with pdftotext (Sects. 1, 3, 4); F8 |
| Keller 1971 (SYNSPADE 1970 chapter), authors.library.caltech.edu/79762 | abstract only; no PDF; F8 |
| Fong 1973 Caltech thesis (box scheme convergence) | seen in search only; not read |
| Bochev 2008 slides, SAND2008-7506P, osti.gov/servlets/purl/1700619 | read with pdftotext; F9 |
| Bochev and Hyman 2006, IMA Vol. 142, DOI 10.1007/0-387-38034-5_5 | abstract fragment from search only |
| Lyn and Altinakar 2002, J. Hydraul. Eng. 128(6):579-587, DOI 10.1061/(ASCE)0733-9429(2002)128:6(579) | abstract fragments from search only (ASCE paywall) |
| Hudson and Sweby 2003, J. Sci. Comput. 19(1-3):225-252, DOI 10.1023/A:1025304008907 | abstract via search summary only ("steady and unsteady approach", five formulations, flux-limited Roe); Springer redirect to login; Reading repository has no full text |
| Niswonger, Panday, Ibaraki 2011, MODFLOW-NWT, USGS TM 6-A37 (~/Dropbox/references) | read with pdftotext (UPW, dry cells, under-relaxation); F10 |
| Hunt and Feinstein 2012 (MODFLOW-NWT application, library) | not read: the 2011 report covers the method |
| Kelley and Keyes 1998, SIAM J. Numer. Anal. 35:508-523 | bibliographic and abstract opening via search; NCSU copy not opened |
| Venkatakrishnan 1995, J. Comput. Phys., DOI 10.1006/jcph.1995.1084 | abstract via database summary only |
| Patankar 1980; Harlow and Welch 1965; Arakawa C grid papers; Casulli 1990; Casulli and Walters 2000; Lyn 1987; Sieben 1999; Cao et al. 2002; Castro Diaz et al. 2008; Vreugdenhil 1994; Ferziger and Peric; LeVeque; Wesseling | not checked (not in the library, not searched for lack of time); anything said about them in the report is marked UNVERIFIED |
