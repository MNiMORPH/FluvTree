# Sources checked (D-Flow FM morphology)

Every file or manual section read, dead ends included.

Paths: K = ~/models/Delft3D/src/engines_gpl/dflowfm/packages/dflowfm_kernel/src ; M = ~/models/Delft3D/src/utils_gpl/morphology/packages/morphology_kernel/src ; manuals in the session scratchpad `deltares/manuals/` (text extracted by an earlier agent from Deltares PDFs).

- ../../analysis-bedchange-benchmark/REPORT.md (read in full; prior findings not repeated)
- ../../analysis-delft-benchmark/REPORT.md (headings only)
- ../dflowfm_flow/REPORT.md (sibling study; headings only)
- FluvTree src/fluvtree/solvers/evolving_channel.py module docstring; docs/FRAME.md first section
- Dead end: ~/models/Delft3D-build/*.txt (no manuals there); ~/models/Delft3D/doc (build docs only, no manuals)
- Found: ~/Downloads/D-Morphology_User_Manual.pdf (not needed; the FM version is in the scratchpad as text)
- K/main/flow_run_single_timestep.f90:50-110 (time step driver)
- K/compute/step_reduce_transport_morpho.f90:40-176 (order: erosed, transport, bott3d, setbobs)
- K/compute_sediment/m_fm_bott3d.f90:63-317 (fm_bott3d), 953-1181 (Exner), 1185-1329 (dry-bed erosion), 1782-2048 (bed level update, water level correction)
- K/compute_sediment/m_fm_update_crosssections.f90 (all, 430 lines)
- K/compute_sediment/fm_mor_maxtimestep.f90 (all); K/compute/setdt.f90:60-90
- K/../dflowfm_data/m_sediment.f90:103-167 (jamorcfl, dzbdtmax defaults); unstruc_model.f90:1533, 3511-3512
- grep "MorCFL|DzbDtMax" in all manual texts in scratchpad deltares/manuals: no hits (dead end)
- DMor sections 2.1 (limitations), 8.7 (morphological updating, MorFac, spin-up) [text lines 555-580, 6470-6830]
- K/compute_sediment/fm_red_soursin.f90:85-160 (DzMax, suspended only)
- K/compute_sediment/fm_upwbed.f90 (all); K/compute_sediment/fm_adjust_bedload.f90 (all); K/compute_sediment/init_1dinfo.f90
- K/compute_sediment/fm_erosed.f90: grep for pure1d/link1/kfsed/sedthr/TODO; lines 395-405, 660-668
- MK/../../morphology_data/src/morphology_data_module.f90:300-320, 1620-1720 (defaults); morphology_io/src/rdmor.f90:797-799 (keywords)
- MK/eqtran.f90 dispatch (lines 280-580); MK/tranb2.f90 (MPM), MK/tranb4.f90 (general formula), MK/trabwc.f90 (Wilcock-Crowe), MK/getfixfac.f90
- grep smooth|taper|tanh in MK/*.f90: only wave/ripple routines (dead end for threshold smoothing)
- MK/bedcomposition_module.f90:300-460, 600-645, 2725-2730 (mass shortage)
- DMor 8.4 to 8.4.7 [3368-3870] (bed load, fixed layer, boundaries, velocity points, bed slope)
- D-Flow FM User Manual 1D2D (scratchpad): grep "morpholog", read [1920-1930] (TRL), [2590-2605] (bend spikes), [18510-18530] (BedlevType 1 + Conveyance2D -1 required), [23955-23970] (connection nodes undecided); grep "Pure1D" [2574-2640]
- K/compute_sediment/m_fm_bott3d.f90:599-736 (apply_nodal_point_relation), 2200-2473 (nodal relation data and function), 739-950 (transport boundary conditions), 1403-1567 (bed boundary conditions), 1712-1741 (sum of link transports)
- MK/../../morphology_io/src/rdmor.f90:120-130, 598-610, 771, 797-801 (IBedCond default 1, UpdInf, numerics keywords)
- K/compute_sediment/setucxqucyq_mor.f90:76-318 (1D node velocity and depth for morphology)
- K/compute_sediment/fm_erosed.f90:285-320 (u_to_umain), 760-812 (node Chezy from z0); K/compute/getprof_1d.f90:100-172 (main-channel velocity factor u_to_umain)
- K/prepost/mass_balance_areas.f90:642-705 (bed mass in balance areas), 844-875 (bed-load flux across balance areas); grep for residual/balance error
- grep TODO/FIXME/"to check"/"not yet" in K/compute_sediment/*.f90 (list used in Q9)
- DMor 8.10.2 [7297-7520] (layers), 8.11 [8247-8330] (nodal point relations), 8.12 [8520-8600] (implementation aspects), Table A.5 [9300-9360, 9540-9600] (keywords, IBedCond)
- D-Flow1D (SOBEK 3) User Manual chapter 6 [4650-4665] ("only limited support for morphology") and D.5 [7726-7900] (same text as DMor 8.7; nothing on 1D section update)
- D-Flow1D Technical Reference Manual: grep "morpholog" (only transport capacity 1.2.3 and output names; dead end for bed update)
- D-Flow FM Technical Reference Manual (2D/3D): grep "morpholog|sediment transport": 0 hits (dead end)
- SOBEK 2 User Manual D.6.6 [40372-40385] (Sedredge two-strip section) and node distribution file [39836-39875]
- grep "sedredge" in Delft3D src: first pass wrongly logged as no hits; see the corrected entry below
- utils_gpl/flow1d_implicit/morpho/src/: headers of MORPH, MOEQDZ, MOPRDZ, MOINTN, MOCOUR, MOTRIN, MOINOD, MOAREA, MODAIP, MOITIP; bodies of MODAIP, MOITIP (limiter), MOCOUR (Courant), MORPH.f90:225-260; SENORB.f90:295-345 and SECYNB (celerity)
- grep "sedredge" in Delft3D src: hits only in utils_gpl/flow1d_implicit (SOBEK-RE) and one comment in m_initialize_flow1d_implicit.f90:1281 (correction of an earlier note: the two-strip section exists in SOBEK-RE code, not in the D-Flow FM morphology kernel)
- grep "call morph|call mocour" over engines_gpl and flow1d_implicit: callers only in sobeksim/src (SORIMO, SOESMO, GSRIMO): SOBEK-RE morphology is not called by D-Flow FM
- FluvTree src/fluvtree/solvers/evolving_channel.py:405-435, 884-1000 (face rule options and limiters, to state FluvTree's side of L4)
