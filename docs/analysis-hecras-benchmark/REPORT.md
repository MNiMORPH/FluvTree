STATUS: COMPLETE

# HEC-RAS benchmark of FluvTree flow (Linux)

Log started 2026-12-03.

## 1. Sources checked (Linux availability)

- https://www.hec.usace.army.mil/software/hec-ras/download.aspx (fetched 2026-12-03): current release 7.0.2. Linux is
  offered there only inside Windows installers named "with Linux" (7.0, 7.0.1, 7.0.2), e.g.
  https://github.com/HydrologicEngineeringCenter/hec-downloads/releases/download/1.0.48/HEC-RAS_702_with_Linux_Setup.exe
  (333 MB; the page says the Linux engines are meant for WSL, "compute engines only"). No registration form; the page
  says "Downloading this software indicates full acceptance of your responsibility in the use of this program."
  Example projects: https://www.hec.usace.army.mil/software/hec-ras/downloads/Example_Projects_7_0_2.zip (432 MB).
- Standalone Linux zips, not linked from the current page but on the official HEC server (probed with `curl -sIL`):
  - https://www.hec.usace.army.mil/software/hec-ras/downloads/HEC-RAS_610_Linux.zip  -> HTTP 200
  - https://www.hec.usace.army.mil/software/hec-ras/downloads/Linux_RAS_v65.zip      -> HTTP 200
  - https://www.hec.usace.army.mil/software/hec-ras/downloads/Linux_RAS_v66.zip      -> HTTP 200
  - .../HEC-RAS_66_Linux.zip, .../HEC-RAS_65_Linux.zip -> HTTP 404 (dead ends)
- Local tools: `which wine` -> not installed. Available: 7z, 7za, cabextract, unzip, curl. glibc 2.39.
  h5py NOT in /home/awickert/anaconda3 python.

## 2. Downloads (official HEC server), 2026-12-03

Into `~/models/HEC-RAS/downloads/` with `curl -sSL`; sha256 from `sha256sum`:

| File | URL | Bytes | sha256 |
|---|---|---|---|
| Linux_RAS_v66.zip | https://www.hec.usace.army.mil/software/hec-ras/downloads/Linux_RAS_v66.zip | 218313024 | e77271a473da5da28b5a95ebf019f77ba3d32fb6341ad43be3ad4a6004c60e4a |
| Linux_RAS_v65.zip | https://www.hec.usace.army.mil/software/hec-ras/downloads/Linux_RAS_v65.zip | 217318148 | 3b0a3428c33c6e6aa2938b9c72681bac852937dee41adeaf2943488331b4b6c1 |
| HEC-RAS_610_Linux.zip | https://www.hec.usace.army.mil/software/hec-ras/downloads/HEC-RAS_610_Linux.zip | 257921652 | 533f5fcd757107831926835cc8b1f4ba4275b57df8335eede66395dec51ca1e2 |

Contents (`unzip -l`): each holds exactly three Linux engines, `RasGeomPreprocess`, `RasSteady`, `RasUnsteady`
(ELF x86-64, Intel oneAPI 2021 build for RHEL 8 per `RAS_v.6.6_Linux.pdf`), the Intel/MKL runtime libraries, and
the Muncie example. No sediment (RasSediment / quasi-unsteady) engine, no water-quality engine, no GUI.

Installed: v6.6 unzipped to `~/models/HEC-RAS/Linux_RAS_v66/` (`chmod +x bin/*` needed: the zip drops the
execute bit). v6.1 unzipped to `~/models/HEC-RAS/v610/` (not used further).
Library path needed: `LD_LIBRARY_PATH=$R/libs:$R/libs/mkl:$R/libs/rhel_8` with `R=~/models/HEC-RAS/Linux_RAS_v66`.
`ldd bin/RasSteady` reports no missing library with that path. No sudo needed for anything.

What the vendor PDF (`RAS_v.6.6_Linux.pdf`) says about inputs: the Linux engines take files written by the
Windows GUI: for unsteady, `*.b04`, `*.x04` (text) and `*.p04.tmp.hdf` (the GUI's plan HDF with its Results group
removed); for steady, the `*.r04` text "run" file "setup from the HEC-RAS GUI". RasGeomPreprocess is only needed
when the `.x` geometry is changed outside the GUI; it rewrites the property tables in the `.tmp.hdf`.

## 3. HEC's Muncie example runs (v6.6)

In `~/models/HEC-RAS/Linux_RAS_v66/Muncie/` after `sh clean.sh`:
- `RasSteady Muncie.r04` before the unsteady run: fails, "HDF_ERROR trying to open HDF output file: Muncie.p04.hdf"
  (as the PDF says: "Requires the RAS Unsteady Flow computed first").
- `RasUnsteady Muncie.p04.tmp.hdf x04`: rc 0, 22.6 s wall, "Finished Unsteady Flow Simulation", "Overall Volume
  Accounting Error as percentage: 0.005835". Writes Muncie.dss, grows the .tmp.hdf to 16.7 MB.
- `mv Muncie.p04.tmp.hdf Muncie.p04.hdf; RasSteady Muncie.r04`: rc 0, 1.7 s, "Finished Post Processing",
  writes Muncie.O04 (13,971,200 bytes, binary). Note: Muncie's .r04 is the post-processing run of the unsteady
  plan (profiles named by time), not a steady-flow plan.

Verdict: the engines run on this machine.

## 4. Steady engine on a true steady example, and the minimum input it needs

Further downloads (official; sha256 by `sha256sum`):

| File | URL | Bytes | sha256 |
|---|---|---|---|
| Example_Projects_7_0_2.zip | https://www.hec.usace.army.mil/software/hec-ras/downloads/Example_Projects_7_0_2.zip | 431552760 | 5f6da1e2b718cb86cca35a18bc7ddd9f77be775ad6f706d4456fdf9db22411d0 |
| HEC-RAS_702_with_Linux_Setup.exe | https://github.com/HydrologicEngineeringCenter/hec-downloads/releases/download/1.0.48/HEC-RAS_702_with_Linux_Setup.exe | 333061424 | d830f4f5b3e8b1bc5f2f1e7ec339423f6721a7b3e75eba8088a5dc2e4fa07062 |

The example archive ships four steady-flow `.r01` run files written by the GUI (EX1, ConSpan, MIXED, WAILUPE) and
1D sediment examples (`.g/.s/.q/.p`, no run files). Extracted to `~/models/HEC-RAS/examples702/`.

EX1 ("Chapter 4 Example Data", run in `~/models/HEC-RAS/examples702/run_ex1/`, CR stripped from EX1.r01):
- `RasSteady EX1.r01` alone: "HDF_ERROR trying to open HDF output file: EX1.p01.tmp.hdf".
- with an empty HDF5 file as EX1.p01.tmp.hdf: "HDF_ERROR trying to use HDF output file, Subroutine READ_HDF"
  (H5Gopen2 fails).
- with the GUI geometry HDF copied in (`cp EX1.g01.hdf EX1.p01.tmp.hdf`): "Finished Steady Flow Simulation";
  results in `Results/Steady/Output/Output Blocks/Base Output/Steady Profiles/Cross Sections/Water Surface`
  (3 profiles x 10 sections).
- with an HDF5 file holding only an EMPTY group `/Geometry` (written by h5py): "Finished Steady Flow Simulation",
  and the Water Surface array is identical to the run above (max abs diff 0.0). The binary .O01 differs
  (timestamps and record layout), not used.

So the steady engine needs only (1) the text run file `.r01` and (2) an HDF5 file `<name>.p01.tmp.hdf` with an
empty `/Geometry` group. No `.x`, `.b`, `.c` file and no GUI-made HDF. The remaining question is whether the
`.r01` text can be written by a script. h5py: used from `/home/awickert/anaconda3/envs/gom-data/bin/python`
(h5py 3.16.0) because the base anaconda python lacks it.

## 5. Reading the `.r01` run-file format (for a script-written input)

The `.r01` is fixed-column text (8-character fields), sections headed `Section - ...`; GUI examples EX1, MIXED,
ConSpan, WAILUPE read side by side (`~/models/HEC-RAS/examples702/7.0.2 Examples/1D Steady Flow Hydraulics/`).
Disassembly (`objdump -d bin/RasSteady`, binary not stripped) shows the header is read by `read_siz_`, and the
module variable `mod_data_mp_is_metric_` is one of its items. Experiment
(`/tmp/claude-1000/flip.py`, a copy of MIXED.r01 with each T/F header field flipped in turn, results read from the
HDF) found:
- line 8, field 4 (`0 0 F [F] 0 ...`): with T, the HDF results come out in SI (Top Width 6.096 for 20 ft;
  Flow 14.158 for 500 cfs). So the run file itself is ALWAYS in US customary units (ft, cfs); the flag only
  converts output. The script therefore writes feet and cfs.
- line 11, field 6: the supercritical/mixed-regime switch (flipping it changed MIXED's water surface by 1.22 ft).
- line 4 field 6, line 7 fields 4-5, line 11 fields 4-5, line 13 fields 3 and 11: no effect on MIXED.
- Boundary records: known water surface downstream is `       1<value>` per profile (ConSpan.r01); "no upstream
  boundary" is `       0       0` (EX1, ConSpan).

## 6. A script-written run file reproduces the GUI's byte for byte

`hecras_r01.py` (this directory) writes a single-reach steady `.r01`. Check against a file it was not written
from: `python hecras_r01.py selftest MIXED.r01` parses the GUI's MIXED.r01 (CR removed), writes it again from the
parsed sections, plan options and boundaries, and compares. Output:

    GUI file /tmp/claude-1000/MIXED_lf.r01: 268 lines; written: 268 lines
    byte-identical: True; lines differing (trailing blanks ignored): 0

and `cmp` of the two files: identical. Two layout facts found on the way: line 4 field 4 is 3 x (number of nodes)
in EX1, MIXED and WAILUPE (57 = 3 x 19 in MIXED), not the number of Manning values; NODE records carry the node
type in a 4-column field (`NODE   1`).

## 7. The MASCARET cases in HEC-RAS (steady engine, run on Linux)

Done with the STEADY engine (RasSteady 6.6), not the unsteady fallback.
`run_hecras_cases.py` (output: `run_hecras_cases_output.txt`) builds one run file per section spacing from
`../analysis-mascaret-check/case_*_m1.json` (b, B, Q, n, bank, x_bl, bed; asserted equal across the three cases),
with three profiles (drawdown -1.5 m, normal flow 0.0 m, overbank backwater 3.0 m at base level), known water
surface at a section at x_bl = 202 km, sections at FluvTree's cell centers (2 km, 1 km, 500 m) and every 100 m
(MASCARET's spacing), valley walls 60 m high, bank stations at the channel edges. Input in ft and cfs
(1 ft = 0.3048 m); results converted back to m. Written to `hecras_<spacing>_hec_default.json` here; run files and
HDF results in `~/models/HEC-RAS/work/cases/dx<spacing>_hec_default/`. The linear bed used reproduces the case files'
z_t to 1.78e-13 m (printed by the script). All 4 runs: "Finished Steady Flow Simulation", 0 log lines with
WARN/ERROR apart from the HDF5 diagnostic that every run prints (also in HEC's own EX1).

Rounding of the 8-column fields (PROPOSAL to accept, not measured as an effect): elevations carry 4 decimals in ft
(0.03 mm), stations 2 decimals in ft (3 mm on a 2,420 m channel).

Option experiment (run with `--all-options`): contraction/expansion 0.1/0.3 (GUI default) against 0/0, and
standard-step tolerance 0.01 ft against 0.0001 ft: water surfaces identical, max difference 0.00e+00 m at every
spacing and profile. Same on HEC's EX1 (`/tmp/claude-1000/ex1test.py`): changing the global coefficient section to
0/0 or 0.5/0.9, or line-13 fields 2 and 6, changed nothing (max |dWS| 0.00000 ft). The energy balance read back
from the output (`check_hecras_energy.py`, output `check_hecras_energy_output.txt`) holds with friction alone:
max |dE - hf| is 1.76e-03 ft at 2 km spacing in the drawdown, where max |d(alpha V^2/2g)| is 8.63e-02 ft, so a
contraction coefficient of 0.1 would have added up to 8.6e-03 ft. Measurement: with this input path HEC-RAS
applies NO contraction/expansion loss (the same is true of EX1 run from the GUI's own .r01 and geometry HDF:
on its lower reach, residual/|d(hv)| is 0.000-0.001 wherever |d(hv)| >= 0.0104 ft). Whether the GUI passes the
coefficients by a route not used here (for example the full plan HDF of a GUI compute) is NOT known. FluvTree: `grep -niE "contraction|expansion"` over `src/fluvtree/hydraulics.py` and `src/fluvtree/solvers/evolving_channel.py` finds no such term; both codes carry alpha in the velocity head (hydraulics.py lines 513-520, evolving_channel.py lines 651-654).
HEC-RAS's alpha reaches 1.9949-2.0028 in the overbank backwater.

## 8. MASCARET's full profiles, reproduced

The stored check keeps MASCARET only at 15 printed points per case. `mascaret_profiles.py` (run with
`conda run -n mascaret python mascaret_profiles.py`, output `mascaret_profiles_output.txt`) copies the unchanged
`mascaret_side.py` and its inputs to a scratch directory, adds one line that saves MASCARET's profile, runs it, and
compares the printed results with the stored `mascaret_side_output.txt`:

    printed results (from the first '== ' line on) identical to stored mascaret_side_output.txt: True

(the stored file predates one header line, "FluvTree's files: ...", so the comparison starts at the first `== `
line). Profiles saved in `mascaret_profiles.json` (2021 sections every 100 m per case).

## 9. Comparison table (`compare_profiles.py`, output `compare_profiles_output.txt`)

Measurement only. Column definitions as printed by the script:

```
Columns:
  case        level at base level: drawdown -1.5 m, normal_flow 0, backwater_overbank +3.0 m
  spacing     section spacing of BOTH models in the pair (m); "FT" means FluvTree's
              cells, whose centers are the points compared
  pair        A - B
  points      number of x compared: FluvTree's cell centers (x_bl itself excluded,
              where all models hold the boundary level), or, for 100 m, all MASCARET
              sections upstream of x_bl.  No interpolation: every point compared is a
              section of both models (FluvTree centers lie on the 100 m grid).
  max|dh|     largest |A - B| over the points, m
  median|dh|  median of |A - B| over the points, m
  x(max)      x of the largest |A - B|, km
  dh(out)     A - B at the last point above x_bl, m (signed)
MASCARET profiles identical to stored check: True
               case         spacing                                 pair points  max|dh| m median|dh| m x(max) km  dh(out) m
        normal_flow            2000                   HEC-RAS - FluvTree    101    0.00000      0.00000     188.0   -0.00000
        normal_flow            2000           HEC-RAS - FluvTree(Debord)    101    0.00000      0.00000     188.0   -0.00000
        normal_flow  100 at FT 2000     HEC-RAS(100 m) - MASCARET(100 m)    101    0.00336      0.00330      80.0    0.00040
        normal_flow         FT 2000           FluvTree - MASCARET(100 m)    101    0.00332      0.00332       0.0    0.00040
        normal_flow         FT 2000   FluvTree(Debord) - MASCARET(100 m)    101    0.00332      0.00332       0.0    0.00040
        normal_flow            1000                   HEC-RAS - FluvTree    202    0.00001      0.00000       0.0   -0.00000
        normal_flow            1000           HEC-RAS - FluvTree(Debord)    202    0.00001      0.00000       0.0   -0.00000
        normal_flow  100 at FT 1000     HEC-RAS(100 m) - MASCARET(100 m)    202    0.00336      0.00330      80.0    0.00020
        normal_flow         FT 1000           FluvTree - MASCARET(100 m)    202    0.00332      0.00332       0.0    0.00020
        normal_flow         FT 1000   FluvTree(Debord) - MASCARET(100 m)    202    0.00332      0.00332       0.0    0.00020
        normal_flow             500                   HEC-RAS - FluvTree    404    0.00002      0.00001       0.0   -0.00000
        normal_flow             500           HEC-RAS - FluvTree(Debord)    404    0.00002      0.00001       0.0   -0.00000
        normal_flow   100 at FT 500     HEC-RAS(100 m) - MASCARET(100 m)    404    0.00336      0.00330      79.5    0.00010
        normal_flow          FT 500           FluvTree - MASCARET(100 m)    404    0.00332      0.00332       0.0    0.00010
        normal_flow          FT 500   FluvTree(Debord) - MASCARET(100 m)    404    0.00332      0.00332       0.0    0.00010
        normal_flow             100    HEC-RAS - MASCARET (all sections)   2020    0.00336      0.00330      72.1    0.00002
           drawdown            2000                   HEC-RAS - FluvTree    101    0.04373      0.00000     200.0    0.04373
           drawdown            2000           HEC-RAS - FluvTree(Debord)    101    0.04373      0.00000     200.0    0.04373
           drawdown  100 at FT 2000     HEC-RAS(100 m) - MASCARET(100 m)    101    0.00782      0.00354     156.0    0.00226
           drawdown         FT 2000           FluvTree - MASCARET(100 m)    101    0.03356      0.00349     200.0   -0.03356
           drawdown         FT 2000   FluvTree(Debord) - MASCARET(100 m)    101    0.03356      0.00349     200.0   -0.03356
           drawdown            1000                   HEC-RAS - FluvTree    202    0.01429      0.00000     200.0    0.01245
           drawdown            1000           HEC-RAS - FluvTree(Debord)    202    0.01429      0.00000     200.0    0.01245
           drawdown  100 at FT 1000     HEC-RAS(100 m) - MASCARET(100 m)    202    0.00782      0.00354     156.0    0.00140
           drawdown         FT 1000           FluvTree - MASCARET(100 m)    202    0.01002      0.00350     200.0   -0.00934
           drawdown         FT 1000   FluvTree(Debord) - MASCARET(100 m)    202    0.01002      0.00350     200.0   -0.00934
           drawdown             500                   HEC-RAS - FluvTree    404    0.00405      0.00000     200.0    0.00262
           drawdown             500           HEC-RAS - FluvTree(Debord)    404    0.00405      0.00000     200.0    0.00262
           drawdown   100 at FT 500     HEC-RAS(100 m) - MASCARET(100 m)    404    0.00783      0.00355     156.5    0.00081
           drawdown          FT 500           FluvTree - MASCARET(100 m)    404    0.00779      0.00351     156.5   -0.00149
           drawdown          FT 500   FluvTree(Debord) - MASCARET(100 m)    404    0.00779      0.00351     156.5   -0.00149
           drawdown             100    HEC-RAS - MASCARET (all sections)   2020    0.00783      0.00355     156.5    0.00020
 backwater_overbank            2000                   HEC-RAS - FluvTree    101    0.00431      0.00003     174.0    0.00008
 backwater_overbank            2000           HEC-RAS - FluvTree(Debord)    101    0.02471      0.00003     180.0   -0.00049
 backwater_overbank  100 at FT 2000     HEC-RAS(100 m) - MASCARET(100 m)    101    0.02323      0.00325     182.0   -0.00063
 backwater_overbank         FT 2000           FluvTree - MASCARET(100 m)    101    0.02856      0.00325     182.0   -0.00077
 backwater_overbank         FT 2000   FluvTree(Debord) - MASCARET(100 m)    101    0.00609      0.00324     184.0   -0.00020
 backwater_overbank            1000                   HEC-RAS - FluvTree    202    0.00107      0.00001     174.0    0.00001
 backwater_overbank            1000           HEC-RAS - FluvTree(Debord)    202    0.02308      0.00002     181.0   -0.00026
 backwater_overbank  100 at FT 1000     HEC-RAS(100 m) - MASCARET(100 m)    202    0.02323      0.00325     182.0   -0.00029
 backwater_overbank         FT 1000           FluvTree - MASCARET(100 m)    202    0.02628      0.00324     182.0   -0.00030
 backwater_overbank         FT 1000   FluvTree(Debord) - MASCARET(100 m)    202    0.00516      0.00318     161.0   -0.00003
 backwater_overbank             500                   HEC-RAS - FluvTree    404    0.00026      0.00001     174.0    0.00000
 backwater_overbank             500           HEC-RAS - FluvTree(Debord)    404    0.02277      0.00001     181.0   -0.00013
 backwater_overbank   100 at FT 500     HEC-RAS(100 m) - MASCARET(100 m)    404    0.02324      0.00325     182.5   -0.00014
 backwater_overbank          FT 500           FluvTree - MASCARET(100 m)    404    0.02583      0.00324     181.5   -0.00014
 backwater_overbank          FT 500   FluvTree(Debord) - MASCARET(100 m)    404    0.00500      0.00313     160.5   -0.00001
 backwater_overbank             100    HEC-RAS - MASCARET (all sections)   2020    0.02325      0.00325     182.3   -0.00003
```

Check of the comparison machinery against numbers it was not written from: the FluvTree - MASCARET rows reproduce
the stored check's largest differences (README of ../analysis-mascaret-check: drawdown 33.6, 10.0, 7.8 mm;
overbank 28.6, 26.3, 25.8 mm; with Debord 6.1, 5.2, 5.0 mm; normal flow 3.3 mm): here 0.03356, 0.01002, 0.00779;
0.02856, 0.02628, 0.02583; 0.00609, 0.00516, 0.00500; 0.00332 m.

## 10. Interpretation (HYPOTHESES, kept apart from the measurements above)

- Normal flow: HEC-RAS and FluvTree agree to 0.00002 m or better at every spacing; both sit 0.0033 m from MASCARET.
  This supports the stored README's untested hypothesis that the 3.3 mm belongs to MASCARET (its tabulation of the
  section every 0.025 m), since two codes with different discretizations agree with each other and not with it.
- Overbank backwater: HEC-RAS (divided channel, its default) against FluvTree's divided channel: 0.00431, 0.00107,
  0.00026 m at 2 km, 1 km, 500 m, falling about 4x per halving of the spacing; against FluvTree with Debord about
  0.023 m, and HEC-RAS against MASCARET (Debord) 0.0233 m at 100 m. Reading: the overbank difference is the
  composition rule (divided channel vs Debord), as the MASCARET check found; HEC-RAS sides with FluvTree's divided
  channel. Whether HEC-RAS offers a Debord-type composition, which would test this directly, was not checked.
- Drawdown: HEC-RAS against FluvTree at the same spacing is 0.04373, 0.01429, 0.00405 m, all at the outlet
  section, falling 3.1x and 3.5x per halving; HEC-RAS at 100 m against MASCARET is 0.00783 m, at x = 156.5 km, not at
  the outlet. At the outlet FluvTree - MASCARET is -0.03356 m (2 km) and HEC-RAS - FluvTree +0.04373 m, so at
  2 km HEC-RAS lies above MASCARET there and FluvTree below. Reading: the outlet difference is discretization near
  the boundary in both codes, of opposite sign; the 7.8 mm near 156 km is shared by HEC-RAS (100 m) and
  FluvTree (500 m) against MASCARET, so it is likely MASCARET's (momentum form, tabulated section), not FluvTree's.
  Not tested: a finer MASCARET table, or HEC-RAS at 50 m.

## 11. Mobile bed (sediment) on Linux: feasibility, for a later benchmark of bed change at fixed width

Measured / read:
- The Linux packages (6.1, 6.5, 6.6) hold exactly RasGeomPreprocess, RasSteady, RasUnsteady. The vendor PDF
  `remove_HDF5_Results.pdf` (in Linux_RAS_v66.zip) says: "Currently there is no Linux version of the
  RasUnsteadySediment program." So sediment with UNSTEADY flow cannot run on Linux.
- RasSteady (Linux 6.6) contains the quasi-unsteady sediment code: symbols `read_quasi_`, `sed_exner1_`,
  `sed_exner5_`, `sed_exner7_`, `sed_exner_active_`, `jobinit_hdf_quasi_`, and the strings
  "Quasi-Steady Sediment Transport Analysis" and "Finished Sediment Transport Simulation" (the latter printed from
  `MAIN__`) (`nm`, `strings`, `objdump -d` on `bin/RasSteady`). So the quasi-unsteady sediment model (the one HEC-RAS
  uses for long-term bed change, Exner, fixed width unless BSTEM is added) is compiled into the Linux steady
  engine. NOT TESTED: no sediment run was attempted.
- What is missing is the input. The 7.0.2 sediment examples (`1D Sediment Transport/`: BSTEM - Simple Example,
  Dredging Example, Reservoir Video Tutorial, Video Tutorial (Sediment Intro), ...) ship only the GUI's project
  files (.g, .s sediment data, .q quasi-unsteady flow, .p plan), never the run file (.r) or plan HDF the engine
  reads. `read_quasi_` reads HDF datasets (local names ATTRI_ID, BOUND_CON_ID), so quasi-unsteady boundaries
  and probably the sediment data reach the engine through the plan HDF, whose layout for sediment I have no
  example of.
- Dead end: HEC-RAS_702_with_Linux_Setup.exe (the only current Linux distribution) is an InstallShield
  "ISSetupStream" payload; `7z` lists a single 331,688,848-byte opaque stream `[0]` and cannot unpack it. Whether
  7.0.2 adds a Linux sediment engine is therefore NOT known. Extract deleted; the .exe is kept in downloads/.
- Wine is not installed (`which wine` empty); docker/podman/apptainer not found. Community Docker images that run
  the Windows GUI's preprocessing under Wine exist (`rascommander/hec-ras-wine-precompute_6.6`, `_7.0.1` on Docker
  Hub; found by web search, not tried, not an official HEC source).

What it would take (proposals, not done):
1. One GUI compute of a quasi-unsteady sediment plan on Windows (any machine, or Wine: `sudo apt install wine64`
   would be the system package; not done), keeping the `.r01` and the plan `.tmp.hdf` it writes. With that pair,
   the same method as for steady flow applies: run it with Linux RasSteady, then write a generator and prove it
   byte-identical on that example.
2. Without Windows: reverse-engineer `read_quasi_` and the sediment readers in the binary, as was done here for the
   header flags. Much larger than the steady case, because the inputs are HDF datasets, not text.
3. Input to prepare for the benchmark either way: geometry as here (the generator already writes it), the
   quasi-unsteady flow series (.q: flow and duration, computation increment, bed-mixing time step), a downstream
   stage, sediment data (.s: transport function, e.g. Engelund-Hansen for sand, gradation of bed and inflow,
   erodible limits (bed width fixed = the "fixed width" condition), sorting and fall-velocity methods), upstream
   sediment load (equilibrium or a rating).

## 12. Open items

- A Debord-type composition in HEC-RAS: not looked for.
- Gravel case, confluence (HEC-RAS junction): not built; the generator is single-reach.
- The unsteady engine (RasUnsteady) was run only on Muncie; not on these cases (not needed, the steady engine
  works).
- h5py is taken from the `gom-data` conda env; a dedicated env would be cleaner (proposal).

## Reproduce

```
R=~/models/HEC-RAS/Linux_RAS_v66          # unzip downloads/Linux_RAS_v66.zip there; chmod +x bin/*
cd ~/models/FluvTree-backwater/docs/analysis-hecras-benchmark
/home/awickert/anaconda3/envs/gom-data/bin/python hecras_r01.py selftest <MIXED.r01 with CR removed>
/home/awickert/anaconda3/envs/gom-data/bin/python run_hecras_cases.py   [--all-options]
/home/awickert/anaconda3/envs/gom-data/bin/python check_hecras_energy.py
conda run -n mascaret python mascaret_profiles.py
/home/awickert/anaconda3/bin/python compare_profiles.py
```

## Confirmed by AW, 2026-12-03

The rounding forced by the run file's 8-column fields (4 decimals of a foot in elevation, 0.01 ft in station) is accepted, and so is taking h5py from a conda environment (environments outside conda are fine too).
