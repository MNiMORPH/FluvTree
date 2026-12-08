#!/bin/bash
# All D-Flow FM runs of the bed-change benchmark, in parallel (one process each); see REPORT.md for why
# each exists. Work directories are named work_<case>_mf<MorFac>_dx<spacing>[_y<years>].
cd "$(dirname "$0")"
PY=/home/awickert/anaconda3/bin/python
$PY delft_bedchange.py case0 morfac=1000 dx=200 years=200 > delft_case0_mf1000_dx200_output.txt 2>&1 &
$PY delft_bedchange.py caseA morfac=1000 dx=200 years=200 > delft_caseA_mf1000_dx200_output.txt 2>&1 &
$PY delft_bedchange.py caseB morfac=1000 dx=200 years=200 > delft_caseB_mf1000_dx200_output.txt 2>&1 &
$PY delft_bedchange.py case0 morfac=100 dx=200 years=20 > delft_case0_mf100_dx200_output.txt 2>&1 &
$PY delft_bedchange.py caseA morfac=100 dx=200 years=20 > delft_caseA_mf100_dx200_output.txt 2>&1 &
$PY delft_bedchange.py case0 morfac=100 dx=200 years=50 tag=y50 > delft_case0_mf100_dx200_y50_output.txt 2>&1 &
$PY delft_bedchange.py caseA morfac=100 dx=200 years=50 tag=y50 > delft_caseA_mf100_dx200_y50_output.txt 2>&1 &
$PY delft_bedchange.py caseB morfac=100 dx=200 years=50 tag=y50 > delft_caseB_mf100_dx200_y50_output.txt 2>&1 &
$PY delft_bedchange.py caseA morfac=100 dx=100 years=5 > delft_caseA_mf100_dx100_output.txt 2>&1 &
$PY delft_bedchange.py case0 morfac=100 dx=200 years=20 tag=izb1 izbndpos=1 > delft_case0_mf100_dx200_izb1_output.txt 2>&1 &
wait
