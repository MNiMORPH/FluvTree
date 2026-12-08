#!/bin/bash
# The implicit1d bed-change runs (sre_bedchange.py), in parallel; outputs sre_bed_<run>_output.txt
cd "$(dirname "$0")"
PY=/home/awickert/anaconda3/bin/python
$PY sre_bedchange.py case0 years=50 > sre_bed_case0_output.txt 2>&1 &
$PY sre_bedchange.py caseA years=50 > sre_bed_caseA_output.txt 2>&1 &
$PY sre_bedchange.py caseB years=50 > sre_bed_caseB_output.txt 2>&1 &
$PY sre_bedchange.py caseA years=5 spy=200 tag=y5 > sre_bed_caseA_spy200_y5_output.txt 2>&1 &
$PY sre_bedchange.py caseA years=5 tag=y5 > sre_bed_caseA_spy400_y5_output.txt 2>&1 &
$PY sre_bedchange.py caseA years=5 flitmx=300 tag=y5it300 > sre_bed_caseA_it300_y5_output.txt 2>&1 &
$PY sre_bedchange.py caseA years=5 spy=800 tag=y5 > sre_bed_caseA_spy800_y5_output.txt 2>&1 &
wait
