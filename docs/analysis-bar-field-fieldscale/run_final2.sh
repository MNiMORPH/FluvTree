#!/bin/bash
# Lane A of run_final.sh finished early: the two thread widths dropped at 03:26 (b 80, 40 at Q 100), one lane.
PY=/home/awickert/anaconda3/envs/anuga/bin/python
export OMP_NUM_THREADS=4
T="$PY -I run_field.py --bed thread --Hr 1.5 --dx 4 --tend 2000 --yield_ 250"
$T --bt 80 --Q 100 --tag th_b80_Q100
$T --bt 40 --Q 100 --tag th_b40_Q100
echo FINAL2 DONE
