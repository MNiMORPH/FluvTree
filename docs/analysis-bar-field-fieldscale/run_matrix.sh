#!/bin/bash
# The run matrix (PROPOSED; NOTES.md). Two lanes, 4 OpenMP threads each. Run from this directory.
# base_Q200 and Hr0.5_Q200 were started at 01:35 by the first version of this script (same arguments).
PY=/home/awickert/anaconda3/envs/anuga/bin/python
export OMP_NUM_THREADS=4
R="$PY -I run_field.py --dx 4 --tend 3000 --yield_ 250"
laneA() {
  while pgrep -f "tag base_Q200" > /dev/null; do sleep 10; done
  $R --tag base_Q50  --Q 50
  $R --tag base_Q100 --Q 100
  $R --tag base_Q400 --Q 400
  $R --tag base_Q800 --Q 800
  $R --tag m1_Q100 --m 1 --Q 100
  $R --tag m3_Q300 --m 3 --Q 300 --tend 2500
}
laneB() {
  while pgrep -f "tag Hr0.5_Q200" > /dev/null; do sleep 10; done
  $R --tag Hr2_Q200 --Hr 2 --Q 200
  $R --tag Sm0.02_Q200 --Sm 0.02 --Q 200
  $R --tag Sm0.08_Q200 --Sm 0.08 --Q 200
  $R --tag L200_Q200 --L 200 --Q 200
  $R --tag L800_Q200 --L 800 --Q 200 --nL 2 --tend 2500
}
laneA > runs/laneA.out 2>&1 &
laneB > runs/laneB.out 2>&1 &
wait
echo ALL DONE
