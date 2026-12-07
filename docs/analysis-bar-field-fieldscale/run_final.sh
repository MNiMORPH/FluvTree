#!/bin/bash
# Replaces the unstarted parts of run_extra.sh and run_thread.sh (machine load average near 40 at 03:25, so
# runs take about 1.5 x as long): waits for the two bar-width runs, then the mesh check with tend 1500 s
# (the base case was steady by 1500 s) and FOUR sinuous-thread runs with tend 2000 s.
PY=/home/awickert/anaconda3/envs/anuga/bin/python
export OMP_NUM_THREADS=4
while pgrep -f "tag bw0" > /dev/null; do sleep 15; done
T="$PY -I run_field.py --bed thread --Hr 1.5 --dx 4 --tend 2000 --yield_ 250"
laneA() {
  $PY -I run_field.py --dx 2.5 --nL 2 --tend 1500 --yield_ 250 --m 1 --Q 100 --tag mesh_m1_dx2.5
  $T --bt 120 --Q 100 --tag th_b120_Q100
}
laneB() {
  $PY -I run_field.py --dx 4 --nL 2 --tend 1500 --yield_ 250 --m 1 --Q 100 --tag mesh_m1_dx4
  $T --bt 25 --Q 100 --tag th_b25_Q100
  $T --bt 56 --Q 100 --tag th_b56_Q100
  $T --bt 56 --Q 200 --tag th_b56_Q200
}
laneA > runs/finalA.out 2>&1 &
laneB > runs/finalB.out 2>&1 &
wait
echo FINAL DONE
