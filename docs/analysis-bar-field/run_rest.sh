#!/bin/bash
# Second queue (the machine is shared; the first queue was cut after its Q 63 runs): 40-s runs (the
# reference runs were steady by 30 s), and the mesh check as a hot start on a 2.5-mm mesh.
PY=/home/awickert/anaconda3/envs/anuga/bin/python
export OMP_NUM_THREADS=8
while pgrep -f "run_anuga.py --bed schematic --Q 63e-6" >/dev/null; do sleep 10; done
laneA() {
  $PY -I run_anuga.py --bed schematic --Q 143e-6 --ks 6.8 --dx 0.005 --tend 40 --tag sch_Q143_ks6.8
  $PY -I run_anuga.py --bed schematic --Q 95e-6  --ks 2.5 --dx 0.005 --tend 40 --tag sch_Q95_ks2.5
  $PY -I run_anuga.py --bed schematic --Q 95e-6 --ks 6.8 --dx 0.0025 --tend 12 --yield_ 2 --nL 2 --init runs/sch_Q95_ks6.8.npz --tag sch2L_Q95_ks6.8_dx2.5mm
}
laneB() {
  while pgrep -f "run_anuga.py --bed scan --Q 63e-6" >/dev/null; do sleep 10; done
  $PY -I run_anuga.py --bed scan --Q 143e-6 --ks 6.8 --dx 0.005 --tend 40 --tag scan_Q143_ks6.8
  $PY -I run_anuga.py --bed scan --Q 95e-6  --ks 2.5 --dx 0.005 --tend 40 --tag scan_Q95_ks2.5
  $PY -I run_anuga.py --bed schematic --Q 95e-6 --ks 6.8 --dx 0.005 --tend 40 --scale 100 --tag field100_Q95_ks6.8
}
laneA > runs/laneA2.out 2>&1 &
laneB > runs/laneB2.out 2>&1 &
wait
echo ALL DONE
