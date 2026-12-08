#!/bin/bash
# Production runs: two lanes of 8 OpenMP threads each. Run: bash run_all.sh  (from this directory)
PY=/home/awickert/anaconda3/envs/anuga/bin/python
export OMP_NUM_THREADS=8
laneA() {
  $PY -I run_anuga.py --bed schematic --Q 95e-6  --ks 6.8 --dx 0.005 --tend 60 --tag sch_Q95_ks6.8
  $PY -I run_anuga.py --bed schematic --Q 63e-6  --ks 6.8 --dx 0.005 --tend 60 --tag sch_Q63_ks6.8
  $PY -I run_anuga.py --bed schematic --Q 143e-6 --ks 6.8 --dx 0.005 --tend 60 --tag sch_Q143_ks6.8
  $PY -I run_anuga.py --bed schematic --Q 95e-6  --ks 2.5 --dx 0.005 --tend 60 --tag sch_Q95_ks2.5
  $PY -I run_anuga.py --bed schematic --Q 95e-6  --ks 6.8 --dx 0.005 --tend 60 --hmin 1e-6 --tag sch_Q95_ks6.8_hmin1e-6
  $PY -I run_anuga.py --bed schematic --Q 95e-6  --ks 6.8 --dx 0.005 --tend 60 --scale 100 --tag field100_Q95_ks6.8
}
laneB() {
  $PY -I run_anuga.py --bed scan --Q 95e-6  --ks 6.8 --dx 0.005 --tend 60 --tag scan_Q95_ks6.8
  $PY -I run_anuga.py --bed scan --Q 63e-6  --ks 6.8 --dx 0.005 --tend 60 --tag scan_Q63_ks6.8
  $PY -I run_anuga.py --bed scan --Q 143e-6 --ks 6.8 --dx 0.005 --tend 60 --tag scan_Q143_ks6.8
  $PY -I run_anuga.py --bed scan --Q 95e-6  --ks 2.5 --dx 0.005 --tend 60 --tag scan_Q95_ks2.5
  $PY -I run_anuga.py --bed schematic --Q 95e-6 --ks 6.8 --dx 0.005  --tend 30 --nL 2 --tag sch2L_Q95_ks6.8_dx5mm
  $PY -I run_anuga.py --bed schematic --Q 95e-6 --ks 6.8 --dx 0.0025 --tend 30 --nL 2 --tag sch2L_Q95_ks6.8_dx2.5mm
}
laneA > runs/laneA.out 2>&1 &
laneB > runs/laneB.out 2>&1 &
wait
echo ALL DONE
