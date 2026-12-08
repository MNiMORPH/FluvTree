#!/bin/bash
# The trials of 2026-12-03 on the gravel fill case, four at a time; one line each
# into trials_<law>.txt. Usage: ./run_batch.sh <law> <years> <budget s>
law=$1; years=$2; budget=$3
out=trials_${law}.txt
PY=/home/awickert/anaconda3/bin/python
export PYTHONPATH=../../src
run() { env "$1" $PY fill_trial.py $law $years $budget "${@:2}" 2>&1 | tail -1 >> $out; }
run X=0 &
run X=0 "_close_and_resolve=True" &
run X=0 "_flow_pseudo_time=(0.1,1.0,10.0)" &
run X=0 "_damped_rescue=(1e-6,1e-4,1e-2,1.0)" &
wait
run X=0 "_friction_weight=0.55" &
run X=0 "_friction_weight=0.6" &
run X=0 "_velocity_head_factor=0.0" &
run BANK=20 &
wait
run X=0 "_face_rule='centers'" "_face_upwind=1.0" &
run X=0 "_face_kappa=-1.0" &
run DT=0.25 &
run DT=0.1 &
wait
