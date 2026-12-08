#!/bin/bash
# Second batch of 2026-12-03: (a) cell size on a 25-km reach, tapered Wong and
# Parker, 20 yr; (b) the trials that changed the count, under Wilcock and Crowe,
# 60 yr. One line each into trials_cells.txt and trials_wilcock_crowe.txt.
PY=/home/awickert/anaconda3/bin/python
export PYTHONPATH=../../src
run() { env "$1" "$2" $PY fill_trial.py $law $years 500 "${@:3}" 2>&1 | tail -1 >> $out; }
law=wong_parker_tapered; years=20; out=trials_cells.txt
run DX=1000 LENGTH=25000 &
run DX=250 LENGTH=25000 &
run DX=100 LENGTH=25000 &
law=wilcock_crowe; years=60; out=trials_wilcock_crowe.txt
run X=0 Y=0 &
wait
run X=0 Y=0 "_friction_weight=0.55" &
run X=0 Y=0 "_velocity_head_factor=0.0" &
run X=0 Y=0 "_face_rule='centers'" "_face_upwind=1.0" &
run X=0 Y=0 "_face_kappa=-1.0" &
wait
run BANK=20 Y=0 &
run DT=0.1 Y=0 &
run X=0 Y=0 "_close_and_resolve=True" &
wait
