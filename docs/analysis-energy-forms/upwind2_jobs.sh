#!/bin/bash
# The three-cell face (upwind2) under the standard step, on the six cases.
# Wall budgets as in jobs.txt.
# Run: bash upwind2_jobs.sh  (16 at a time; each run ends by its wall budget or at 420 s)
PY=/home/awickert/anaconda3/bin/python
for cw in match_gravel:240 match_sand2:240 match_sand05:240 breaker:120 bw025:150 bw5:240; do
  c=${cw%:*}; w=${cw#*:}
  for v in "-1 none" "0 none" "0.3333 none" "-1 van_albada" "-1 bounded"; do
    set -- $v
    echo "KAPPA=$1 LIMITER=$2 PYTHONPATH=../../src timeout 420 $PY forms_matrix.py step 1 0.5 upwind2 0.5 $c $w > runs/u2_${c}_k$1_$2.txt 2>&1 || echo 'kappa $1 limiter $2 | $c: did not return in 420 s' >> runs/u2_${c}_k$1_$2.txt"
  done
done | xargs -P 16 -I{} bash -c "{}"
cat runs/u2_*.txt > upwind2_output.txt
