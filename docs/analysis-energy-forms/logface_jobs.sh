#!/bin/bash
# The three-cell face with its slope on logarithms of the loads (LOGFACE; no
# refusal of negative trial loads), under the standard step: the six cases, the
# gravel fill case by law, and the tributary with three cells stripped.
# Run: bash logface_jobs.sh  (16 at a time)
PY=/home/awickert/anaconda3/bin/python
{
for cw in match_gravel:240 match_sand2:240 match_sand05:240 breaker:120 bw025:150 bw5:240; do
  c=${cw%:*}; w=${cw#*:}
  for k in -1 0; do
    echo "LOGFACE=1 KAPPA=$k PYTHONPATH=../../src timeout 420 $PY forms_matrix.py step 1 0.5 upwind2 0.5 $c $w > runs/log_${c}_k$k.txt 2>&1 || echo 'log kappa $k | $c: did not return in 420 s' >> runs/log_${c}_k$k.txt"
  done
done
for law in wilcock_crowe wong_parker_tapered; do for k in -1 0; do
  echo "LOGFACE=1 LAW=$law PYTHONPATH=../../src timeout 420 $PY fill_gravel.py step upwind2 $k 240 > fill_log_${law}_k$k.txt 2>&1"
done; done
for k in -1 0; do
  echo "LOGFACE=1 KAPPA=$k PYTHONPATH=../../src:../../tests timeout 400 $PY tributary_cut_probe.py step upwind2 plain 3 200 > runs/log_tributary_k$k.txt 2>&1 || echo 'did not return in 400 s' >> runs/log_tributary_k$k.txt"
done
} | xargs -P 16 -I{} bash -c "{}"
cat runs/log_*.txt > logface_output.txt
